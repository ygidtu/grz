//! PBWT 式基因型编码：从 VCF 构建单倍型矩阵，执行 Partitioned Burrows–Wheeler Transform。
//!
//! 思想（Howie/Purcell 2009, Li 2011, how101）：把“样本×位点”的基因型展开成“单倍型×位点”矩阵，
//! 逐位点对单倍型做**稳定排序**，使相同前缀的单倍型相邻，从而在列上产生长游程，便于压缩。
//!
//! 约定（本项目）：
//! - 二倍体：每个样本 2 条单倍型（hap = 2*s, 2*s+1）。
//! - phased `a|b`：hap0=a, hap1=b（顺序保留）。
//! - unphased `a/b`：按等位基因升序规范化（hap0=min, hap1=max），使 `0/1` 与 `1/0` 等价（文档化）。
//! - 缺失 `.`：由 [`MissingPolicy`] 决定（填充默认等位基因，或用哨兵值）。
use crate::error::{GzError, GzResult};
use crate::parse::vcf::{Allele, VcfData};
use rayon::prelude::*;

/// 缺失基因型的处理策略。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MissingPolicy {
    /// 用给定默认等位基因填充（如 0 = REF）。
    Fill(u16),
    /// 用哨兵值表示缺失（参与排序，但作为独立“等位基因”）。
    Sentinel,
}
pub const SENTINEL: u16 = u16::MAX;

/// 单倍型矩阵：`alleles[site][hap]`。M 位点 × K 单倍型。
#[derive(Debug, Clone)]
pub struct GenotypeMatrix {
    pub m: usize,         // 位点数
    pub n_samples: usize, // 样本数
    pub ploidy: usize,    // 每样本单倍型数（默认 2）
    pub k: usize,         // 单倍型总数 = n_samples * ploidy
    pub alleles: Vec<Vec<u16>>,
}

/// 从 VCF 构建单倍型矩阵（串行）。
pub fn build_genotype_matrix(vcf: &VcfData, policy: MissingPolicy) -> GzResult<GenotypeMatrix> {
    build_genotype_matrix_impl(vcf, policy, false)
}

/// 从 VCF 构建单倍型矩阵（按样本并行）。样本间相互独立 → 无锁 map/reduce，结果与串行一致。
pub fn build_genotype_matrix_parallel(
    vcf: &VcfData,
    policy: MissingPolicy,
) -> GzResult<GenotypeMatrix> {
    build_genotype_matrix_impl(vcf, policy, true)
}

fn build_genotype_matrix_impl(
    vcf: &VcfData,
    policy: MissingPolicy,
    parallel: bool,
) -> GzResult<GenotypeMatrix> {
    use rayon::prelude::*;
    let n = vcf.header.samples.len();
    if n == 0 {
        return Err(GzError::Genotype("VCF 头部无样本列，无法构建矩阵".into()));
    }
    let ploidy = 2usize;
    let m = vcf.records.len();
    // 每个样本产出一列（长度 m*ploidy），按样本并行；再转置为 alleles[site][hap]。
    let build_one = |s: usize| -> GzResult<Vec<u16>> {
        let mut col = vec![0u16; m * ploidy];
        for (site, rec) in vcf.records.iter().enumerate() {
            let gt = rec
                .genotype(s)?
                .ok_or_else(|| GzError::Genotype(format!("记录 {site} 样本 {s} 缺少 GT 字段")))?;
            let (a0, a1) = genotype_to_haps(&gt, policy)?;
            col[site * ploidy] = a0;
            col[site * ploidy + 1] = a1;
        }
        Ok(col)
    };
    let per_sample: Vec<GzResult<Vec<u16>>> = if parallel {
        (0..n).into_par_iter().map(build_one).collect()
    } else {
        (0..n).map(build_one).collect()
    };
    let per_sample: Vec<Vec<u16>> = per_sample.into_iter().collect::<Result<_, _>>()?;
    let mut alleles = vec![vec![0u16; n * ploidy]; m];
    for (s, col) in per_sample.iter().enumerate() {
        for site in 0..m {
            alleles[site][s * ploidy] = col[site * ploidy];
            alleles[site][s * ploidy + 1] = col[site * ploidy + 1];
        }
    }
    Ok(GenotypeMatrix { m, n_samples: n, ploidy, k: n * ploidy, alleles })
}

/// 把一个基因型映射为两条单倍型等位基因值。
fn genotype_to_haps(
    gt: &crate::parse::vcf::Genotype,
    policy: MissingPolicy,
) -> GzResult<(u16, u16)> {
    let conv = |a: Allele| -> u16 {
        match a {
            Allele::Idx(v) => v,
            Allele::Missing => match policy {
                MissingPolicy::Fill(d) => d,
                MissingPolicy::Sentinel => SENTINEL,
            },
        }
    };
    match gt.alleles.len() {
        2 => {
            let (x, y) = (conv(gt.alleles[0]), conv(gt.alleles[1]));
            if gt.phased {
                Ok((x, y))
            } else {
                // 未相位：升序规范化，使 0/1 与 1/0 等价
                if x <= y {
                    Ok((x, y))
                } else {
                    Ok((y, x))
                }
            }
        }
        1 => {
            let x = conv(gt.alleles[0]);
            Ok((x, x)) // 单倍型：两条相同（文档化）
        }
        0 => Err(GzError::Genotype("空基因型".into())),
        other => {
            // 多倍体：取前两个（本项目限制）
            let x = conv(gt.alleles[0]);
            let y = conv(gt.alleles[1]);
            let _ = other;
            Ok((x, y))
        }
    }
}

/// PBWT 编码结果（可序列化）。
#[derive(Debug, Clone)]
pub struct PbwEncoded {
    pub m: usize,
    pub k: usize,
    /// 每个位点排序后的等位基因列（run 结构，利于压缩）。
    pub sorted_columns: Vec<Vec<u16>>,
    /// 每个位点的前缀数组：`prefix[site][pos]` = 该位置在其等位基因游程内的序号。
    pub prefix: Vec<Vec<u32>>,
    /// 每个位点排序后的单倍型索引：`order[site][pos]` = 该位置对应的单倍型 id。
    pub order: Vec<Vec<u32>>,
    /// 最终（所有位点后）的单倍型顺序。
    pub final_order: Vec<u32>,
}

/// 执行 PBWT 排序（串行）。时间 O(m·k log k)，空间 O(m·k)。
pub fn encode_pbwt(mat: &GenotypeMatrix) -> PbwEncoded {
    let k = mat.k;
    let mut order: Vec<u32> = (0..k as u32).collect();
    let mut sorted_columns = Vec::with_capacity(mat.m);
    let mut prefix = Vec::with_capacity(mat.m);
    let mut orders = Vec::with_capacity(mat.m);
    for site in 0..mat.m {
        let col = &mat.alleles[site];
        // 稳定排序：按该位点等位基因；相等则保持上一位点建立的相对顺序（编码更长后缀）。
        order.sort_by_key(|&h| col[h as usize]);
        let sc: Vec<u16> = order.iter().map(|&h| col[h as usize]).collect();
        let pfx = compute_prefix(&sc);
        sorted_columns.push(sc);
        prefix.push(pfx);
        orders.push(order.clone());
    }
    PbwEncoded { m: mat.m, k, sorted_columns, prefix, order: orders, final_order: order }
}

/// 并行 PBWT：位点间存在依赖（后一站点排序基于前一站点顺序），故按位点串行；
/// 当单倍型数 `k` 足够大时，对每个位点的稳定排序使用 rayon 并行排序，否则退回串行以避免调度开销。
///
/// 真正的并行收益在 [`build_genotype_matrix_parallel`]（按样本并行）与容器分块压缩。
pub fn encode_pbwt_parallel(mat: &GenotypeMatrix) -> PbwEncoded {
    let k = mat.k;
    let use_par = k >= 4096;
    let mut order: Vec<u32> = (0..k as u32).collect();
    let mut sorted_columns = Vec::with_capacity(mat.m);
    let mut prefix = Vec::with_capacity(mat.m);
    let mut orders = Vec::with_capacity(mat.m);
    for site in 0..mat.m {
        let col = &mat.alleles[site];
        if use_par {
            order.par_sort_by_key(|&h| col[h as usize]);
        } else {
            order.sort_by_key(|&h| col[h as usize]);
        }
        let sc: Vec<u16> = order.iter().map(|&h| col[h as usize]).collect();
        let pfx = compute_prefix(&sc);
        sorted_columns.push(sc);
        prefix.push(pfx);
        orders.push(order.clone());
    }
    PbwEncoded { m: mat.m, k, sorted_columns, prefix, order: orders, final_order: order }
}

/// 计算前缀数组（游程内序号）。
fn compute_prefix(sorted_col: &[u16]) -> Vec<u32> {
    let mut p = vec![0u32; sorted_col.len()];
    for i in 1..sorted_col.len() {
        p[i] = if sorted_col[i] == sorted_col[i - 1] { p[i - 1] + 1 } else { 0 };
    }
    p
}

/// 由编码结果还原单倍型矩阵（串行）。
pub fn decode_pbwt(enc: &PbwEncoded) -> GenotypeMatrix {
    let mut alleles = vec![vec![0u16; enc.k]; enc.m];
    #[expect(clippy::needless_range_loop, reason = "按 site 索引多个并行数组")]
    for site in 0..enc.m {
        let ord = &enc.order[site];
        let sc = &enc.sorted_columns[site];
        for pos in 0..enc.k {
            alleles[site][ord[pos] as usize] = sc[pos];
        }
    }
    // 无法从矩阵反推样本/相位分组，这里返回按 hap 索引的矩阵（ploidy 未知，置 2）。
    GenotypeMatrix { m: enc.m, n_samples: enc.k / 2, ploidy: 2, k: enc.k, alleles }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mat(rows: &[&[u16]]) -> GenotypeMatrix {
        let m = rows.len();
        let k = rows[0].len();
        GenotypeMatrix {
            m,
            n_samples: k / 2,
            ploidy: 2,
            k,
            alleles: rows.iter().map(|r| r.to_vec()).collect(),
        }
    }

    #[test]
    fn pbwt_roundtrip() {
        let a = mat(&[&[0, 1, 0, 1, 1, 0], &[1, 1, 0, 0, 1, 0], &[0, 0, 0, 1, 1, 1]]);
        let enc = encode_pbwt(&a);
        let back = decode_pbwt(&enc);
        assert_eq!(back.alleles, a.alleles);
    }

    #[test]
    fn parallel_equals_serial() {
        // 较大随机矩阵
        let m = 50;
        let k = 200;
        let mut alleles = Vec::with_capacity(m);
        let mut seed = 12345u32;
        for _ in 0..m {
            let row: Vec<u16> = (0..k)
                .map(|_| {
                    seed = seed.wrapping_mul(1103515245).wrapping_add(12345);
                    (seed >> 16) as u16 % 2
                })
                .collect();
            alleles.push(row);
        }
        let a = GenotypeMatrix { m, n_samples: k / 2, ploidy: 2, k, alleles };
        let s = encode_pbwt(&a);
        let p = encode_pbwt_parallel(&a);
        assert_eq!(s.sorted_columns, p.sorted_columns);
        assert_eq!(s.prefix, p.prefix);
        assert_eq!(s.final_order, p.final_order);
    }

    #[test]
    fn prefix_is_run_index() {
        let col = [0u16, 0, 0, 1, 1, 2];
        assert_eq!(compute_prefix(&col), vec![0, 1, 2, 0, 1, 0]);
    }

    #[test]
    fn sorted_columns_are_run_structured() {
        // 相同单倍型应被排到相邻位置（列出现游程）
        let a = mat(&[&[0, 0, 1, 1], &[0, 0, 1, 1]]);
        let enc = encode_pbwt(&a);
        // 最终排序后，两列都应是 0,0,1,1 的游程结构
        assert_eq!(enc.sorted_columns[1], vec![0, 0, 1, 1]);
    }
}
