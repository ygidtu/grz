//! 无符号 LEB128 变长整数（varint）编解码。
//!
//! 用于在“长度列”里紧凑地存放每条记录各字段的字节长度。
use crate::error::{GzError, GzResult};

/// 写入一个 varint。
pub fn write_varint(out: &mut Vec<u8>, mut v: u64) {
    loop {
        let byte = (v & 0x7F) as u8;
        v >>= 7;
        if v == 0 {
            out.push(byte);
            break;
        } else {
            out.push(byte | 0x80);
        }
    }
}

/// 从 `buf[*pos..]` 读取一个 varint，并推进 `*pos`。
pub fn read_varint(buf: &[u8], pos: &mut usize) -> GzResult<u64> {
    let mut result: u64 = 0;
    let mut shift = 0u32;
    loop {
        if *pos >= buf.len() {
            return Err(GzError::InvalidFile("varint 越界（数据被截断）".into()));
        }
        let byte = buf[*pos];
        *pos += 1;
        result |= ((byte & 0x7F) as u64) << shift;
        if byte & 0x80 == 0 {
            break;
        }
        shift += 7;
        if shift >= 64 {
            return Err(GzError::InvalidFile("varint 超过 64 位".into()));
        }
    }
    Ok(result)
}

/// 把一组长度打包成 varint 序列（“长度列”）。
pub fn pack_lengths(lengths: &[usize]) -> Vec<u8> {
    let mut out = Vec::new();
    write_varint(&mut out, lengths.len() as u64);
    for &l in lengths {
        write_varint(&mut out, l as u64);
    }
    out
}

/// 解包 varint 序列为长度列表。
pub fn unpack_lengths(buf: &[u8]) -> GzResult<Vec<usize>> {
    let mut pos = 0usize;
    let count = read_varint(buf, &mut pos)? as usize;
    let mut out = Vec::with_capacity(count.min(1 << 20));
    for _ in 0..count {
        let l = read_varint(buf, &mut pos)?;
        out.push(l as usize);
    }
    Ok(out)
}

// ------------------------- zigzag + 差分（gpos 思想） -------------------------

/// 写 zigzag 编码的有符号整数（小绝对值→小 varint）。
pub fn write_zigzag(out: &mut Vec<u8>, v: i64) {
    write_varint(out, ((v << 1) ^ (v >> 63)) as u64);
}

/// 读 zigzag 编码的有符号整数。
pub fn read_zigzag(buf: &[u8], pos: &mut usize) -> GzResult<i64> {
    let u = read_varint(buf, pos)?;
    Ok(((u >> 1) as i64) ^ -((u & 1) as i64))
}

/// 把 i32 序列编码为“前向差分 + zigzag varint”（gpos：相邻坐标差很小）。
pub fn pack_delta_i32(vals: &[i32]) -> Vec<u8> {
    let mut out = Vec::new();
    write_varint(&mut out, vals.len() as u64);
    let mut prev: i64 = 0;
    for &v in vals {
        write_zigzag(&mut out, v as i64 - prev);
        prev = v as i64;
    }
    out
}

/// 解码 [`pack_delta_i32`]。
pub fn unpack_delta_i32(buf: &[u8]) -> GzResult<Vec<i32>> {
    let mut pos = 0usize;
    let count = read_varint(buf, &mut pos)? as usize;
    let mut out = Vec::with_capacity(count.min(1 << 20));
    let mut prev: i64 = 0;
    for _ in 0..count {
        let d = read_zigzag(buf, &mut pos)?;
        prev += d;
        out.push(prev as i32);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varint_roundtrip() {
        let values = [0u64, 1, 127, 128, 300, 65535, 1 << 20, u64::MAX];
        let mut buf = Vec::new();
        for v in values {
            write_varint(&mut buf, v);
        }
        let mut pos = 0;
        for v in values {
            assert_eq!(read_varint(&buf, &mut pos).unwrap(), v);
        }
        assert_eq!(pos, buf.len());
    }

    #[test]
    fn lengths_roundtrip() {
        let l = vec![4usize, 20, 20, 0, 1000];
        let packed = pack_lengths(&l);
        assert_eq!(unpack_lengths(&packed).unwrap(), l);
    }

    #[test]
    fn delta_i32_roundtrip() {
        let vals = [0i32, 1, 5, 5, 100, -3, i32::MIN, i32::MAX, 7];
        let packed = pack_delta_i32(&vals);
        assert_eq!(unpack_delta_i32(&packed).unwrap().as_slice(), &vals);
    }

    #[test]
    fn delta_shrinks_sorted_positions() {
        let vals: Vec<i32> = (0..1000).map(|i| i * 3).collect();
        let packed = pack_delta_i32(&vals);
        assert!(packed.len() < vals.len() * 4, "delta 应显著小于定宽 i32: {}", packed.len());
    }
}
