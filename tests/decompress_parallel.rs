//! 并行解压正确性：与串行一致、multi-member gzip 可被标准解码器读取、
//! 末尾换行裁剪、线程数无关、损坏可检测。
use flate2::read::MultiGzDecoder;
use genozip_rs::compress::Strategy;
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::fastq::Fastq;
use genozip_rs::synth;
use std::io::Read;

fn opts(vb: usize) -> CompressOptions {
    CompressOptions {
        vblock_bytes: vb,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: None,
        embed_reference: false,
        fast: false,
        best: false,
    }
}

fn parallel_plain(container: &[u8], threads: usize) -> Vec<u8> {
    let mut out = Vec::new();
    container::decompress_parallel(container, &mut out, None, threads, 6, container::OutFlavor::Plain).unwrap();
    out
}

#[test]
fn parallel_plain_equals_serial_many_vblocks() {
    let raw = synth::synth_fastq(5000, 80, 77);
    let c = container::compress(&raw, &Fastq, &opts(4096)).unwrap(); // 多 VBlock
    let serial = container::decompress(&c).unwrap();
    assert_eq!(serial, raw);
    for t in [1usize, 2, 4, 8] {
        assert_eq!(parallel_plain(&c, t), raw, "threads={t} 明文应与串行一致");
    }
}

#[test]
fn parallel_gzip_output_is_multimember_and_lossless() {
    let raw = synth::synth_fastq(5000, 80, 78);
    let c = container::compress(&raw, &Fastq, &opts(8192)).unwrap();
    let mut gz = Vec::new();
    container::decompress_parallel(&c[..], &mut gz, None, 4, 6, container::OutFlavor::GzipMember).unwrap();
    // 输出必须是合法（multi-member）gzip，解压回原始明文
    let mut back = Vec::new();
    MultiGzDecoder::new(&gz[..]).read_to_end(&mut back).unwrap();
    assert_eq!(back, raw);
}

#[test]
fn parallel_gzip_handles_no_trailing_newline() {
    // 末尾无换行的 FASTQ：并行 gzip 解压应字节级还原（末尾换行按 original_size 裁剪）
    let full = synth::synth_fastq(1000, 60, 79);
    let raw = &full[..full.len() - 1]; // 去掉末尾 \n
    let c = container::compress(raw, &Fastq, &opts(4096)).unwrap();
    let mut gz = Vec::new();
    container::decompress_parallel(&c[..], &mut gz, None, 4, 6, container::OutFlavor::GzipMember).unwrap();
    let mut back = Vec::new();
    MultiGzDecoder::new(&gz[..]).read_to_end(&mut back).unwrap();
    assert_eq!(back, raw);
}

#[test]
fn parallel_detects_corruption() {
    let raw = synth::synth_fastq(2000, 60, 80);
    let c = container::compress(&raw, &Fastq, &opts(4096)).unwrap();
    let mut bad = c.clone();
    let mid = bad.len() / 2;
    bad[mid] ^= 0xFF;
    let mut out = Vec::new();
    assert!(container::decompress_parallel(&bad[..], &mut out, None, 4, 6, container::OutFlavor::GzipMember).is_err());
}

#[test]
fn read_header_peek_works() {
    let raw = synth::synth_fastq(1000, 60, 90);
    let c = container::compress(&raw, &Fastq, &opts(1 << 20)).unwrap();
    let mut cur = &c[..];
    let h = container::read_header(&mut cur).unwrap();
    assert_eq!(h.format_id, container::FORMAT_FASTQ);
    assert!(!h.ref_present);
}

#[test]
fn streaming_reader_decompress_matches() {
    // 从 BufReader<Cursor> 流式解压（非 &[u8] 切片），结果应与串行一致。
    let raw = synth::synth_fastq(4000, 70, 91);
    let c = container::compress(&raw, &Fastq, &opts(4096)).unwrap();
    let mut out = Vec::new();
    let reader = std::io::BufReader::new(std::io::Cursor::new(&c[..]));
    container::decompress_parallel(reader, &mut out, None, 4, 6, container::OutFlavor::Plain).unwrap();
    assert_eq!(out, raw);
}
