//! md5 分发清单（content_md5）测试：压缩/解压两端的内容物 md5 一致且等于明文 md5。
use genozip_rs::compress::Strategy;
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::fastq::Fastq;
use md5::Digest;

const SAMPLE: &[u8] = b"\
@read1
ACGTACGTACGTACGTACGT
+
IIIIIIIIIIIIIIIIIIII
@read2
TTTTGGGGCCCCAAAAGGGG
+
!!!!!!!!!!!!!!!!!!!!
@read3
ACGTNACGTNACGTNACGTN
+
ABABABABABABABABABAB
";

fn opts(vblock_bytes: usize) -> CompressOptions {
    CompressOptions {
        vblock_bytes,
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

fn expected_md5(data: &[u8]) -> [u8; 16] {
    let mut h = md5::Md5::new();
    h.update(data);
    h.finalize().into()
}

#[test]
fn content_md5_matches_plaintext_single_vblock() {
    let mut out = Vec::new();
    let st =
        container::compress_stream(SAMPLE, &mut out, &Fastq, &opts(1 << 30), "x.fastq.gz").unwrap();
    assert_eq!(st.content_md5, expected_md5(SAMPLE));
    assert_eq!(container::md5_hex(&st.content_md5), hex_of(SAMPLE));

    // 串行解压：明文一致 + content_md5 一致
    let mut back = Vec::new();
    let st2 = container::decompress_stream(&out[..], &mut back, None).unwrap();
    assert_eq!(back, SAMPLE);
    assert_eq!(st2.content_md5, expected_md5(SAMPLE));
}

#[test]
fn content_md5_matches_plaintext_multi_vblock_parallel() {
    // 极小 VBlock 强制多块，覆盖跨块顺序与末尾换行裁剪路径
    let mut out = Vec::new();
    let st = container::compress_stream(SAMPLE, &mut out, &Fastq, &opts(16), "x.fastq.gz").unwrap();
    assert_eq!(st.content_md5, expected_md5(SAMPLE));

    for flavor in [container::OutFlavor::Plain, container::OutFlavor::GzipMember] {
        let mut back = Vec::new();
        let st2 =
            container::decompress_parallel(&out[..], &mut back, None, 4, 6, flavor).unwrap();
        assert_eq!(st2.content_md5, expected_md5(SAMPLE), "flavor={flavor:?}");
    }
}

#[test]
fn plain_input_content_md5_is_file_md5() {
    // 明文输入（非 .gz）：content_md5 = 文件本身 md5，与 `md5sum x.fastq` 对账
    let raw: Vec<u8> = (0..500)
        .flat_map(|i| {
            format!(
                "@read{i}\nACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
            )
            .into_bytes()
        })
        .collect();
    let mut out = Vec::new();
    let st = container::compress_stream(&raw[..], &mut out, &Fastq, &opts(1 << 20), "x.fastq")
        .unwrap();
    assert_eq!(st.content_md5, expected_md5(&raw));
}

fn hex_of(data: &[u8]) -> String {
    container::md5_hex(&expected_md5(data))
}
