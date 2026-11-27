use std::fs;
use std::io::Write;

use assert_cmd::Command;
use byteorder::{LittleEndian, WriteBytesExt};
use flate2::write::ZlibEncoder;
use flate2::Compression;
use predicates::prelude::*;
use tempfile::{tempdir, NamedTempFile};

#[test]
fn run_requires_exactly_one_input_source() {
    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args(["run", "--fasta", "dummy.fa", "--output", "out.tsv"]);
    cmd.assert().failure().stderr(predicate::str::contains(
        "Provide exactly one of --bam, --cool, or --hic",
    ));

    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "run", "--bam", "a.bam", "--cool", "b.cool", "--fasta", "dummy.fa", "--output", "out.tsv",
    ]);
    cmd.assert().failure().stderr(predicate::str::contains(
        "Provide exactly one of --bam, --cool, or --hic",
    ));
}

#[test]
fn run_rejects_missing_input_file() {
    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "run",
        "--bam",
        "/nonexistent/sample.bam",
        "--fasta",
        "/nonexistent/ref.fa",
        "--output",
        "out.tsv",
    ]);
    cmd.assert()
        .failure()
        .stderr(predicate::str::contains("--bam file not found"));
}

#[test]
fn run_rejects_missing_fasta_file() {
    let dir = tempdir().unwrap();
    let fake_bam = dir.path().join("test.bam");
    fs::write(&fake_bam, b"fake").unwrap();

    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "run",
        "--bam",
        fake_bam.to_str().unwrap(),
        "--fasta",
        "/nonexistent/ref.fa",
        "--output",
        "out.tsv",
    ]);
    cmd.assert()
        .failure()
        .stderr(predicate::str::contains("--fasta file not found"));
}

#[test]
fn correct_cli_generates_output_from_counts_and_fasta() {
    let dir = tempdir().unwrap();
    let counts = dir.path().join("counts.tsv");
    let fasta = dir.path().join("mini.fa");
    let output = dir.path().join("corrected.tsv");

    fs::write(
        &counts,
        concat!(
            "chrom\tstart\tend\tcount\tgc\n",
            "chr1\t0\t4\t10\t0.0\n",
            "chr1\t4\t8\t20\t0.0\n",
            "chr1\t8\t12\t10\t0.0\n",
        ),
    )
    .unwrap();
    fs::write(&fasta, ">chr1\nACGTACGTACGT\n").unwrap();

    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "correct",
        "--counts",
        counts.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--gc-method",
        "loess",
    ]);
    cmd.assert().success();

    let content = fs::read_to_string(output).unwrap();
    assert!(content.contains("chrom\tstart\tend\tlog2_ratio"));
    assert!(content.contains("chr1\t0\t4"));
}

#[test]
fn segment_and_call_cli_round_trip_on_synthetic_data() {
    let dir = tempdir().unwrap();
    let corrected = dir.path().join("corrected.tsv");
    let segments = dir.path().join("segments.tsv");
    let calls = dir.path().join("calls.tsv");

    fs::write(
        &corrected,
        concat!(
            "chrom\tstart\tend\tlog2_ratio\n",
            "chr1\t0\t50\t0.0\n",
            "chr1\t50\t100\t0.0\n",
            "chr1\t100\t150\t0.0\n",
            "chr1\t150\t200\t0.0\n",
            "chr1\t200\t250\t0.0\n",
            "chr1\t250\t300\t2.0\n",
            "chr1\t300\t350\t2.0\n",
            "chr1\t350\t400\t2.0\n",
            "chr1\t400\t450\t2.0\n",
            "chr1\t450\t500\t2.0\n",
        ),
    )
    .unwrap();

    let mut segment_cmd = Command::cargo_bin("cnatrace").unwrap();
    segment_cmd.args([
        "segment",
        "--corrected",
        corrected.to_str().unwrap(),
        "--output",
        segments.to_str().unwrap(),
    ]);
    segment_cmd.assert().success();

    let mut call_cmd = Command::cargo_bin("cnatrace").unwrap();
    call_cmd.args([
        "call",
        "--segments",
        segments.to_str().unwrap(),
        "--output",
        calls.to_str().unwrap(),
    ]);
    call_cmd.assert().success();

    let content = fs::read_to_string(calls).unwrap();
    assert!(content.contains("cn_state"));
    assert!(content.contains("chr1"));
}

#[test]
fn run_cool_output_dir_writes_contract_files() {
    let dir = tempdir().unwrap();
    let cool = build_minimal_cool_file(false);
    let fasta = dir.path().join("mini.fa");
    let output_dir = dir.path().join("cool_out");

    fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();

    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "run",
        "--cool",
        cool.path().to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--bin-size",
        "50",
        "--gc-method",
        "none",
        "--sample-id",
        "test_cool",
        "--assay",
        "HiC",
        "--reference",
        "hg38",
        "--output-dir",
        output_dir.to_str().unwrap(),
    ]);
    cmd.assert().success();

    let profile = output_dir.join("test_cool.cn_profile.tsv");
    let manifest = output_dir.join("test_cool.run_manifest.tsv");
    let summary = output_dir.join("test_cool.run_summary.json");

    assert!(profile.exists());
    assert!(manifest.exists());
    assert!(summary.exists());

    let summary_text = fs::read_to_string(summary).unwrap();
    assert!(summary_text.contains("\"sample_id\": \"test_cool\""));
    assert!(summary_text.contains("\"input_type\": \"cool\""));
    // The coordinate space the profile was built in, taken from the cooler's
    // chroms table — so the report never infers sizes from an assembly name.
    // Not BAM-only: .cool/.hic inputs must carry it too.
    assert!(
        summary_text.contains("\"chrom_lengths\""),
        "run_summary.json must record chromosome lengths for .cool inputs too: {summary_text}"
    );
}

#[test]
fn run_hic_output_dir_writes_contract_files() {
    let dir = tempdir().unwrap();
    let hic = build_minimal_hic_file();
    let fasta = dir.path().join("mini.fa");
    let output_dir = dir.path().join("sample_out");

    fs::write(&fasta, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();

    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "run",
        "--hic",
        hic.path().to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--bin-size",
        "60",
        "--gc-method",
        "none",
        "--sample-id",
        "test_hic",
        "--assay",
        "HiC",
        "--reference",
        "hg38",
        "--output-dir",
        output_dir.to_str().unwrap(),
    ]);
    cmd.assert().success();

    let profile = output_dir.join("test_hic.cn_profile.tsv");
    let manifest = output_dir.join("test_hic.run_manifest.tsv");
    let summary = output_dir.join("test_hic.run_summary.json");

    assert!(profile.exists());
    assert!(manifest.exists());
    assert!(summary.exists());

    let manifest_text = fs::read_to_string(manifest).unwrap();
    assert!(manifest_text.contains("sample_id\ttest_hic"));
    assert!(manifest_text.contains("assay\tHiC"));

    let summary_text = fs::read_to_string(summary).unwrap();
    assert!(summary_text.contains("\"sample_id\": \"test_hic\""));
    assert!(summary_text.contains("\"input_type\": \"hic\""));
    assert!(summary_text.contains("\"runtime_total_s\":"));
    assert!(summary_text.contains("\"cn_state_2\":"));
}

#[test]
fn summarize_runs_aggregates_run_summary_files() {
    let dir = tempdir().unwrap();
    let results_dir = dir.path().join("results");
    let sample_a = results_dir.join("sample_a");
    let sample_b = results_dir.join("nested/sample_b");
    fs::create_dir_all(&sample_a).unwrap();
    fs::create_dir_all(&sample_b).unwrap();

    fs::write(
        sample_a.join("run_summary.json"),
        r#"{
  "sample_id": "sample_a",
  "input_type": "bam",
  "input_path": "/data/sample_a.bam",
  "fasta": "/ref/hg38.fa",
  "assay": "WGS",
  "reference": "hg38",
  "bin_size": 50000,
  "method": "hmm",
  "output_profile": "/results/sample_a/sample_a.cn_profile.tsv",
  "n_bins": 10,
  "n_segments": 2,
  "n_calls": 2
}"#,
    )
    .unwrap();
    fs::write(
        sample_b.join("run_summary.json"),
        r#"{
  "sample_id": "sample_b",
  "input_type": "hic",
  "input_path": "/data/sample_b.hic",
  "fasta": "/ref/hg38.fa",
  "assay": "HiC",
  "reference": "hg38",
  "bin_size": 50000,
  "method": "hmm",
  "output_profile": "/results/sample_b/sample_b.cn_profile.tsv",
  "n_bins": 12,
  "n_segments": 3,
  "n_calls": 3
}"#,
    )
    .unwrap();

    let out = results_dir.join("run_summaries.tsv");
    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "summarize-runs",
        "--results-dir",
        results_dir.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    cmd.assert().success();

    let text = fs::read_to_string(out).unwrap();
    assert!(text.contains("sample_id\tinput_type"));
    assert!(text.contains("sample_a\tbam"));
    assert!(text.contains("sample_b\thic"));
}

fn build_minimal_cool_file(as_mcool: bool) -> NamedTempFile {
    use hdf5::types::{FixedAscii, VarLenUnicode};
    use hdf5::File;
    use std::str::FromStr;

    let file = NamedTempFile::new().unwrap();
    let h5 = File::create(file.path()).unwrap();

    let group = if as_mcool {
        let resolutions = h5.create_group("resolutions").unwrap();
        resolutions.create_group("50").unwrap()
    } else {
        h5.group("/").unwrap()
    };

    group
        .new_attr::<u64>()
        .create("bin-size")
        .unwrap()
        .write_scalar(&50)
        .unwrap();
    let storage_mode = VarLenUnicode::from_str("symmetric-upper").unwrap();
    group
        .new_attr::<VarLenUnicode>()
        .create("storage-mode")
        .unwrap()
        .write_scalar(&storage_mode)
        .unwrap();

    let chroms = group.create_group("chroms").unwrap();
    chroms
        .new_dataset_builder()
        .with_data(&[FixedAscii::<4>::from_ascii("chr1").unwrap()])
        .create("name")
        .unwrap();
    chroms
        .new_dataset_builder()
        .with_data(&[100u64])
        .create("length")
        .unwrap();

    let bins = group.create_group("bins").unwrap();
    bins.new_dataset_builder()
        .with_data(&[0u32, 0u32])
        .create("chrom")
        .unwrap();
    bins.new_dataset_builder()
        .with_data(&[0u64, 50u64])
        .create("start")
        .unwrap();
    bins.new_dataset_builder()
        .with_data(&[50u64, 100u64])
        .create("end")
        .unwrap();

    let pixels = group.create_group("pixels").unwrap();
    pixels
        .new_dataset_builder()
        .with_data(&[0u64, 0u64, 1u64])
        .chunk((3,))
        .deflate(1)
        .create("bin1_id")
        .unwrap();
    pixels
        .new_dataset_builder()
        .with_data(&[0u64, 1u64, 1u64])
        .chunk((3,))
        .deflate(1)
        .create("bin2_id")
        .unwrap();
    pixels
        .new_dataset_builder()
        .with_data(&[5u32, 2u32, 3u32])
        .chunk((3,))
        .deflate(1)
        .create("count")
        .unwrap();

    // Close cleanly before the spawned cnatrace opens this file. Closing the File
    // alone does not do it: HDF5 keeps a file open until every object inside it is
    // released, so these group handles have to go first.
    //
    // Not what fixed the intermittent 'unable to lock file' failure — disabling
    // locking before HDF5 initialises, in main(), did (measured: 8/8 clean with
    // this hunk reverted). Kept because closing a file with live child handles is
    // wrong regardless.
    drop(pixels);
    drop(bins);
    drop(chroms);
    drop(group);
    h5.close().unwrap();
    file
}

fn build_minimal_hic_file() -> NamedTempFile {
    let mut payload = Vec::new();
    payload.write_i32::<LittleEndian>(3).unwrap();
    payload.write_i32::<LittleEndian>(0).unwrap();
    payload.write_i32::<LittleEndian>(0).unwrap();
    payload.write_i8(0).unwrap();
    payload.write_i8(1).unwrap();
    payload.write_i16::<LittleEndian>(2).unwrap();
    payload.write_i16::<LittleEndian>(0).unwrap();
    payload.write_i16::<LittleEndian>(2).unwrap();
    payload.write_i16::<LittleEndian>(0).unwrap();
    payload.write_i16::<LittleEndian>(5).unwrap();
    payload.write_i16::<LittleEndian>(1).unwrap();
    payload.write_i16::<LittleEndian>(2).unwrap();
    payload.write_i16::<LittleEndian>(1).unwrap();
    payload.write_i16::<LittleEndian>(1).unwrap();
    payload.write_i16::<LittleEndian>(1).unwrap();
    payload.write_i16::<LittleEndian>(3).unwrap();

    let mut encoder = ZlibEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(&payload).unwrap();
    let compressed_block = encoder.finish().unwrap();

    let mut bytes = Vec::new();
    bytes.extend_from_slice(b"HIC\0");
    bytes.write_i32::<LittleEndian>(8).unwrap();
    bytes.write_i64::<LittleEndian>(0).unwrap();
    bytes.extend_from_slice(b"test\0");
    bytes.write_i32::<LittleEndian>(0).unwrap();
    bytes.write_i32::<LittleEndian>(1).unwrap();
    bytes.extend_from_slice(b"chr1\0");
    bytes.write_i32::<LittleEndian>(100).unwrap();
    bytes.write_i32::<LittleEndian>(1).unwrap();
    bytes.write_i32::<LittleEndian>(50).unwrap();

    let master_index = bytes.len() as u64;

    bytes.write_i32::<LittleEndian>(0).unwrap();
    bytes.write_i32::<LittleEndian>(1).unwrap();
    bytes.extend_from_slice(b"0_0\0");
    let pair_offset_placeholder = bytes.len();
    bytes.write_i64::<LittleEndian>(0).unwrap();
    bytes.write_i32::<LittleEndian>(0).unwrap();

    let pair_offset = bytes.len() as u64;
    bytes.write_i32::<LittleEndian>(0).unwrap();
    bytes.write_i32::<LittleEndian>(0).unwrap();
    bytes.write_i32::<LittleEndian>(1).unwrap();
    bytes.extend_from_slice(b"BP\0");
    for _ in 0..5 {
        bytes.write_i32::<LittleEndian>(0).unwrap();
    }
    bytes.write_i32::<LittleEndian>(50).unwrap();
    bytes.write_i32::<LittleEndian>(2).unwrap();
    bytes.write_i32::<LittleEndian>(2).unwrap();
    bytes.write_i32::<LittleEndian>(1).unwrap();
    bytes.write_i32::<LittleEndian>(0).unwrap();
    let block_offset_placeholder = bytes.len();
    bytes.write_i64::<LittleEndian>(0).unwrap();
    bytes
        .write_i32::<LittleEndian>(compressed_block.len() as i32)
        .unwrap();

    let block_offset = bytes.len() as u64;
    bytes.extend_from_slice(&compressed_block);

    {
        let mut cur = std::io::Cursor::new(&mut bytes);
        cur.set_position(4);
        cur.write_i32::<LittleEndian>(8).unwrap();
        cur.write_i64::<LittleEndian>(master_index as i64).unwrap();
        cur.set_position(pair_offset_placeholder as u64);
        cur.write_i64::<LittleEndian>(pair_offset as i64).unwrap();
        cur.set_position(block_offset_placeholder as u64);
        cur.write_i64::<LittleEndian>(block_offset as i64).unwrap();
    }

    let mut file = NamedTempFile::new().unwrap();
    file.write_all(&bytes).unwrap();
    file.flush().unwrap();
    file
}

/// hmm was removed from --gc-method: it normalises each bin by its own fitted
/// depth state, which removes the copy-number signal. It lives at --segmenter hmm.
#[test]
fn run_rejects_hmm_as_a_gc_method() {
    let dir = tempdir().unwrap();
    let fake_bam = dir.path().join("test.bam");
    fs::write(&fake_bam, b"fake").unwrap();
    let fasta = dir.path().join("ref.fa");
    fs::write(&fasta, b">chr1\nACGT\n").unwrap();

    let mut cmd = Command::cargo_bin("cnatrace").unwrap();
    cmd.args([
        "run",
        "--bam",
        fake_bam.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--gc-method",
        "hmm",
        "--output",
        dir.path().join("out.tsv").to_str().unwrap(),
    ]);
    cmd.assert()
        .failure()
        .stderr(predicate::str::contains("--segmenter hmm"));
}

/// Two runs sharing one --output-dir must not overwrite each other's metadata.
///
/// They used to: the summary and manifest were bare `run_summary.json` /
/// `run_manifest.tsv`, so the second run replaced the first's. The earlier profile
/// was then reported against the other sample's metadata — and from v0.7.1 its
/// recorded chromosome lengths, so a mouse profile could be laid out on human
/// coordinates. Two samples of the same genome collided with no warning at all.
#[test]
fn two_runs_in_one_output_dir_keep_separate_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("shared");
    let fa = dir.path().join("mini.fa");
    fs::write(&fa, ">chr1\nACGTACGTACGTACGTACGT\n").unwrap();

    let cools: Vec<NamedTempFile> = (0..2).map(|_| build_minimal_cool_file(false)).collect();
    for (sample, cool) in ["sample_a", "sample_b"].iter().zip(&cools) {
        let mut cmd = Command::cargo_bin("cnatrace").unwrap();
        cmd.args([
            "run",
            "--cool",
            cool.path().to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--bin-size",
            "50",
            "--gc-method",
            "none",
            "--sample-id",
            sample,
            "--assay",
            "HiC",
            "--reference",
            "hg38",
            "--output-dir",
            out.to_str().unwrap(),
        ]);
        cmd.assert().success();
    }

    for sample in ["sample_a", "sample_b"] {
        let summary = out.join(format!("{sample}.run_summary.json"));
        assert!(summary.exists(), "{sample} lost its run_summary.json");
        let text = fs::read_to_string(&summary).unwrap();
        assert!(
            text.contains(&format!("\"sample_id\": \"{sample}\"")),
            "{sample}.run_summary.json describes a different sample: {text}"
        );
        assert!(out.join(format!("{sample}.run_manifest.tsv")).exists());
        assert!(out.join(format!("{sample}.cn_profile.tsv")).exists());
    }
}

/// Per-bin output is on by default since v0.7.1.
///
/// The report's bin scatter is the layer that shows what the segments were drawn
/// from, and it is simply missing when cn_bins.tsv was not written — the report does
/// not and cannot say so. Defaulting it on costs 4.6 MB for a 25 kb WGS sample.
#[test]
fn per_bin_output_is_on_by_default_and_can_be_turned_off() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("mini.fa");
    fs::write(&fa, ">chr1\nACGTACGTACGTACGTACGT\n").unwrap();

    for (sample, extra, want_bins) in [
        ("on_by_default", None, true),
        ("opted_out", Some("--no-output-bins"), false),
        ("legacy_flag", Some("--output-bins"), true),
    ] {
        let cool = build_minimal_cool_file(false);
        let out = dir.path().join(sample);
        let mut cmd = Command::cargo_bin("cnatrace").unwrap();
        cmd.args([
            "run",
            "--cool",
            cool.path().to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--bin-size",
            "50",
            "--gc-method",
            "none",
            "--sample-id",
            sample,
            "--assay",
            "HiC",
            "--reference",
            "hg38",
            "--output-dir",
            out.to_str().unwrap(),
        ]);
        if let Some(f) = extra {
            cmd.arg(f);
        }
        cmd.assert().success();

        let bins = out.join(format!("{sample}.cn_bins.tsv"));
        assert_eq!(
            bins.exists(),
            want_bins,
            "{sample}: cn_bins.tsv presence should be {want_bins}"
        );
    }
}

/// Re-segmenting with a mask must record which mask it used.
///
/// The retroactive path (`segment --blacklist` from a retained cn_bins.tsv, no BAM)
/// produces a result whose mask is otherwise written down nowhere. Since "masked" means
/// whatever the supplied panel said it means, a profile that cannot name its panel
/// cannot be interpreted — two masks of different provenance give the same-looking file.
/// The input's own summary is carried forward so the assembly lengths and sample
/// identity survive the re-segmentation too.
#[test]
fn resegmenting_with_a_mask_records_the_mask_and_carries_the_summary_forward() {
    let dir = tempdir().unwrap();
    let bins = dir.path().join("S.cn_bins.tsv");
    let mask = dir.path().join("panel.bed");
    let segs = dir.path().join("S.seg.tsv");

    let mut rows = String::from("chrom\tstart\tend\tlog2_ratio\n");
    for i in 0..40u64 {
        rows += &format!("chr1\t{}\t{}\t0.0\n", i * 50_000, (i + 1) * 50_000);
    }
    fs::write(&bins, rows).unwrap();
    // 15 bins, past --min-gap-bins 10, so it cuts and is reported
    fs::write(&mask, "chr1\t500000\t1250000\n").unwrap();
    // the summary the original run left beside the bins
    fs::write(
        dir.path().join("S.run_summary.json"),
        r#"{"sample_id":"S","input_type":"bam","input_path":"/data/S.bam",
            "fasta":"/ref/mm10.fa","reference":"mm10","bin_size":50000,
            "method":"loess","output_profile":"old","n_bins":40,"n_segments":1,
            "n_calls":1,"chrom_lengths":{"chr1":2000000}}"#,
    )
    .unwrap();

    Command::cargo_bin("cnatrace")
        .unwrap()
        .args([
            "segment",
            "--corrected",
            bins.to_str().unwrap(),
            "--blacklist",
            mask.to_str().unwrap(),
            "--output",
            segs.to_str().unwrap(),
        ])
        .assert()
        .success();

    let written = dir.path().join("S.run_summary.json");
    let text = fs::read_to_string(&written).unwrap();
    assert!(
        text.contains("\"mask_file\": \"panel.bed\""),
        "the mask must be named in the summary; got:\n{text}"
    );
    assert!(
        text.contains("\"mask_md5\""),
        "the md5 identifies the panel"
    );
    assert!(
        text.contains("\"masked_bp\": 750000"),
        "masked_bp is measured over bins; got:\n{text}"
    );
    assert!(
        text.contains("\"chr1\": 2000000"),
        "the input's chrom_lengths must survive, or the report loses the assembly"
    );
    assert!(
        text.contains("\"sample_id\": \"S\""),
        "sample identity must survive the re-segmentation"
    );
}
