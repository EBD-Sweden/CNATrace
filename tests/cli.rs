use std::fs;

use assert_cmd::Command;
use predicates::prelude::*;
use tempfile::tempdir;

#[test]
fn run_requires_exactly_one_input_source() {
    let mut cmd = Command::cargo_bin("cnunify").unwrap();
    cmd.args(["run", "--fasta", "dummy.fa", "--output", "out.tsv"]);
    cmd.assert().failure().stderr(predicate::str::contains(
        "Provide exactly one of --bam, --cool, or --hic",
    ));

    let mut cmd = Command::cargo_bin("cnunify").unwrap();
    cmd.args([
        "run", "--bam", "a.bam", "--cool", "b.cool", "--fasta", "dummy.fa", "--output", "out.tsv",
    ]);
    cmd.assert().failure().stderr(predicate::str::contains(
        "Provide exactly one of --bam, --cool, or --hic",
    ));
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

    let mut cmd = Command::cargo_bin("cnunify").unwrap();
    cmd.args([
        "correct",
        "--counts",
        counts.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--method",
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

    let mut segment_cmd = Command::cargo_bin("cnunify").unwrap();
    segment_cmd.args([
        "segment",
        "--corrected",
        corrected.to_str().unwrap(),
        "--output",
        segments.to_str().unwrap(),
    ]);
    segment_cmd.assert().success();

    let mut call_cmd = Command::cargo_bin("cnunify").unwrap();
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
