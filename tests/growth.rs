use assert_cmd::prelude::*; // Add methods on commands
use flate2::{write::GzEncoder, Compression};
use predicates::prelude::*; // Used for writing assertions
use std::io::Write;
use std::process::Command; // Run programs
use tempfile::Builder;

#[test]
fn growth_table_gets_written_successfully() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = Command::cargo_bin("panacus")?;

    cmd.arg("growth")
        .arg("tests/test_files/t_groups.hist.tsv")
        .arg("--hist");
    cmd.assert()
        .success()
        .stdout(predicate::str::contains("panacus\thist\tgrowth"));
    Ok(())
}

#[test]
fn growth_reads_coverage_header_without_zero_bin() -> Result<(), Box<dyn std::error::Error>> {
    let mut file = Builder::new().suffix(".tsv").tempfile()?;
    writeln!(file, "panacus\thist\ncoverage\tnode\n1\t21604\n2\t10241")?;
    let mut cmd = Command::cargo_bin("panacus")?;
    cmd.arg("growth").arg(file.path()).arg("--hist");
    cmd.assert()
        .success()
        .stdout(predicate::str::contains("0\t0\t0\n"))
        .stdout(predicate::str::contains("2\t10241\t31845\n"));
    Ok(())
}

#[test]
fn growth_reads_compressed_histogram_and_selected_column() -> Result<(), Box<dyn std::error::Error>>
{
    let mut file = Builder::new().suffix(".tsv.gz").tempfile()?;
    let mut encoder = GzEncoder::new(&mut file, Compression::default());
    encoder.write_all(b"panacus\thist\thist\ncount\tnode\tbp\n0\t5\t20\n1\t2\t10\n2\t3\t30\n")?;
    encoder.finish()?;
    Command::cargo_bin("panacus")?
        .arg("growth")
        .arg(file.path())
        .args(["--count", "bp", "--hist"])
        .assert()
        .success()
        .stdout(predicate::str::contains("count\tbp\tbp\n"))
        .stdout(predicate::str::contains("2\t30\t40\n"));
    Ok(())
}

#[test]
fn growth_from_generated_histogram_matches_gfa() -> Result<(), Box<dyn std::error::Error>> {
    let graph = "tests/test_files/t_groups.gfa";
    let histogram = Command::cargo_bin("panacus")?
        .arg("hist")
        .args(["--count", "bp"])
        .arg(graph)
        .assert()
        .success()
        .get_output()
        .stdout
        .clone();
    let mut file = Builder::new().suffix(".tsv").tempfile()?;
    file.write_all(&histogram)?;
    let mut outputs = Vec::new();
    for input in [std::path::Path::new(graph), file.path()] {
        let output = Command::cargo_bin("panacus")?
            .arg("growth")
            .arg(input)
            .args([
                "--coverage",
                "1,2",
                "--quorum",
                "0,0.5",
                "--hist",
                "--count",
                "bp",
            ])
            .assert()
            .success()
            .get_output()
            .stdout
            .clone();
        outputs.push(
            String::from_utf8(output)?
                .lines()
                .filter(|line| !line.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n"),
        );
    }
    assert_eq!(outputs[0], outputs[1]);
    Ok(())
}

#[test]
fn growth_from_vcf_histogram_matches_vcf() -> Result<(), Box<dyn std::error::Error>> {
    let mut vcf = Builder::new().suffix(".vcf").tempfile()?;
    writeln!(
        vcf,
        "##fileformat=VCFv4.2\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n\
         chr1\t10\t.\tA\tACGT\t.\t.\t.\tGT\t0|1\t0|0\t1|1\n\
         chr1\t20\t.\tA\tC\t.\t.\t.\tGT\t0|1\t0|0\t0|0"
    )?;
    let mut yaml = Builder::new().suffix(".yaml").tempfile()?;
    writeln!(
        yaml,
        "- !Vcf\n  file: {}\n  analyses:\n    - !Growth\n      add_hist: true\n- !Config\n  output: Txt",
        vcf.path().display()
    )?;
    let table_of = |args: &[&std::ffi::OsStr]| -> Result<String, Box<dyn std::error::Error>> {
        let assert = Command::cargo_bin("panacus")?.args(args).assert().success();
        Ok(String::from_utf8(assert.get_output().stdout.clone())?
            .lines()
            .filter(|line| !line.is_empty() && !line.starts_with('#'))
            .collect::<Vec<_>>()
            .join("\n"))
    };
    let expected = table_of(&["report".as_ref(), yaml.path().as_os_str()])?;
    assert!(expected.contains("count\tAltAlleleLength\tAltAlleleLength\n"));

    let mut file = Builder::new().suffix(".tsv").tempfile()?;
    writeln!(file, "{}", expected)?;
    let tsv = file.path().as_os_str();
    let growth = table_of(&["growth".as_ref(), tsv, "--hist".as_ref()])?;
    assert_eq!(growth, expected);
    let count = "--count=AltAlleleLength".as_ref();
    let growth = table_of(&["growth".as_ref(), tsv, "--hist".as_ref(), count])?;
    assert_eq!(growth, expected);
    Ok(())
}

#[test]
fn growth_rejects_unknown_count_for_graphs() -> Result<(), Box<dyn std::error::Error>> {
    Command::cargo_bin("panacus")?
        .args(["growth", "tests/test_files/t_groups.gfa"])
        .args(["--count", "AltAlleleLength"])
        .assert()
        .failure()
        .stderr(predicate::str::contains("node, bp, edge"));
    Ok(())
}

#[test]
fn growth_rejects_invalid_tsv_and_gfa_only_options() -> Result<(), Box<dyn std::error::Error>> {
    let mut file = Builder::new().suffix(".tsv").tempfile()?;
    writeln!(file, "panacus\thist\ncoverage\tnode\n1\tbad")?;
    Command::cargo_bin("panacus")?
        .arg("growth")
        .arg(file.path())
        .assert()
        .failure()
        .stderr(predicate::str::contains("Invalid histogram count"));
    Command::cargo_bin("panacus")?
        .arg("growth")
        .arg("tests/test_files/t_groups.hist.tsv")
        .arg("--groupby-sample")
        .assert()
        .failure()
        .stderr(predicate::str::contains("require GFA input"));
    Ok(())
}

#[test]
fn growth_html_gets_written_successfully() -> Result<(), Box<dyn std::error::Error>> {
    let mut cmd = Command::cargo_bin("panacus")?;

    cmd.arg("report").arg("tests/test_files/growth.yaml");
    cmd.assert()
        .success()
        .stdout(predicate::str::contains("<div id=\"chart-bar-pan-growth"))
        .stdout(predicate::str::contains("panacus\tgrowth"));
    Ok(())
}
