//! `--abundance-method` on the command line: what is shown, what is refused, what is written.
//! Also `--out-peptides` for a single run.
//! The input is synthetic: tryptic peptides of half of the proteins of a random database.

use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::path::Path;
use std::process::{Command, Output};

const RUNS: usize = 4;
/// Proteins in the database, enough for 1% FDR or, where only the method matters, too few.
const LARGE: usize = 300;
const SMALL: usize = 60;
const PROTON: f64 = 1.007_276_466;

/// (residue, monoisotopic mass, rough retention weight). No C or M: no modifications.
const RESIDUES: [(char, f64, f64); 16] = [
    ('G', 57.021464, 0.0),
    ('A', 71.037114, 0.5),
    ('S', 87.032028, 0.0),
    ('P', 97.052764, 0.8),
    ('V', 99.068414, 2.5),
    ('T', 101.047679, 0.3),
    ('L', 113.084064, 5.0),
    ('I', 113.084064, 4.5),
    ('N', 114.042927, -0.3),
    ('D', 115.026943, 0.0),
    ('Q', 128.058578, -0.2),
    ('E', 129.042593, 0.1),
    ('H', 137.058912, -1.0),
    ('F', 147.068414, 6.0),
    ('Y', 163.063329, 3.0),
    ('W', 186.079313, 7.0),
];

struct Random(u64);
impl Random {
    fn next(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) as usize) % n
    }
}

/// Writes proteins.fasta and returns (mass, retention time, protein) of the present peptides.
fn peptides(dir: &Path, proteins: usize) -> Vec<(f64, f64, usize)> {
    let (mut rng, mut fasta, mut present) = (Random(7), String::new(), Vec::new());
    for p in 0..proteins {
        writeln!(fasta, ">P{p:03}").unwrap();
        for _ in 0..12 {
            let (mut mass, mut rt) = (18.010565 + 128.094963, 5.0);
            for _ in 0..9 + rng.next(6) {
                let (aa, m, w) = RESIDUES[rng.next(RESIDUES.len())];
                fasta.push(aa);
                mass += m;
                rt += w;
            }
            fasta.push('K');
            if p < proteins / 2 {
                present.push((mass, rt, p));
            }
        }
        fasta.push('\n');
    }
    std::fs::write(dir.join("proteins.fasta"), fasta).unwrap();
    present
}

/// Protein 0 rises fourfold in runs 2 and 3; run 1 was loaded at twice the others.
fn intensity(row: usize, protein: usize, run: usize) -> f64 {
    let load = if run == 1 { 2.0 } else { 1.0 };
    let change = if protein == 0 && run >= 2 { 4.0 } else { 1.0 };
    1e6 * (1 + row % 7) as f64 * load * change
}

fn write_matrix(dir: &Path, proteins: usize, runs: usize) {
    let mut t = String::from("massCalib\tmz\tcharge\trtApex\tn_contributing_runs");
    (0..runs).for_each(|r| write!(t, "\trun{r}").unwrap());
    t.push('\n');
    for (i, (mass, rt, p)) in peptides(dir, proteins).into_iter().enumerate() {
        write!(
            t,
            "{mass:.6}\t{:.6}\t2\t{rt:.4}\t{runs}",
            mass / 2.0 + PROTON
        )
        .unwrap();
        (0..runs).for_each(|r| write!(t, "\t{}", intensity(i, p, r)).unwrap());
        t.push('\n');
    }
    std::fs::write(dir.join("matrix.tsv"), t).unwrap();
}

/// An evidence bundle (`--matrix-long`) with the same features observed in every run.
fn write_bundle(dir: &Path) {
    let list = peptides(dir, SMALL);
    let mut obs = String::from("run_id\tobservation_id\tconsensus_id\tis_primary\tis_seed\tfeature_mass\tfeature_mz\tfeature_charge\tfeature_rt\tfeature_combined_score\tfeature_n_isotopes\tfeature_intensity_apex\n");
    let mut cells = String::from("consensus_id\trun_id\textraction_kind\tobservation_id\tseed_run_id\tseed_observation_id\tmass\tmz\tcharge\trt\tcombined_score\tn_contributing_runs\tlfq_intensity\tlfq_q_value\tlfq_is_mbr\n");
    for r in 0..RUNS {
        for (i, (mass, rt, p)) in list.iter().enumerate() {
            let (mz, x) = (mass / 2.0 + PROTON, intensity(i, *p, r));
            writeln!(
                obs,
                "{r}\t{i}\t{i}\ttrue\t{}\t{mass:.6}\t{mz:.6}\t2\t{rt:.4}\t0.9\t3\t{x}",
                r == 0
            )
            .unwrap();
        }
    }
    for (i, (mass, rt, p)) in list.iter().enumerate() {
        for r in 0..RUNS {
            let (mz, x) = (mass / 2.0 + PROTON, intensity(i, *p, r));
            writeln!(cells, "{i}\t{r}\ttarget\t{i}\t0\t{i}\t{mass:.6}\t{mz:.6}\t2\t{rt:.4}\t0.9\t{RUNS}\t{x}\t0.001\tfalse").unwrap();
        }
    }
    let table = |name: &str, text: &str| {
        std::fs::write(dir.join(name), text).unwrap();
        let sha: String = Sha256::digest(text)
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        serde_json::json!({"path": name, "sha256": sha})
    };
    let runs: Vec<_> = (0..RUNS)
        .map(|r| serde_json::json!({"run_id": r, "name": format!("run{r}"), "n_observations": list.len()}))
        .collect();
    let manifest = serde_json::json!({"schema_version": 1, "n_consensus": list.len(), "reference_run_id": 0,
        "runs": runs, "observations": table("observations.tsv", &obs), "cells": table("cells.tsv", &cells)});
    std::fs::write(dir.join("matrix_manifest.json"), manifest.to_string()).unwrap();
}

/// Runs uno with logging switched off, so what is left on screen is what every user sees.
fn uno(dir: &Path, args: &[&str]) -> (Output, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_uno"))
        .current_dir(dir)
        .args(["--fasta", "proteins.fasta"])
        .args(args)
        .envs([
            ("RUST_LOG", "off"),
            ("UNO_RT_CACHE", "0"),
            ("UNO_IM_CACHE", "0"),
        ])
        .output()
        .unwrap();
    let shown = String::from_utf8_lossy(&out.stderr).into_owned();
    (out, shown)
}

fn matrix_search(dir: &Path, name: &str, extra: &[&str]) -> (Output, String) {
    let (proteins, abundance) = (format!("{name}.proteins.tsv"), format!("{name}.tsv"));
    let mut args = vec!["--matrix", "matrix.tsv", "--matrix-min-runs", "1"];
    args.extend(["--out-proteins", &proteins, "--out-abundance", &abundance]);
    args.extend(extra);
    uno(dir, &args)
}

fn method_used(path: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(path).unwrap();
    serde_json::from_str::<serde_json::Value>(&text).unwrap()["abundance_method_used"].clone()
}

/// Protein -> abundance in each run.
fn table(dir: &Path, name: &str) -> Vec<(String, Vec<f64>)> {
    let text = std::fs::read_to_string(dir.join(format!("{name}.tsv"))).unwrap();
    text.lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (
                f[0].into(),
                f[4..].iter().map(|v| v.parse().unwrap()).collect(),
            )
        })
        .collect()
}

#[test]
fn several_runs_use_ratio_unless_sum_is_asked_for() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    write_matrix(dir, LARGE, RUNS);
    for (name, extra, method) in [
        ("default", vec![], "ratio"),
        ("ratio", vec!["--abundance-method", "ratio"], "ratio"),
        ("sum", vec!["--abundance-method", "sum"], "sum"),
        ("reassign", vec!["--profile-reassign"], "ratio"),
    ] {
        let (out, shown) = matrix_search(dir, name, &extra);
        assert!(out.status.success(), "{name}: {shown}");
        assert_eq!(
            shown.matches("Protein abundance method: ").count(),
            1,
            "{shown}"
        );
        assert!(
            shown.contains(&format!("Protein abundance method: {method} ")),
            "{shown}"
        );
        assert!(!shown.contains("WARNING"), "{shown}");
        assert_eq!(
            method_used(&dir.join(format!("{name}.proteins.tsv.manifest.json"))),
            method
        );
    }
    let read = |n: &str| std::fs::read(dir.join(format!("{n}.tsv"))).unwrap();
    assert_eq!(read("default"), read("ratio"));
    assert_ne!(read("default"), read("sum"));
    // The unequal load of run 1 stays in sums and is gone from ratios, also after reassignment.
    let near = |a: f64, b: f64| (a / b - 1.0).abs() < 0.01;
    for (name, load) in [("sum", 2.0), ("default", 1.0), ("reassign", 1.0)] {
        let rows = table(dir, name);
        assert!(rows.len() >= 100, "{name}: only {} proteins", rows.len());
        for (protein, v) in rows {
            let change = if protein == "P000" { 4.0 } else { 1.0 };
            assert!(
                near(v[1] / v[0], load) && near(v[2] / v[0], change),
                "{name} {protein} {v:?}"
            );
        }
    }
}

#[test]
fn one_run_warns_and_sums_and_refuses_ratio() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    write_matrix(dir, LARGE, 1);
    let (out, shown) = matrix_search(dir, "default", &[]);
    assert!(out.status.success(), "{shown}");
    assert_eq!(shown.matches("WARNING").count(), 1, "{shown}");
    assert!(shown.contains("Protein abundance method: sum"), "{shown}");
    assert_eq!(
        method_used(&dir.join("default.proteins.tsv.manifest.json")),
        "sum"
    );

    let (out, shown) = matrix_search(dir, "sum", &["--abundance-method", "sum"]);
    assert!(
        out.status.success() && !shown.contains("WARNING"),
        "{shown}"
    );
    let read = |n: &str| std::fs::read(dir.join(format!("{n}.tsv"))).unwrap();
    assert_eq!(read("default"), read("sum"));
    assert!(table(dir, "sum").len() >= 100);

    let (out, shown) = matrix_search(dir, "ratio", &["--abundance-method", "ratio"]);
    assert!(!out.status.success());
    assert!(shown.contains("at least two"), "{shown}");
    assert!(!dir.join("ratio.proteins.tsv").exists() && !dir.join("ratio.tsv").exists());
}

#[test]
fn a_batch_warns_once_and_refuses_ratio() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    write_bundle(dir);
    let batch = |out, extra: &[&str]| {
        uno(
            dir,
            &[&["--matrix-long", ".", "--matrix-batch-out", out], extra].concat(),
        )
    };
    let (out, shown) = batch("default", &[]);
    assert!(out.status.success(), "{shown}");
    assert_eq!(shown.matches("WARNING").count(), 1, "{shown}");
    assert_eq!(
        shown.matches("Protein abundance method: sum").count(),
        1,
        "{shown}"
    );
    let text = std::fs::read_to_string(dir.join("default/batch_manifest.json")).unwrap();
    assert_eq!(text.matches("\"abundance_method_used\"").count(), RUNS);

    let (out, shown) = batch("sum", &["--abundance-method", "sum"]);
    assert!(
        out.status.success() && !shown.contains("WARNING"),
        "{shown}"
    );
    assert_eq!(
        shown.matches("Protein abundance method: sum").count(),
        1,
        "{shown}"
    );

    let (out, shown) = batch("ratio", &["--abundance-method", "ratio"]);
    assert!(
        !out.status.success() && shown.contains("at least two"),
        "{shown}"
    );
    assert!(!dir.join("ratio").exists());
}

#[test]
fn a_search_without_proteins_writes_an_empty_table_and_no_warning() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    write_matrix(dir, SMALL, RUNS);
    let (out, shown) = matrix_search(dir, "empty", &["--abundance-method", "ratio"]);
    assert!(
        out.status.success() && !shown.contains("WARNING"),
        "{shown}"
    );
    assert!(shown.contains("Protein abundance method: ratio"), "{shown}");
    assert!(table(dir, "empty").is_empty());
}

#[test]
fn a_single_run_writes_its_candidate_peptides() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mut t = String::from("massCalib\tmz\tcharge\trtApex\tintensityApex\n");
    // Peptides of the same composition share mass and time, so a key can hold several features.
    let mut features = std::collections::HashMap::<_, Vec<f64>>::new();
    for (i, (mass, rt, p)) in peptides(dir, LARGE).into_iter().enumerate() {
        let (mz, x) = (mass / 2.0 + PROTON, intensity(i, p, 0));
        writeln!(t, "{mass:.5}\t{mz:.6}\t2\t{rt:.4}\t{x}").unwrap();
        let key = (format!("{mass:.5}"), format!("{rt:.4}"));
        features.entry(key).or_default().push(x);
    }
    std::fs::write(dir.join("features.tsv"), t).unwrap();
    let base = ["--features", "features.tsv", "--out-proteins"];
    for args in [
        [&base[..], &["with.tsv", "--out-peptides", "peptides.tsv"]].concat(),
        [&base[..], &["without.tsv"]].concat(),
    ] {
        let (out, shown) = uno(dir, &args);
        assert!(out.status.success(), "{shown}");
    }
    let read = |n: &str| std::fs::read_to_string(dir.join(n)).unwrap();
    assert_eq!(read("with.tsv"), read("without.tsv"));

    let text = read("peptides.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next().unwrap(),
        "peptide\tdecoy\tproteins\tcharge\tmass\trt\tintensityApex"
    );
    let (mut seen, mut decoys) = (std::collections::HashSet::new(), 0);
    for line in lines {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f.len(), 7, "{line}");
        assert!(seen.insert((f[0], f[1])), "listed twice: {line}");
        decoys += usize::from(f[1] == "1");
        // Every row carries the charge, coordinates and intensity of one input feature.
        let shown: f64 = f[6].parse().unwrap();
        let known = &features[&(f[4].to_string(), f[5].to_string())];
        assert!(
            f[3] == "2" && known.iter().any(|x| (shown / x - 1.0).abs() < 1e-4),
            "{line}"
        );
    }
    let targets = seen.len() - decoys;
    assert!(targets > 1000 && decoys > 0, "{targets} and {decoys}");
}
