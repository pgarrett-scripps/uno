//! Counts, in the peptide database uno itself builds, the peptides shared between the
//! entrapment species and the others: digest_check DB.fasta CONFIG.toml TAG
use std::collections::HashMap;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let config: toml::Table = std::fs::read_to_string(&a[2]).unwrap().parse().unwrap();
    let digest: uno_core::DigestConfig = config["digest"].clone().try_into().unwrap();
    println!("{digest:?}");
    let db = uno_core::PeptideDb::build(&a[1], &digest).unwrap();
    // I/L-folded sequence -> (in the entrapment species, in the others)
    let mut seen: HashMap<String, (bool, bool)> = HashMap::new();
    let mut mixed = 0;
    for p in db.peptides.iter().filter(|p| !p.decoy) {
        let trap = p.proteins.iter().filter(|x| x.contains(&a[3])).count();
        mixed += usize::from(trap > 0 && trap < p.proteins.len());
        let s = seen.entry(p.sequence.replace('I', "L")).or_default();
        s.0 |= trap > 0;
        s.1 |= trap < p.proteins.len();
    }
    let n = |f: fn(&(bool, bool)) -> bool| seen.values().filter(|v| f(v)).count();
    let (trap, other) = (n(|v| v.0), n(|v| v.1));
    println!("target peptides (I = L): {trap} entrapment, {other} others, {} in both; {mixed} peptides with proteins of both", n(|v| v.0 && v.1));
    println!("r = {:.4}", trap as f64 / other as f64);
}
