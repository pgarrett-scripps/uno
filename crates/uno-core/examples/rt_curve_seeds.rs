//! rt_curve_seeds ANCHORS CURVE SEED N REFERENCE LOW HIGH: today's first RT curve and the three bent variants on saved anchors, for N rt seeds.
//! Checks first that SEED gives the saved CURVE. LOW, HIGH: observed RT range of the run's features.
//! Columns: variant, rt seed, pairs kept, first and last fitted predicted RT, share of the anchors between them, distance to REFERENCE (median, 90%; min).
use rayon::prelude::*;
use uno_core::calibrate::{Bend, Calibration};

fn today(pairs: &[(f64, f64)], seed: u64) -> (Calibration, Vec<usize>) {
    let (mut cal, mut inl) = Calibration::fit_ransac_seeded(pairs, 2.5, 4000, seed);
    for thresh in [1.0, 0.5, 0.3] {
        let sub: Vec<(f64, f64)> = inl.iter().map(|&k| pairs[k]).collect();
        if sub.len() < 50 {
            break;
        }
        let (c, si) = Calibration::fit_ransac_seeded(&sub, thresh, 4000, seed);
        if si.len() < 50 {
            break;
        }
        inl = si.iter().map(|&j| inl[j]).collect();
        cal = c;
    }
    (cal, inl)
}

fn table(path: &str, skip: usize) -> Vec<(f64, f64)> {
    let text = std::fs::read_to_string(path).unwrap();
    let row = |l: &str| {
        let mut c = l.split('\t').map(|v| v.parse::<f64>());
        (c.next().unwrap().unwrap(), c.next().unwrap().unwrap())
    };
    text.lines().skip(skip).map(row).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let pairs = table(&a[1], 1);
    let (cal, _) = today(&pairs, a[3].parse().unwrap());
    let same = cal.knots().eq(table(&a[2], 0));
    assert!(same, "not the curve of the search");
    let reference = Calibration::from_knots(table(&a[5], 0));
    let range: (f64, f64) = (a[6].parse().unwrap(), a[7].parse().unwrap());
    let variants = [("today", None), ("all", Some(Bend::All)), ("last", Some(Bend::Last)), ("support", Some(Bend::Support))];
    for (name, how) in variants {
        let rows: Vec<String> = (0..a[4].parse::<u64>().unwrap())
            .into_par_iter()
            .map(|seed| {
                let (cal, inl) = match how {
                    None => today(&pairs, seed),
                    Some(h) => Calibration::fit_bent(&pairs, seed, range, h),
                };
                // the fitted part: knots of `Calibration::fit` on the kept pairs, without the added slopes
                let k: Vec<_> = Calibration::fit(&inl.iter().map(|&k| pairs[k]).collect::<Vec<_>>()).knots().collect();
                let (f, l) = (k[0].0, k[k.len() - 1].0);
                let c = pairs.iter().filter(|p| p.0 >= f && p.0 <= l).count();
                let mut d: Vec<f64> = pairs.iter().map(|p| (cal.apply(p.0) - reference.apply(p.0)).abs()).collect();
                d.sort_by(f64::total_cmp);
                format!("{name}\t{seed}\t{}\t{f}\t{l}\t{}\t{}\t{}", inl.len(), c as f64 / pairs.len() as f64, d[d.len() / 2], d[d.len() * 9 / 10])
            })
            .collect();
        println!("{}", rows.join("\n"));
    }
}
