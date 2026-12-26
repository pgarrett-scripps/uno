//! ransac_seeds ANCHORS CURVE SEED N REFERENCE: the first RT calibration of `MassAnchor::calibrate_rt` on saved anchors, for N rt seeds.
//! Checks first that SEED gives the saved CURVE. Branch exp/seed-collapse only.
//! Columns: variant, seed, anchors kept, first and last predicted and observed RT of the curve, share of the anchors covered,
//! distance to the REFERENCE curve over the anchors (median and 90%, min).
use rayon::prelude::*;
use uno_core::calibrate::Calibration;

fn first_curve(pairs: &[(f64, f64)], seed: u64, narrow: &[f64]) -> (Calibration, usize) {
    let (mut cal, mut inl) = Calibration::fit_ransac_seeded(pairs, 2.5, 4000, seed);
    for &thresh in narrow {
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
    (cal, inl.len())
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&a[1]).unwrap();
    let pairs: Vec<(f64, f64)> = text
        .lines()
        .skip(1)
        .map(|l| {
            let mut c = l.split('\t').map(|v| v.parse::<f64>());
            (c.next().unwrap().unwrap(), c.next().unwrap().unwrap())
        })
        .collect();
    let (cal, _) = first_curve(&pairs, a[3].parse().unwrap(), &[1.0, 0.5, 0.3]);
    assert_eq!(uno_core::diag::curve(&cal), std::fs::read_to_string(&a[2]).unwrap(), "not the curve of the search");
    let knots = std::fs::read_to_string(&a[5]).unwrap();
    let reference = Calibration::from_knots(
        knots
            .lines()
            .map(|l| l.split_once('\t').map(|(x, y)| (x.parse().unwrap(), y.parse().unwrap())).unwrap())
            .collect(),
    );
    for (name, narrow) in [("uno", &[1.0, 0.5, 0.3][..]), ("wide", &[][..])] {
        let rows: Vec<String> = (0..a[4].parse::<u64>().unwrap())
            .into_par_iter()
            .map(|seed| {
                let (cal, n) = first_curve(&pairs, seed, narrow);
                let k: Vec<_> = cal.knots().collect();
                let (f, l) = (k[0], k[k.len() - 1]);
                let c = pairs.iter().filter(|p| p.0 >= f.0 && p.0 <= l.0).count();
                let mut d: Vec<f64> = pairs.iter().map(|p| (cal.apply(p.0) - reference.apply(p.0)).abs()).collect();
                d.sort_by(f64::total_cmp);
                let (m, h) = (d[d.len() / 2], d[d.len() * 9 / 10]);
                format!("{name}\t{seed}\t{n}\t{}\t{}\t{}\t{}\t{}\t{m}\t{h}", f.0, l.0, f.1, l.1, c as f64 / pairs.len() as f64)
            })
            .collect();
        println!("{}", rows.join("\n"));
    }
}
