//! Ratio-based protein abundance, the default of `--out-abundance`.
//!
//! A sum follows its most intense peptide, so one feature with a wrong identity can move
//! a whole protein group. Here each pair of runs is compared through the median log ratio
//! of the peptides both runs share (as MaxLFQ does), the run levels are the least-squares
//! solution of those ratios, and runs are aligned on the most common level across groups,
//! which a changing minority of proteins does not shift.

use nalgebra::{DMatrix, DVector};

/// Median, averaging the two middle values. Reorders `v`; `None` if empty.
fn median(v: &mut [f64]) -> Option<f64> {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    match n {
        0 => None,
        _ if n % 2 == 1 => Some(v[n / 2]),
        _ => Some((v[n / 2 - 1] + v[n / 2]) / 2.0),
    }
}

/// Half-sample mode: keep the narrowest half of the sorted values until three remain.
fn half_sample_mode(mut v: Vec<f64>) -> Option<f64> {
    v.sort_by(f64::total_cmp);
    let mut x = &v[..];
    while x.len() > 3 {
        let half = x.len().div_ceil(2);
        let width = |s: usize| x[s + half - 1] - x[s];
        let start = (0..=x.len() - half).min_by(|&a, &b| width(a).total_cmp(&width(b)))?;
        x = &x[start..start + half];
    }
    (!x.is_empty()).then(|| x.iter().sum::<f64>() / x.len() as f64)
}

/// Relative log2 level of each run for one group, mean zero over the runs that have one.
///
/// Two runs are compared if they share at least two of the group's features, or one in a
/// group with a single feature. Runs that no chain of comparisons links to the largest
/// linked set have no level: their level relative to it is unknown.
fn run_levels(rows: &[&[f64]], n_runs: usize) -> Vec<Option<f64>> {
    let logs: Vec<Vec<f64>> = rows
        .iter()
        .map(|r| {
            (0..n_runs)
                .map(|i| r.get(i).copied().unwrap_or(0.0))
                .map(|v| if v > 0.0 { v.log2() } else { f64::NAN })
                .collect()
        })
        .collect();
    let needed = rows.len().min(2);
    let mut ratio = vec![vec![None; n_runs]; n_runs];
    for i in 0..n_runs {
        for j in 0..i {
            let mut d: Vec<f64> = logs
                .iter()
                .map(|l| l[i] - l[j])
                .filter(|d| d.is_finite())
                .collect();
            if d.len() >= needed {
                let m = median(&mut d);
                ratio[i][j] = m;
                ratio[j][i] = m.map(|m| -m);
            }
        }
    }
    // Largest linked set of runs; the first one found wins a tie.
    let mut seen = vec![false; n_runs];
    let mut linked: Vec<usize> = Vec::new();
    for start in 0..n_runs {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut set = vec![start];
        let mut next = 0;
        while next < set.len() {
            let i = set[next];
            next += 1;
            for j in 0..n_runs {
                if ratio[i][j].is_some() && !seen[j] {
                    seen[j] = true;
                    set.push(j);
                }
            }
        }
        if set.len() > linked.len() {
            linked = set;
        }
    }
    let mut out = vec![None; n_runs];
    if linked.len() < 2 {
        return out;
    }
    linked.sort_unstable();
    // Normal equations of the pairwise ratios. Adding 1/n everywhere fixes the mean at zero.
    let n = linked.len();
    let mut a = DMatrix::from_element(n, n, 1.0 / n as f64);
    let mut b = DVector::zeros(n);
    for (p, &i) in linked.iter().enumerate() {
        for (q, &j) in linked.iter().enumerate() {
            if let Some(r) = ratio[i][j] {
                a[(p, p)] += 1.0;
                a[(p, q)] -= 1.0;
                b[p] += r;
            }
        }
    }
    if let Some(c) = a.cholesky() {
        for (level, &i) in c.solve(&b).iter().zip(&linked) {
            out[i] = Some(*level);
        }
    }
    out
}

/// Abundance of each group in each run. `groups` holds each group's features as per-run
/// intensities. Returns the abundances and the log2 offset removed from each run, or
/// `None` if no group can compare two runs, as with a single run.
///
/// A group keeps its total summed intensity over the runs that get a value. A run without
/// a value, because it shares too few features with the others, is 0, uno's missing value.
#[allow(clippy::type_complexity)]
pub fn ratio_abundance(groups: &[Vec<&[f64]>], n_runs: usize) -> Option<(Vec<Vec<f64>>, Vec<f64>)> {
    use rayon::prelude::*;
    let levels: Vec<Vec<Option<f64>>> = groups.par_iter().map(|g| run_levels(g, n_runs)).collect();
    if levels.iter().flatten().all(Option::is_none) {
        return None;
    }
    let mut offsets: Vec<f64> = (0..n_runs)
        .map(|r| half_sample_mode(levels.iter().filter_map(|l| l[r]).collect()).unwrap_or(0.0))
        .collect();
    let mean = offsets.iter().sum::<f64>() / n_runs.max(1) as f64;
    offsets.iter_mut().for_each(|o| *o -= mean);
    let values = groups
        .iter()
        .zip(&levels)
        .map(|(rows, level)| {
            let linear: Vec<f64> = level
                .iter()
                .zip(&offsets)
                .map(|(l, o)| l.map_or(0.0, |l| (l - o).exp2()))
                .collect();
            let total: f64 = (0..n_runs)
                .filter(|&r| level[r].is_some())
                .map(|r| {
                    rows.iter()
                        .map(|f| f.get(r).copied().unwrap_or(0.0))
                        .sum::<f64>()
                })
                .sum();
            let sum: f64 = linear.iter().sum();
            let scale = if sum > 0.0 { total / sum } else { 0.0 };
            linear.iter().map(|v| v * scale).collect()
        })
        .collect();
    Some((values, offsets))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: &[Option<f64>], b: &[f64]) {
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b) {
            assert!((x.unwrap() - y).abs() < 1e-9, "{a:?} vs {b:?}");
        }
    }

    #[test]
    fn mode_is_the_densest_half_not_the_middle() {
        // Halves: [0, 0.1, 0.15, 0.17], then [0.15, 0.17].
        let v = vec![5.0, 0.0, 0.1, 0.17, 0.15, 9.0, 7.0];
        assert!((half_sample_mode(v).unwrap() - 0.16).abs() < 1e-9);
        assert_eq!(half_sample_mode(vec![]), None);
    }

    #[test]
    fn one_foreign_feature_does_not_move_a_constant_group() {
        // The intense last feature rises threefold; the sum follows it, the ratios do not.
        let flat = [[1.0, 1.0, 1.0, 1.0], [2.0, 2.0, 2.0, 2.0], [3.0; 4]];
        let foreign = [30.0, 30.0, 90.0, 90.0];
        let mut rows: Vec<&[f64]> = flat.iter().map(|r| &r[..]).collect();
        rows.push(&foreign);
        close(&run_levels(&rows, 4), &[0.0; 4]);
    }

    #[test]
    fn levels_follow_shared_features_through_missing_cells() {
        // True run levels 0, 1, 2 (log2); no feature is seen in all three runs.
        let rows: [&[f64]; 4] = [
            &[1.0, 2.0, 0.0],
            &[5.0, 10.0, 0.0],
            &[0.0, 6.0, 12.0],
            &[0.0, 14.0, 28.0],
        ];
        close(&run_levels(&rows, 3), &[-1.0, 0.0, 1.0]);
    }

    #[test]
    fn unlinked_runs_get_no_value() {
        let rows: [&[f64]; 4] = [
            &[1.0, 1.0, 1.0, 0.0, 0.0],
            &[2.0, 2.0, 2.0, 0.0, 0.0],
            &[0.0, 0.0, 0.0, 3.0, 3.0],
            &[0.0, 0.0, 0.0, 4.0, 4.0],
        ];
        let l = run_levels(&rows, 5);
        assert!(l[..3].iter().all(Option::is_some) && l[3..].iter().all(Option::is_none));
        let (v, _) = ratio_abundance(&[rows.to_vec()], 5).unwrap();
        assert_eq!(v[0][3..], [0.0, 0.0]);
    }

    #[test]
    fn without_two_comparable_runs_there_is_no_ratio() {
        let one: [&[f64]; 2] = [&[1.0], &[2.0]];
        assert!(ratio_abundance(&[one.to_vec()], 1).is_none());
        // Two runs, but the second one is empty, or shares no feature with the first.
        let empty: [&[f64]; 2] = [&[1.0, 0.0], &[2.0, 0.0]];
        assert!(ratio_abundance(&[empty.to_vec()], 2).is_none());
        let disjoint: [&[f64]; 2] = [&[1.0, 0.0], &[0.0, 2.0]];
        assert!(ratio_abundance(&[disjoint.to_vec()], 2).is_none());
        assert!(ratio_abundance(&[], 4).is_none());
    }

    #[test]
    fn an_empty_run_is_missing_and_does_not_move_the_others() {
        let full: [&[f64]; 2] = [&[4.0, 8.0], &[1.0, 2.0]];
        let with_empty: [&[f64]; 2] = [&[4.0, 0.0, 8.0], &[1.0, 0.0, 2.0]];
        let (a, _) = ratio_abundance(&[full.to_vec()], 2).unwrap();
        let (b, _) = ratio_abundance(&[with_empty.to_vec()], 3).unwrap();
        assert_eq!(b[0][1], 0.0);
        assert!((a[0][0] - b[0][0]).abs() < 1e-9 && (a[0][1] - b[0][2]).abs() < 1e-9);
    }

    #[test]
    fn offsets_ignore_a_changing_minority_and_totals_are_kept() {
        // Run 1 was loaded at twice run 0. Seven groups are constant, three rise fourfold.
        let rows: Vec<[f64; 2]> = (0..10)
            .map(|g| [100.0, if g < 7 { 200.0 } else { 800.0 }])
            .collect();
        let groups: Vec<Vec<&[f64]>> = rows.iter().map(|r| vec![&r[..]]).collect();
        let (v, off) = ratio_abundance(&groups, 2).unwrap();
        assert!((off[1] - off[0] - 1.0).abs() < 1e-9);
        assert!((v[0][1] / v[0][0] - 1.0).abs() < 1e-9);
        assert!((v[9][1] / v[9][0] - 4.0).abs() < 1e-9);
        assert!((v[9][0] + v[9][1] - 900.0).abs() < 1e-6);
    }
}
