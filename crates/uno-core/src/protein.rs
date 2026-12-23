//! Phase 6: protein-level aggregation + FDR.
//!
//! MS1 PSM-level scores are weak — random peptides matching in mass+RT are
//! hard to separate from real ones. But real peptides cluster into proteins
//! (several consistent peptides each), while random matches scatter as
//! singletons across random proteins. Aggregating to proteins and scoring each
//! by a binomial surprise (how unlikely its peptide count is by chance)
//! concentrates the signal. This is how DirectMS1/ms1searchpy reach depth.

use rustc_hash::{FxHashMap, FxHashSet};

#[derive(Debug, Clone, serde::Deserialize, serde::Serialize)]
#[serde(default)]
pub struct ProteinConfig {
    /// A peptide counts as "observed" if its winning feature match has
    /// |rt_diff| within this window (minutes). Applied equally to targets and
    /// decoys, so the decoy-estimated hit rate stays calibrated.
    pub rt_window: f64,
    /// Additional ion-mobility consistency window (1/K0). When the data has IM,
    /// an observed peptide must also have |im_diff| within this window. IM is
    /// orthogonal to RT, so this cuts random coincidences sharply — the main
    /// reason ion mobility boosts MS1 depth. Ignored on non-IM data.
    pub im_window: f64,
    /// Recalibrated-mass window in sigma units. An observed peptide must match
    /// within this many sigma of the per-run mass error. Tight mass is the
    /// dominant background suppressor (ms1searchpy's mass recalibration).
    pub mass_z_window: f64,
    /// Target protein FDR the threshold optimization maximizes proteins at.
    pub fdr: f64,
    /// Optimize the RT/mass thresholds to maximize proteins at `fdr` (ms1searchpy's
    /// `worker` grid scan). When true, rt_window/mass_z_window are upper bounds for
    /// the scan; when false they are used as fixed cutoffs.
    pub optimize_thresholds: bool,
    /// Minimum feature shape quality (n_isotopes) for a peptide to count as
    /// observed. Real peptides sit on well-formed features; random matches scatter
    /// onto junk features, so this gate drops the random-match background
    /// asymmetrically. The scan tries [0, this] — 0 disables it. Inert when the
    /// input has no shape descriptors (feat_quality == 0 everywhere).
    pub max_feature_isotopes_gate: f64,
    /// Rescore proteins with a cross-validated Fisher LDA over protein-level
    /// features (binomial score, log#peptides, coverage, RT/mass consistency,
    /// mean peptide discriminant). Deterministic (closed-form, 3-fold CV by
    /// accession hash) so it does not reintroduce ms1searchpy-style ML variance.
    pub ml_rescore: bool,
}

impl Default for ProteinConfig {
    fn default() -> Self {
        ProteinConfig {
            rt_window: 3.0,
            im_window: 0.03,
            mass_z_window: 3.0,
            fdr: 0.01,
            optimize_thresholds: true,
            max_feature_isotopes_gate: 0.0,
            ml_rescore: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ProteinId {
    pub accession: String,
    pub decoy: bool,
    pub observed_peptides: usize,
    pub theoretical_peptides: usize,
    pub coverage: f64,
    pub binomial_score: f64,
    /// Mean absolute difference (min) between observed and predicted RT over the
    /// protein's observed peptides. With the classifier's band ensemble, taken from the
    /// first band that reaches the reported peptide count.
    pub mean_rt_diff: f64,
    /// Mean |mass_z| and mean per-peptide discriminant score of seen peptides
    /// (features for the optional LDA rescorer).
    pub mean_mass_z: f64,
    pub mean_pep_score: f64,
    pub q_value: f64,
}

/// Lanczos approximation to ln Γ(x).
fn ln_gamma(x: f64) -> f64 {
    const G: [f64; 8] = [
        676.5203681218851,
        -1259.1392167224028,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507343278686905,
        -0.13857109526572012,
        9.984_369_578_019_572e-6,
        1.5056327351493116e-7,
    ];
    if x < 0.5 {
        std::f64::consts::PI / ((std::f64::consts::PI * x).sin() * ln_gamma(1.0 - x).exp())
    } else {
        let x = x - 1.0;
        let mut a = 0.999_999_999_999_809_9;
        let t = x + 7.5;
        for (i, &g) in G.iter().enumerate() {
            a += g / (x + (i as f64) + 1.0);
        }
        0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
    }
}

/// Continued fraction for the regularized incomplete beta (Numerical Recipes).
fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let tiny = 1e-30;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < tiny {
        d = tiny;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..200 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + aa / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + aa / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-12 {
            break;
        }
    }
    h
}

/// Regularized incomplete beta function I_x(a, b).
pub(crate) fn betai(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(a, b, x) / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x) / b
    }
}

/// Exact binomial upper tail P(X >= k) for X ~ Binomial(n, p), via the
/// regularized incomplete beta: P(X >= k) = I_p(k, n-k+1). This is ms1searchpy's
/// `binom.sf(k-1, n, p)`. The Poisson approximation it replaces is only valid for
/// small p; here p (the per-peptide random hit rate) is 5-20%, where Poisson is
/// ~1/(1-p) too wide and under-scores every protein.
pub(crate) fn binom_sf_ge_k(k: u32, n: u32, p: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if k as u64 > n as u64 {
        return 0.0;
    }
    betai(k as f64, (n - k + 1) as f64, p).clamp(1e-300, 1.0)
}

/// Faithful port of ms1searchpy's `worker`/`final_iteration` greedy protein
/// inference: FEATURE-level competition (each MS1 peak supports exactly one
/// protein) + a DYNAMICALLY re-estimated random-match probability `p`. `pep_feat`
/// maps each candidate peptide to the MS1 feature (peak id) backing its best match.
/// When a protein is accepted it claims those peaks; every other peptide sitting on
/// a claimed peak dies, which shrinks the decoy pool so `p` drops and the next real
/// protein scores higher — the feedback uno's peptide-level greedy can't produce.
pub(crate) fn score_proteins_feature_compete(
    observed: FxHashMap<(bool, &str), FxHashSet<usize>>,
    pep_feat: &FxHashMap<usize, Vec<usize>>,
    theoretical: &FxHashMap<(bool, &str), u32>,
    decoy_theo: u64,
    fdr: f64,
    abs_rt_diff: impl Fn(usize) -> f64,
) -> Vec<ProteinId> {
    let theo_of = |key: &(bool, &str)| theoretical.get(key).copied().unwrap_or(0) as usize;
    let mut prot_peps = observed;
    // feature (peak id) -> peptides that matched it (a peptide can sit on several
    // peaks: charge states / scans). A peptide dies only when ALL its peaks are
    // claimed (ms1searchpy's banned_dict), so it survives competition the way ms1's
    // multi-charge evidence does -- retaining ~7 peptides/protein where the old
    // single-best-PFM mapping kept ~5.
    let mut feat_peps: FxHashMap<usize, FxHashSet<usize>> = FxHashMap::default();
    let mut all_peps: FxHashSet<usize> = FxHashSet::default();
    for peps in prot_peps.values() {
        for &pi in peps {
            all_peps.insert(pi);
        }
    }
    // Remaining (unbanned) peak count per peptide; peptide is dead at 0.
    let mut rem_feat: FxHashMap<usize, usize> = FxHashMap::default();
    for &pi in &all_peps {
        if let Some(fs) = pep_feat.get(&pi) {
            for &f in fs {
                feat_peps.entry(f).or_default().insert(pi);
            }
            rem_feat.insert(pi, fs.len().max(1));
        }
    }
    let mut pep_prots: FxHashMap<usize, Vec<(bool, &str)>> = FxHashMap::default();
    for (&key, peps) in &prot_peps {
        for &pi in peps {
            pep_prots.entry(pi).or_default().push(key);
        }
    }
    let mut obs: FxHashMap<(bool, &str), usize> =
        prot_peps.iter().map(|(&k, v)| (k, v.len())).collect();
    let decoy_theo_f = decoy_theo.max(1) as f64;
    let mut decoy_obs_sum: f64 = obs
        .iter()
        .filter(|((d, _), _)| *d)
        .map(|(_, &c)| c as f64)
        .sum();

    // Per-theoretical-count (bucket) selection of the max-observed protein.
    //
    // `obs[k]` only ever DECREASES over the greedy (peptides get removed as their
    // peaks are claimed; the winner is zeroed). Exploit that monotonicity: keep,
    // per bucket `n`, a lazy max-heap of `(obs_snapshot, Reverse(key))`. The head
    // is the current best UNLESS its snapshot is stale (obs decremented since it
    // was pushed); on read we pop stale/zeroed heads, re-pushing decremented ones
    // at their current count, until the head's snapshot matches its live `obs`.
    // Because `obs` is non-increasing and every live key holds exactly one heap
    // entry with `snapshot >= live obs`, the first head with `snapshot == live`
    // is the exact `max_by_key(obs, Reverse(key))` the old full-bucket rescan
    // returned — byte-identical selection, but amortized O(log) per read instead
    // of O(bucket_size). (The old rescan cost O(iters * bucket_size) ~ billions of
    // scans; this bounds re-pushes by the total peptide-removal count.)
    type BucketHeap<'a> = std::collections::BinaryHeap<(usize, std::cmp::Reverse<(bool, &'a str)>)>;
    #[inline]
    fn peek_best<'a>(
        heap: &mut BucketHeap<'a>,
        obs: &FxHashMap<(bool, &'a str), usize>,
    ) -> Option<(usize, (bool, &'a str))> {
        while let Some(&(snap, std::cmp::Reverse(key))) = heap.peek() {
            let cur = obs.get(&key).copied().unwrap_or(0);
            if cur == 0 {
                heap.pop();
                continue;
            }
            if cur < snap {
                heap.pop();
                heap.push((cur, std::cmp::Reverse(key)));
                continue;
            }
            return Some((cur, key));
        }
        None
    }
    let mut heaps: FxHashMap<usize, BucketHeap> = FxHashMap::default();
    for (&k, &c) in &obs {
        let n = theo_of(&k);
        if n > 0 && c > 0 {
            heaps.entry(n).or_default().push((c, std::cmp::Reverse(k)));
        }
    }

    let mut proteins: Vec<ProteinId> = Vec::new();
    let (mut t, mut d) = (0usize, 0usize);
    let mut dead: FxHashSet<usize> = FxHashSet::default();
    let mut banned_feat: FxHashSet<usize> = FxHashSet::default();
    let mut empty_buckets: Vec<usize> = Vec::new();
    loop {
        let p = (decoy_obs_sum / decoy_theo_f).clamp(1e-9, 0.999);
        let mut best: Option<((bool, &str), f64, usize, usize)> = None;
        empty_buckets.clear();
        for (&n, heap) in heaps.iter_mut() {
            let (kobs, k) = match peek_best(heap, &obs) {
                Some(x) => x,
                None => {
                    empty_buckets.push(n);
                    continue;
                }
            };
            let s = -binom_sf_ge_k(kobs as u32, n as u32, p).log10();
            let better = match best {
                None => true,
                Some((bk, bs, _, _)) => s > bs || (s == bs && k < bk),
            };
            if better {
                best = Some((k, s, kobs, n));
            }
        }
        for n in empty_buckets.drain(..) {
            heaps.remove(&n);
        }
        let (key, score, kobs, n) = match best {
            Some(x) => x,
            None => break,
        };
        let (decoy, acc) = key;
        if decoy {
            d += 1;
        } else {
            t += 1;
        }
        let q = if t == 0 { 1.0 } else { d as f64 / t as f64 };
        let mut won_peps: Vec<usize> = prot_peps
            .get(&key)
            .map(|s| s.iter().copied().collect())
            .unwrap_or_default();
        // Sorted so that the mean below adds in the same order in every run.
        won_peps.sort_unstable();
        let rt_sum: f64 = won_peps.iter().map(|&pi| abs_rt_diff(pi)).sum();
        proteins.push(ProteinId {
            accession: acc.to_string(),
            decoy,
            observed_peptides: kobs,
            theoretical_peptides: n,
            coverage: if n > 0 { kobs as f64 / n as f64 } else { 0.0 },
            binomial_score: score,
            mean_rt_diff: rt_sum / won_peps.len().max(1) as f64,
            mean_mass_z: 0.0,
            mean_pep_score: 0.0,
            q_value: q,
        });
        if t > 20 && q > (fdr * 25.0).max(0.5) {
            break;
        }
        // The winner claims the peaks of all its peptides; every peptide on a
        // claimed peak dies (removed from every protein), shrinking the pool.
        // The winner claims every peak under its peptides. Banning a peak decrements
        // each peptide on it; a peptide dies only when its LAST peak is claimed.
        let mut to_kill: Vec<usize> = Vec::new();
        for pi in &won_peps {
            match pep_feat.get(pi) {
                Some(fs) if !fs.is_empty() => {
                    for &f in fs {
                        if banned_feat.insert(f) {
                            if let Some(ps) = feat_peps.get(&f) {
                                for &pj in ps {
                                    if let Some(r) = rem_feat.get_mut(&pj) {
                                        if *r > 0 {
                                            *r -= 1;
                                            if *r == 0 {
                                                to_kill.push(pj);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                _ => to_kill.push(*pi),
            }
        }
        // Removing peptides only DECREMENTS `obs`; the per-bucket lazy heaps pick up
        // the new counts on their next read (no eager bucket recompute needed).
        for pj in to_kill {
            if !dead.insert(pj) {
                continue;
            }
            if let Some(keys) = pep_prots.get(&pj) {
                for k2 in keys.clone() {
                    if let Some(s) = prot_peps.get_mut(&k2) {
                        if s.remove(&pj) {
                            if let Some(c) = obs.get_mut(&k2) {
                                *c -= 1;
                            }
                            if k2.0 {
                                decoy_obs_sum -= 1.0;
                            }
                        }
                    }
                }
            }
        }
        // Winner can never be picked again (its peaks are all consumed).
        obs.insert(key, 0);
        if let Some(s) = prot_peps.get_mut(&key) {
            s.clear();
        }
    }
    proteins.sort_by(|a, b| {
        b.binomial_score
            .partial_cmp(&a.binomial_score)
            .unwrap()
            .then_with(|| a.accession.cmp(&b.accession))
            .then(a.decoy.cmp(&b.decoy))
    });
    // ms1searchpy's protein FDR (final_iteration:401-413): (1) target/decoy PAIR
    // competition -- for each accession keep only the better-scoring of X / DECOY_X;
    // (2) FDR with the conservative +1 decoy correction: q = (decoys+1)/targets
    // (pyteomics aux.filter correction=1). My first cut used a bare decoys/targets
    // with no pair deletion, which ran ~1.5x optimistic.
    let score_by: FxHashMap<(bool, String), f64> = proteins
        .iter()
        .map(|p| ((p.decoy, p.accession.clone()), p.binomial_score))
        .collect();
    proteins.retain(|p| match score_by.get(&(!p.decoy, p.accession.clone())) {
        Some(&cs) => p.binomial_score > cs || (p.binomial_score == cs && !p.decoy),
        None => true,
    });
    // Target/decoy ratio after pair competition, with ms1searchpy's conservative +1
    // decoy correction (pyteomics correction=1). Dropping it raised the reported count
    // slightly but did not improve entrapment depth.
    let (mut t, mut d) = (0usize, 0usize);
    for p in proteins.iter_mut() {
        if p.decoy {
            d += 1;
        } else {
            t += 1;
        }
        p.q_value = if t == 0 {
            1.0
        } else {
            (d as f64 + 1.0) / t as f64
        };
    }
    let mut run = f64::INFINITY;
    for i in (0..proteins.len()).rev() {
        run = run.min(proteins[i].q_value);
        proteins[i].q_value = run.min(1.0);
    }
    proteins
}

#[cfg(test)]
mod joint_alternative_tests {
    use super::*;
    #[test]
    fn alternative_peak_preserves_one_peptide_after_primary_peak_is_claimed() {
        let observed: FxHashMap<(bool, &str), FxHashSet<usize>> = [
            ((false, "A"), [0, 1, 2].into_iter().collect()),
            ((false, "B"), [3, 4].into_iter().collect()),
            ((true, "D"), [5, 6].into_iter().collect()),
        ]
        .into_iter()
        .collect();
        let theo = [((false, "A"), 10), ((false, "B"), 20), ((true, "D"), 1000)]
            .into_iter()
            .collect();
        let mut peaks: FxHashMap<usize, Vec<usize>> = [
            (0, vec![0]),
            (1, vec![1]),
            (2, vec![2]),
            (3, vec![0]),
            (4, vec![4]),
            (5, vec![5]),
            (6, vec![6]),
        ]
        .into_iter()
        .collect();
        let single =
            score_proteins_feature_compete(observed.clone(), &peaks, &theo, 1000, 0.01, |_| 0.0);
        peaks.insert(3, vec![0, 7, 8]);
        let multiple =
            score_proteins_feature_compete(observed, &peaks, &theo, 1000, 0.01, |pi| pi as f64);
        assert_eq!(single[0].accession, "A");
        assert_eq!(multiple[0].accession, "A");
        assert_eq!(
            single
                .iter()
                .find(|p| p.accession == "B")
                .unwrap()
                .observed_peptides,
            1
        );
        // Mean over the peptides a protein still owns: A has 0, 1 and 2.
        assert_eq!(multiple[0].mean_rt_diff, 1.0);
        assert_eq!(single[0].mean_rt_diff, 0.0);
        // Two alternate peaks preserve ONE peptide, not two extra observations.
        assert_eq!(
            multiple
                .iter()
                .find(|p| p.accession == "B")
                .unwrap()
                .observed_peptides,
            2
        );
    }
}
