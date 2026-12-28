//! Phase 5: discriminant scoring, bootstrap RT calibration, and target-decoy FDR.
//!
//! Pipeline:
//!   1. Reduce the (huge) PFM set to the top-K best-mass-error target and decoy
//!      matches per feature. MS1 mass-matching yields ~hundreds of candidates
//!      per feature; all but a few are hopeless, and keeping every one makes the
//!      discriminant intractable. Top-K preserves the RT-correct peptide while
//!      cutting the set ~100x.
//!   2. Bootstrap RT calibration: score once without RT, accept a provisional
//!      target set at low FDR, fit abstract->observed RT calibration on it.
//!   3. Re-score with the `rt_diff` feature active, recalibrating each round.
//!   4. A 3-fold CV gbdt discriminant (split BY FEATURE so a feature's PFMs are
//!      never used to train the model that scores them) avoids overfitting to
//!      decoys. Target-decoy competition per feature -> q-values.

mod mass_anchor;

use crate::calibrate::Calibration;
use crate::database::PeptideDb;
use crate::input::{Feature, FeatureMatrix};
use crate::matching::Pfm;
use crate::protein::ProteinId;
use crate::rt::RtModel;
use mass_anchor::MassAnchor;
use rayon::prelude::*;
use std::cmp::Ordering;

/// Order-invariant "which feature best represents a peptide" comparator, BEST
/// first. When one peptide matches several features (or koth's exhaustive mode
/// emits near-duplicates that tie on mass error / deviation), the representative
/// must be chosen by feature *quality*, not by whichever row happened to be seen
/// first — otherwise the result depends on the input's feature row order. Higher
/// `combined_score`, then higher apex intensity, then more isotopes; ties broken
/// by ascending mass/rt/mz so the order is total and reproducible.
fn feature_cmp(a: &Feature, b: &Feature) -> Ordering {
    // Total intensity (sum over runs); for single-run input this is just the one
    // value, for an aligned matrix it's the cross-run total — a stable summary in
    // both cases (unlike `.first()`, which is run 0 and may be an empty cell).
    let ai: f64 = a.intensities.iter().sum();
    let bi: f64 = b.intensities.iter().sum();
    b.combined_score
        .partial_cmp(&a.combined_score)
        .unwrap()
        .then(bi.partial_cmp(&ai).unwrap())
        .then(
            b.n_isotopes
                .unwrap_or(0.0)
                .partial_cmp(&a.n_isotopes.unwrap_or(0.0))
                .unwrap(),
        )
        .then(a.mass.partial_cmp(&b.mass).unwrap())
        .then(a.rt.partial_cmp(&b.rt).unwrap())
        .then(a.mz.partial_cmp(&b.mz).unwrap())
}

#[derive(Debug, Clone, serde::Deserialize, serde::Serialize)]
#[serde(default)]
pub struct ScoreConfig {
    /// Joint-input ablation: use candidate-specific observations but disable
    /// cross-run agreement descriptors in the discriminant.
    pub matrix_joint_agreement: bool,
    /// Experimental row-level MBR/extraction-q descriptors in joint searches.
    pub matrix_joint_cell_quality: bool,
    /// Keep fill-count descriptors when cell-quality scoring is enabled.
    pub matrix_joint_cell_counts: bool,
    /// Keep q-derived descriptors when cell-quality scoring is enabled.
    pub matrix_joint_cell_q: bool,
    /// Let coherent alternate matrix rows preserve a peptide during competition.
    pub matrix_joint_alternative_groups: bool,
    /// Optional diagnostic export from the selected calibration only.
    pub diagnostic_peptides_path: Option<String>,
    /// Ablate only run-recurrence classifier columns; preserve quantities and rows.
    pub matrix_recurrence: bool,
    /// Keep this many best-mass-error targets and decoys per feature. This caps
    /// the candidate set the discriminant sees, so setting it too low silently
    /// drops real peptides before RT can rescue them. Entrapment (human+yeast on
    /// single-run HeLa) showed 25 identified only ~half of what the search
    /// honestly supports: 25→105 IDs, 50→208, 100→275, all at ~1% entrapment
    /// FDP. 50 is the default (≈2× IDs over 25 at negligible cost); raise toward
    /// 100 for maximum depth at a runtime cost.
    pub top_k: usize,
    pub n_folds: usize,
    /// FDR used to select the provisional set for RT calibration.
    pub calibration_fdr: f64,
    /// Number of re-score rounds after the first calibration.
    pub bootstrap_rounds: usize,
    pub iterations: usize,
    pub max_depth: u32,
    pub shrinkage: f32,
    /// Cap on training rows per fold-model (0 = no cap). Bounds training time.
    pub max_train_rows: usize,
    /// Seed features must appear in at least this fraction of samples. Lower for
    /// many-sample designs (e.g. dose-response) where a peptide need not be in
    /// every run; the RANSAC seed tolerates the extra contamination.
    pub seed_min_runs_frac: f64,
    /// Fallback seed for scoring's random components. 0 = the shipped default
    /// streams (see [`crate::seed_mix`]). `uno --seed` sets this value; explicit
    /// `rt_seed`, `cv_seed`, or `classifier_seed` values take precedence.
    pub seed: u64,
    /// Override only RANSAC RT-calibration pair sampling. None uses `seed`.
    pub rt_seed: Option<u64>,
    /// Override only cross-validation fold assignment. None uses `seed`.
    pub cv_seed: Option<u64>,
    /// Override classifier row/column sampling. Applies to both Sequoia and LightGBM. None uses `seed`.
    pub classifier_seed: Option<u64>,
    /// Number of scoring passes combined into the reported protein list. Passes share
    /// features, decoys, matches and RT predictions and differ in the RT-fit, CV and
    /// classifier seeds; see `consensus`. 1 (the default) is the plain search.
    pub consensus_passes: usize,
    /// Experimental, off by default: narrow the first RT curve around its own bent shape
    /// instead of around straight lines, and continue its ends with a slope; see
    /// [`crate::calibrate::Calibration::fit_bent`]. Written to the run manifest only when on.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub rt_curve_bend: bool,
    /// Mass tolerance (ppm) the mass-anchor bootstrap starts at, and the ceiling it
    /// tightens toward as it recalibrates the per-run mass shift + sigma. Default 10
    /// (Orbitrap). For lower-accuracy instruments (e.g. timsTOF) set this wider —
    /// e.g. 20 — plus `[matching] ppm_tolerance = 20`; the anchor then seeds wide and
    /// tightens to single-digit ppm once the mass error is recalibrated on-data.
    pub mass_anchor_ppm: f64,
    /// Discriminant: "deviation" (robust orthogonal RT+IM consistency, ms1searchpy
    /// style — default) or "gbdt" (semi-supervised boosted trees). On the
    /// MS1-only/saturated-mass regime the gbdt washes out the weak RT+IM signal,
    /// so the deviation score is the default.
    pub discriminant: String,
    /// Refit the RT predictor on *this run's* observed RTs (ridge on composition
    /// features) using the confident set, each iteration. The DirectMS1 trick:
    /// the frozen DeepLC model only rank-correlates ~0.3 on an unseen gradient,
    /// but a model fit to the data makes RT a strong discriminator. Default on.
    pub ondata_rt: bool,
    /// Ridge penalty for the on-data RT fit.
    pub ondata_rt_lambda: f64,
    /// Fine-tune mode for the on-data RT fit (requires `ondata_rt` and an MLP RT
    /// model). Instead of fitting a fresh ridge on raw composition features (a
    /// weak linear model that discards the pretrained representation), refit the
    /// readout over the MLP's frozen penultimate embedding — keeping its learned
    /// nonlinear RT structure while adapting offset/scale/shape to this run.
    pub ondata_rt_finetune: bool,
    /// Bootstrap the RT calibration from MASS-ONLY protein identifications
    /// (ms1searchpy stage-1) instead of the per-peptide RANSAC seed. On dense
    /// single-run data the per-peptide seed is ~99% contaminated; confident
    /// proteins (mass multiplicity) give far cleaner RT anchors.
    pub mass_anchor: bool,
    /// The RT library is already calibrated to this run's RT (e.g. DeepLC
    /// `calibrate_preds`). uno then uses rt_diff = obs - pred directly and does
    /// NOT apply its own calibration on top (which would double-calibrate and
    /// distort the predictions).
    pub rt_calibrated: bool,
    /// CV-gbdt PFM peptide-quality ranking, fed through a 10-step cumulative
    /// qpred-bin ensemble protein score (ms1searchpy `-ml 1` + `final_iteration`).
    /// VALIDATED (2026-07-07, PXD015669 human+yeast entrapment, native biosaur2
    /// features with isoerror/isoerror2/rt_width): 223 real/4 yeast (deviation
    /// alone) -> 251 real/1 yeast with this on — deeper AND more honest. The
    /// per-PFM classifier itself still barely separates decoys from dim-real
    /// peptides on uno's pure-Rust gbdt (dim_mean ~= DECOY_mean); the gain comes
    /// from the ENSEMBLE STRUCTURE (10 cumulative thresholds, averaged, like
    /// ms1searchpy's `final_iteration`), not classifier quality. When a feature
    /// file lacks the quality columns it correctly no-ops (guarded by a strict
    /// better-than-baseline check).
    ///
    /// ON by default (see `ScoreConfig::default`), and active in every benchmark
    /// reported in the manuscript. It costs a re-run of the protein engine per
    /// inclusion band, so it trades latency for depth. Set false for the plain
    /// deviation path.
    pub ml_rescore: bool,
    /// Cumulative inclusion bands the ML-ranked peptides are cut into, and how many of
    /// them, tightest first, the protein score is averaged over. Tuned on development
    /// entrapment depth (run10, deephela).
    pub ensemble_bands: usize,
    pub ensemble_bands_used: usize,
    /// Minimum child weight of the sequoia-boost classifier. Tuned on the same data.
    pub min_child_weight: f64,
}

/// `[scoring]` keys that no longer do anything. They still parse, with a warning, so
/// that existing config files keep working for one release.
pub const UNUSED_SCORING_KEYS: [&str; 11] = [
    "calibration_fdr",
    "bootstrap_rounds",
    "iterations",
    "max_train_rows",
    "seed_min_runs_frac",
    "discriminant",
    "ondata_rt",
    "ondata_rt_lambda",
    "ondata_rt_finetune",
    "mass_anchor",
    "rt_calibrated",
];

impl ScoreConfig {
    /// Reject settings the protein ensemble or classifier cannot run with.
    pub fn validate(&self) -> Result<(), String> {
        if self.ensemble_bands_used == 0 || self.ensemble_bands_used > self.ensemble_bands {
            return Err(format!(
                "scoring.ensemble_bands_used must be between 1 and ensemble_bands ({}), got {}",
                self.ensemble_bands, self.ensemble_bands_used
            ));
        }
        if !self.min_child_weight.is_finite() || self.min_child_weight < 0.0 {
            return Err(format!(
                "scoring.min_child_weight must be a number of at least 0, got {}",
                self.min_child_weight
            ));
        }
        Ok(())
    }
}

impl Default for ScoreConfig {
    fn default() -> Self {
        ScoreConfig {
            matrix_joint_agreement: true,
            matrix_joint_cell_quality: false,
            matrix_joint_cell_counts: true,
            matrix_joint_cell_q: true,
            matrix_joint_alternative_groups: false,
            diagnostic_peptides_path: None,
            matrix_recurrence: true,
            top_k: 50,
            n_folds: 3,
            calibration_fdr: 0.01,
            bootstrap_rounds: 2,
            iterations: 100,
            max_depth: 6,
            shrinkage: 0.1,
            max_train_rows: 200_000,
            seed_min_runs_frac: 0.5,
            seed: 0,
            rt_seed: None,
            cv_seed: None,
            classifier_seed: None,
            consensus_passes: 1,
            rt_curve_bend: false,
            mass_anchor_ppm: 10.0,
            discriminant: "deviation".to_string(),
            // On by default IN FINE-TUNE MODE: refit only the MLP readout over its
            // frozen embedding on this run's confident hits. This keeps the
            // pretrained representation (unlike the from-scratch composition ridge,
            // which degrades depth) and is FDR-honest under two-proteome entrapment
            // (0 entrapment false positives, same as the frozen path). Falls back
            // to frozen RT automatically when the model has no embedding (gbdt).
            ondata_rt: true,
            ondata_rt_lambda: 1.0,
            ondata_rt_finetune: true,
            mass_anchor: true,
            rt_calibrated: false,
            // ms1searchpy's `-ml 1` CV-boosted PFM rescorer + 10-step protein
            // ensemble. ON by default: run10 honest yeast-entrapment 412->610 @1%
            // (deterministic; +90% to 781 once the koth cosine_score/isotope_score
            // reach the ML — see run10 notes). Auto-no-regression guarded
            // (`ml_n > best_n` before it swaps in), so it can only deepen the
            // deviation result. Reproducible only with the LightGBM seed pinning +
            // `items` sort below.
            ml_rescore: true,
            ensemble_bands: 40,
            ensemble_bands_used: 14,
            min_child_weight: 80.0,
        }
    }
}

impl ScoreConfig {
    pub fn effective_rt_seed(&self) -> u64 {
        self.rt_seed.unwrap_or(self.seed)
    }

    pub fn effective_cv_seed(&self) -> u64 {
        self.cv_seed.unwrap_or(self.seed)
    }

    pub fn effective_classifier_seed(&self) -> u64 {
        self.classifier_seed.unwrap_or(self.seed)
    }
}

/// Result of scoring: the confident protein set from the mass-anchor mass+RT
/// binomial identifier (ms1searchpy-style). This IS uno's deliverable.
#[derive(Debug, Clone)]
pub struct ScoreResult {
    pub proteins: Vec<crate::protein::ProteinId>,
    /// RT+mass-gated best feature per peptide (target and decoy), for the
    /// multi-sample quant rollup. Empty when the ML rescore stage did not run.
    pub peptides: Vec<PeptideHit>,
    /// One entry per scoring pass when `consensus_passes` > 1, otherwise empty.
    pub passes: Vec<crate::consensus::PassSummary>,
}

/// Per-PFM feature vector for the discriminant. `rt_diff`/`im_diff` are `None`
/// before their calibration is available, in which case those columns carry no
/// signal (ion mobility is absent entirely on non-IM data).
fn featurize(
    pfm: &Pfm,
    matrix: &FeatureMatrix,
    db: &PeptideDb,
    rt_diff: Option<f64>,
    im_diff: Option<f64>,
) -> Vec<f32> {
    let f = &matrix.features[pfm.feature_idx as usize];
    let p = &db.peptides[pfm.peptide_idx as usize];
    let n_detected = f.intensities.iter().filter(|&&x| x > 0.0).count();
    let sum_int: f64 = f.intensities.iter().sum();
    let mut values = vec![
        pfm.mass_error_ppm.abs() as f32,
        pfm.mass_error_ppm as f32,
        pfm.isotope_offset.unsigned_abs() as f32,
        rt_diff.unwrap_or(0.0).abs() as f32,
        f.combined_score as f32,
        ((1.0 + f.n_contributing_runs as f64).ln()) as f32,
        f.charge as f32,
        ((1.0 + sum_int).log10()) as f32,
        p.sequence.len() as f32,
        p.missed_cleavages as f32,
        n_detected as f32,
        im_diff.unwrap_or(0.0).abs() as f32,
        // Per-feature shape (biosaur2 single-run inputs): a well-formed feature
        // (more isotopic peaks, more scans) is more trustworthy than a junk
        // feature, which contributes random target+decoy matches equally. 0 when
        // the feature file lacks the column, so this is inert there.
        (1.0 + f.n_isotopes.unwrap_or(0.0)).ln() as f32,
        (1.0 + f.n_scans.unwrap_or(0.0)).ln() as f32,
        // Single-run PFM-quality columns (present on biosaur2 feature files).
        // These are the exact signals ms1searchpy's LightGBM PFM filter uses to
        // drop the random-match rate p to ~0.135 (its @5% depth). 0.0 when absent
        // (aligned matrices), so inert there — active only on single-run inputs.
        f.cosine_score.unwrap_or(0.0) as f32,
        f.isotope_score.unwrap_or(0.0) as f32,
        f.ppm_error.unwrap_or(0.0) as f32,
        f.neutron_offset.unwrap_or(0.0) as f32,
    ];
    if let Some(evidence) = &matrix.matrix_evidence {
        values.extend_from_slice(&evidence[pfm.feature_idx as usize]);
    }
    values
}

/// Stable fold assignment for a feature index.
fn fold_of(feature_idx: usize, n_folds: usize, seed: u64) -> usize {
    let mut x = (feature_idx as u64) ^ crate::seed_mix(seed);
    x ^= x >> 30;
    x = x.wrapping_mul(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    (x % n_folds as u64) as usize
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

/// Peptide, feature, decoy, ML score, deviation, rank fraction, included in any band.
type DiagnosticRow = (usize, usize, bool, f64, f64, f64, bool);

/// Final scoring output and the peptide evidence from the same calibration
/// candidate. Keep these owned together until candidate selection is complete.
struct FinalizedCandidate {
    proteins: Vec<ProteinId>,
    n_confident: usize,
    peptides: Vec<(u32, u32, bool)>,
    diagnostic: Option<Vec<DiagnosticRow>>,
    ml_selected: bool,
}

fn soft_depth(proteins: &[ProteinId]) -> f64 {
    proteins
        .iter()
        .filter(|p| !p.decoy)
        .map(|p| (1.0 - p.q_value / 0.05).clamp(0.0, 1.0))
        .sum()
}

/// Preserve scored evidence even when no cut passes the reporting threshold.
/// Only all-zero 1% counts use the existing 25%-FDR ML training set as a tie
/// breaker. A nonzero count always wins; equal nonzero counts keep the first cut.
fn select_deviation_cut<'a>(
    cuts: impl IntoIterator<Item = &'a [ProteinId]>,
    retain_zero: bool,
) -> Option<usize> {
    let mut best: Option<(usize, (usize, usize))> = None;
    for (i, proteins) in cuts.into_iter().enumerate() {
        let n = proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.01)
            .count();
        if n == 0 && !retain_zero {
            continue;
        }
        let training = if n == 0 {
            proteins
                .iter()
                .filter(|p| !p.decoy && p.q_value <= 0.25)
                .count()
        } else {
            0
        };
        let rank = (n, training);
        if best.as_ref().is_none_or(|(_, previous)| rank > *previous) {
            best = Some((i, rank));
        }
    }
    best.map(|(i, _)| i)
}

fn select_finalized_candidate(
    candidates: Vec<FinalizedCandidate>,
    protect_discoveries: bool,
) -> (usize, FinalizedCandidate) {
    let mut best: Option<(usize, FinalizedCandidate)> = None;
    let mut best_rank = (false, f64::NEG_INFINITY);
    for (i, candidate) in candidates.into_iter().enumerate() {
        let score = soft_depth(&candidate.proteins);
        // Evidence retained for training must not displace actual discoveries.
        // Before zero-discovery cuts retained their lists, their soft depth was
        // zero, so a positive-discovery candidate already always outranked them.
        let rank = (protect_discoveries && candidate.n_confident > 0, score);
        // Strict comparison deliberately preserves the first candidate on ties.
        if rank > best_rank {
            best_rank = rank;
            best = Some((i, candidate));
        }
    }
    best.expect("at least one calibration candidate")
}

/// Recovery is a fallback after the complete original search, never an extra
/// competitor against a successful ranking. Keep the original evidence if the
/// retry also fails to produce any reported target discoveries.
fn recover_zero_discoveries(
    original: ScoreResult,
    retry: impl FnOnce() -> ScoreResult,
) -> ScoreResult {
    let has_discoveries =
        |r: &ScoreResult| r.proteins.iter().any(|p| !p.decoy && p.q_value <= 0.01);
    if has_discoveries(&original) {
        return original;
    }
    let recovered = retry();
    if has_discoveries(&recovered) {
        log::info!("mass-anchor: evidence-retention recovery produced reported 1% targets");
        recovered
    } else {
        log::info!("mass-anchor: recovery has no reported 1% targets; preserving original result");
        original
    }
}

/// Run complete V3 first, then at most one broad pass. Timing is diagnostic
/// only and never participates in candidate acceptance or ranking.
fn run_recovery_bootstraps(
    has_rt: bool,
    mut run_pass: impl FnMut(bool, bool) -> ScoreResult,
) -> ScoreResult {
    if !has_rt {
        return ScoreResult {
            proteins: Vec::new(),
            peptides: Vec::new(),
            passes: Vec::new(),
        };
    }
    let v3_started = std::time::Instant::now();
    let initial_v3 = run_pass(false, false);
    let original_v3 = recover_zero_discoveries(initial_v3, || {
        log::info!("mass-anchor: original search has no reported 1% targets; attempting evidence-retention recovery");
        run_pass(false, true)
    });
    log::info!(
        "bounded-rt-recovery timing stage=complete_v3 elapsed_seconds={:.6} reported_q1_targets={}",
        v3_started.elapsed().as_secs_f64(),
        original_v3
            .proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.01)
            .count()
    );
    recover_zero_discoveries(original_v3, || {
        log::info!("bounded-rt-recovery: complete V3 has no reported 1% targets; starting one broad pass retain_zero=false applied_broad_floor=0.0");
        let broad_started = std::time::Instant::now();
        let recovered = run_pass(true, false);
        log::info!("bounded-rt-recovery timing stage=single_broad elapsed_seconds={:.6} reported_q1_targets={} retain_zero=false applied_broad_floor=0.0",
            broad_started.elapsed().as_secs_f64(),
            recovered.proteins.iter().filter(|p| !p.decoy && p.q_value <= 0.01).count());
        recovered
    })
}

/// One RT+mass-gated peptide→feature hit, exposed for the quant rollup.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PeptideHit {
    pub peptide_idx: u32,
    pub feature_idx: u32,
    pub decoy: bool,
}

/// Reduce all PFMs to the top-K best-mass-error targets and decoys per feature.
fn reduce_top_k(pfms: &[Pfm], n_features: usize, k: usize) -> Vec<usize> {
    // best |mass error| per feature, separately for targets and decoys
    let mut by_feature: Vec<(Vec<usize>, Vec<usize>)> = vec![(Vec::new(), Vec::new()); n_features];
    for (i, p) in pfms.iter().enumerate() {
        let bucket = if p.decoy {
            &mut by_feature[p.feature_idx as usize].1
        } else {
            &mut by_feature[p.feature_idx as usize].0
        };
        bucket.push(i);
    }
    let mut kept = Vec::new();
    for (targets, decoys) in by_feature.iter_mut() {
        for bucket in [targets, decoys] {
            bucket.sort_by(|&a, &b| {
                pfms[a]
                    .mass_error_ppm
                    .abs()
                    .partial_cmp(&pfms[b].mass_error_ppm.abs())
                    .unwrap()
            });
            bucket.truncate(k);
            kept.extend_from_slice(bucket);
        }
    }
    kept
}

/// Same peptide-disjoint CV / semi-supervised-label plumbing as
/// [`cv_train_predict`], but trains a real LightGBM classifier (via
/// `uno-lightgbm-sys`) instead of the pure-Rust `gbdt` crate. uno's own gbdt
/// crate has repeatedly failed to separate decoys from dim-real peptides on
/// this feature set (`ML diag: dim_mean ~= DECOY_mean` in the mass-anchor log,
/// see `ML_RESCORE_PORT.md`); LightGBM natively supports {0,1} binary labels
/// (no gbdt's {-1,+1} degenerate-gradient workaround) and is what
/// ms1searchpy itself uses, so this removes uno's own classifier as a
/// confound when judging whether the qpred-ensemble architecture is the
/// remaining lever.
/// Train on all folds != `test_fold` (pos=conf, neg=dim capped 3x, decoys
/// excluded) and write held-out predictions into `scores` for the test-fold rows.
fn lgbm_fold(
    feats: &[Vec<f32>],
    folds: &[usize],
    train_label: &[Option<f64>],
    params: &str,
    iters: usize,
    test_fold: usize,
    scores: &mut [f64],
) {
    let (mut pos_rows, mut neg_rows) = (Vec::new(), Vec::new());
    for p in 0..feats.len() {
        if folds[p] == test_fold {
            continue;
        }
        match train_label[p] {
            Some(l) if l >= 0.5 => pos_rows.push(p),
            Some(_) => neg_rows.push(p),
            None => {}
        }
    }
    if pos_rows.is_empty() || neg_rows.is_empty() {
        return;
    }
    let neg_cap = (pos_rows.len() * 3).max(20_000);
    if neg_rows.len() > neg_cap {
        neg_rows.sort_by_key(|&p| {
            let mut x = (p as u64).wrapping_mul(0x9e3779b97f4a7c15);
            x ^= x >> 29;
            x
        });
        neg_rows.truncate(neg_cap);
    }
    let train_feats: Vec<Vec<f32>> = pos_rows
        .iter()
        .chain(neg_rows.iter())
        .map(|&p| feats[p].clone())
        .collect();
    let train_labels: Vec<f32> = pos_rows
        .iter()
        .map(|_| 1.0f32)
        .chain(neg_rows.iter().map(|_| 0.0f32))
        .collect();
    let model =
        match crate::lightgbm::LgbmBooster::train(&train_feats, &train_labels, params, iters) {
            Ok(m) => m,
            Err(e) => {
                log::warn!("LightGBM fold {test_fold} training failed: {e}");
                return;
            }
        };
    let test_idx: Vec<usize> = (0..feats.len())
        .filter(|&p| folds[p] == test_fold)
        .collect();
    if test_idx.is_empty() {
        return;
    }
    let test_feats: Vec<Vec<f32>> = test_idx.iter().map(|&p| feats[p].clone()).collect();
    let preds = match model.predict(&test_feats) {
        Ok(p) => p,
        Err(e) => {
            log::warn!("LightGBM fold {test_fold} prediction failed: {e}");
            return;
        }
    };
    for (k, &p) in test_idx.iter().enumerate() {
        scores[p] = preds[k] as f64;
    }
}

/// Pure-Rust twin of [`lgbm_fold`] using `sequoia-boost` (an XGBoost reimplementation)
/// instead of the C LightGBM. IDENTICAL CV split, negative balancing (3x cap, same
/// hash order) and hyperparameters (binary:logistic, hist, depth/lr/iters, 0.8 row +
/// col subsample, seed 42, requested nthread=1). Only the tree library
/// differs. This is the default classifier.
fn sequoia_fold(
    feats: &[Vec<f32>],
    folds: &[usize],
    train_label: &[Option<f64>],
    depth: u32,
    lr: f64,
    min_child_weight: f64,
    iters: usize,
    test_fold: usize,
    seed: u64,
    scores: &mut [f64],
) {
    use sequoia_boost::prelude::*;
    let (mut pos_rows, mut neg_rows) = (Vec::new(), Vec::new());
    for p in 0..feats.len() {
        if folds[p] == test_fold {
            continue;
        }
        match train_label[p] {
            Some(l) if l >= 0.5 => pos_rows.push(p),
            Some(_) => neg_rows.push(p),
            None => {}
        }
    }
    if pos_rows.is_empty() || neg_rows.is_empty() {
        return;
    }
    let neg_cap = (pos_rows.len() * 3).max(20_000);
    if neg_rows.len() > neg_cap {
        neg_rows.sort_by_key(|&p| {
            let mut x = (p as u64).wrapping_mul(0x9e3779b97f4a7c15);
            x ^= x >> 29;
            x
        });
        neg_rows.truncate(neg_cap);
    }
    let ncol = feats.first().map(|f| f.len()).unwrap_or(0);
    if ncol == 0 {
        return;
    }
    let train_rows: Vec<usize> = pos_rows.iter().chain(neg_rows.iter()).copied().collect();
    let mut flat: Vec<f32> = Vec::with_capacity(train_rows.len() * ncol);
    for &p in &train_rows {
        flat.extend_from_slice(&feats[p]);
    }
    let labels: Vec<f32> = pos_rows
        .iter()
        .map(|_| 1.0f32)
        .chain(neg_rows.iter().map(|_| 0.0f32))
        .collect();
    let dtrain = match DMatrix::from_dense(&flat, train_rows.len(), ncol)
        .and_then(|d| d.with_labels(&labels))
    {
        Ok(d) => d,
        Err(e) => {
            log::warn!("sequoia fold {test_fold} DMatrix failed: {e}");
            return;
        }
    };
    let params = match TrainingParams::builder()
        .objective("binary:logistic")
        .tree_method(TreeMethod::Hist)
        .max_depth(depth as usize)
        .eta(lr)
        .subsample(0.8)
        .colsample_bytree(0.8)
        .min_child_weight(min_child_weight)
        .lambda(1.0)
        .alpha(0.0)
        .gamma(0.0)
        .max_bin(256)
        .nthread(1) // Current Sequoia uses the ambient Rayon pool despite this setting.
        .seed(42 ^ crate::seed_mix(seed))
        .build()
    {
        Ok(p) => p,
        Err(e) => {
            log::warn!("sequoia fold {test_fold} params failed: {e}");
            return;
        }
    };
    let model = match train(&params, &dtrain, iters) {
        Ok(m) => m,
        Err(e) => {
            log::warn!("sequoia fold {test_fold} training failed: {e}");
            return;
        }
    };
    let test_idx: Vec<usize> = (0..feats.len())
        .filter(|&p| folds[p] == test_fold)
        .collect();
    if test_idx.is_empty() {
        return;
    }
    let mut tflat: Vec<f32> = Vec::with_capacity(test_idx.len() * ncol);
    for &p in &test_idx {
        tflat.extend_from_slice(&feats[p]);
    }
    let dtest = match DMatrix::from_dense(&tflat, test_idx.len(), ncol) {
        Ok(d) => d,
        Err(e) => {
            log::warn!("sequoia fold {test_fold} test DMatrix failed: {e}");
            return;
        }
    };
    let preds = match model.predict(&dtest) {
        Ok(p) => p,
        Err(e) => {
            log::warn!("sequoia fold {test_fold} prediction failed: {e}");
            return;
        }
    };
    for (k, &p) in test_idx.iter().enumerate() {
        scores[p] = preds[k] as f64;
    }
}

fn cv_train_predict_lgbm(
    feats: &[Vec<f32>],
    folds: &[usize],
    train_label: &[Option<f64>],
    cfg: &ScoreConfig,
) -> Vec<f64> {
    let n = feats.len();
    // Fixed hyperparameters. A per-dataset random search (ms1searchpy's scheme) was
    // measured not to raise depth: the confident-vs-dim AUC caps near 0.649 whatever
    // the parameters, so the limit is the features and labels, not the tuning.
    // depth 7 was the empirical best on run10 (705@d6 -> 731@d7).
    let depth = cfg.max_depth.max(7);
    const ROUNDS: usize = 300;
    let lr = cfg.shrinkage.min(0.05) as f64;
    // DEFAULT ML backend = pure-Rust sequoia-boost (XGBoost clone), tuned mcw=80.
    // Validated 2026-07-21 (honest @1%): run10 sequoia 1218 = LightGBM 1218;
    // deephela-240min sequoia 1954 > LightGBM 1752 (+11.5%). Pure-Rust (drops the
    // vendored C lib_lightgbm.so) and byte-deterministic. A build with the
    // `lightgbm` feature uses the C LightGBM trainer when UNO_ML_LIGHTGBM=1 is set.
    if !(crate::lightgbm::AVAILABLE && std::env::var("UNO_ML_LIGHTGBM").is_ok()) {
        // Same byte-identical fold parallelization as the LightGBM path below: each
        // fold is seed-pinned and writes only
        // its own held-out rows, so training the folds concurrently and merging by
        // row-ownership reproduces the serial scatter exactly.
        let fold_scores: Vec<Vec<f64>> = (0..cfg.n_folds)
            .into_par_iter()
            .map(|f| {
                let mut s = vec![0.0f64; n];
                sequoia_fold(
                    feats,
                    folds,
                    train_label,
                    depth,
                    lr,
                    cfg.min_child_weight,
                    ROUNDS,
                    f,
                    cfg.effective_classifier_seed(),
                    &mut s,
                );
                s
            })
            .collect();
        let mut scores = vec![0.0f64; n];
        for i in 0..n {
            scores[i] = fold_scores[folds[i]][i];
        }
        return scores;
    }
    let num_leaves = (1u32 << depth.min(8)).saturating_sub(1).max(2);
    let lgb_seed = 42u64.wrapping_add(cfg.effective_classifier_seed());
    let params = format!(
            "objective=binary num_leaves={num_leaves} max_depth={depth} learning_rate={lr} \
             verbosity=-1 min_data_in_leaf=20 feature_fraction=0.8 bagging_fraction=0.8 bagging_freq=1 \
             num_threads=1 deterministic=true force_row_wise=true seed={lgb_seed} \
             feature_fraction_seed={lgb_seed} bagging_seed={lgb_seed} data_random_seed={lgb_seed}");
    // The folds are INDEPENDENT (each trains on its complement and writes only its
    // own held-out test rows) and each LightGBM booster is single-threaded &
    // seed-pinned, so training them concurrently is byte-identical to the serial
    // loop -- only much faster (3 sequential single-thread trainings -> 3 parallel).
    // Each fold writes into its own buffer; the merge is by ownership (row i is a
    // test row of exactly fold `folds[i]`), so it reproduces the serial scatter
    // exactly (no float-equality heuristics).
    let fold_scores: Vec<Vec<f64>> = (0..cfg.n_folds)
        .into_par_iter()
        .map(|f| {
            let mut s = vec![0.0f64; n];
            lgbm_fold(feats, folds, train_label, &params, ROUNDS, f, &mut s);
            s
        })
        .collect();
    let mut scores = vec![0.0f64; n];
    for i in 0..n {
        scores[i] = fold_scores[folds[i]][i];
    }
    scores
}

/// Robust spread (sigma estimate) of a centered-at-zero deviation sample, via
/// the median absolute value scaled to a Gaussian sigma. Resistant to the heavy
/// contamination in the positive seed.
fn robust_sigma(vals: impl Iterator<Item = f64>) -> f64 {
    let mut v: Vec<f64> = vals.filter(|x| x.is_finite()).map(|x| x.abs()).collect();
    if v.is_empty() {
        return f64::INFINITY;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mad = v[v.len() / 2];
    // |x| median -> sigma; guard against a degenerate zero spread.
    (mad / 0.6745).max(1e-9)
}

/// Sigma of the Gaussian CORE of a centered sample, via iterative sigma-clipping.
/// Real mass/RT errors form a tight Gaussian on a flat random-match background;
/// MAD is inflated by that background. Restricting to |x| <= 2.5σ and recomputing
/// the std converges to the true peak sigma (ms1searchpy fits a Gaussian for this).
fn clipped_sigma(vals: impl Iterator<Item = f64>) -> f64 {
    let mut v: Vec<f64> = vals.filter(|x| x.is_finite()).collect();
    // Sort before reducing. Every caller builds its input by iterating a HashMap,
    // so the values arrive in process-random order, and the two `sum::<f64>()`
    // below are not associative in floating point: the same sample gives a
    // slightly different sigma run to run. That sigma feeds the `dev <= cut`
    // acceptance, so the low bits reach the accepted protein set. Sorting also
    // makes the summation more accurate, since the magnitudes are then adjacent.
    v.sort_unstable_by(f64::total_cmp);
    if v.len() < 20 {
        return robust_sigma(v.into_iter());
    }
    let mut sig = robust_sigma(v.iter().copied());
    for _ in 0..8 {
        let core: Vec<f64> = v
            .iter()
            .copied()
            .filter(|&x| x.abs() <= 2.5 * sig)
            .collect();
        if core.len() < 20 {
            break;
        }
        let mean = core.iter().sum::<f64>() / core.len() as f64;
        let var = core.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / core.len() as f64;
        let new_sig = var.sqrt().max(1e-9);
        if (new_sig - sig).abs() < 1e-4 {
            sig = new_sig;
            break;
        }
        sig = new_sig;
    }
    sig
}

/// Gaussian-CORE sigma via histogram half-width-at-half-maximum. Real RT/mass
/// residuals form a narrow Gaussian on a WIDE flat random-match background; MAD /
/// sigma-clipping stay inflated by that background (uno's `clipped_sigma` pins at
/// the 3.5 clamp), giving a too-loose gate that admits decoy matches. This finds
/// the narrow peak directly (as ms1searchpy does): histogram, locate the
/// mode, subtract the flat baseline, and measure the half-max half-width.
fn gaussian_core_sigma(vals: impl Iterator<Item = f64>, span: f64) -> f64 {
    let v: Vec<f64> = vals.filter(|x| x.is_finite()).collect();
    if v.len() < 40 {
        return robust_sigma(v.into_iter());
    }
    // center on the median, histogram over [-span, span].
    let mut m = v.clone();
    m.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = m[m.len() / 2];
    const NB: usize = 201; // odd -> a center bin
    let bw = 2.0 * span / NB as f64;
    let mut hist = vec![0u32; NB];
    for &x in &v {
        let d = x - med;
        if d.abs() >= span {
            continue;
        }
        let b = (((d + span) / bw) as usize).min(NB - 1);
        hist[b] += 1;
    }
    // light 3-bin smoothing.
    let sm: Vec<f64> = (0..NB)
        .map(|i| {
            let lo = i.saturating_sub(1);
            let hi = (i + 1).min(NB - 1);
            (hist[lo] + hist[i] + hist[hi]) as f64 / (hi - lo + 1) as f64
        })
        .collect();
    let peak_idx = (0..NB)
        .max_by(|&a, &b| sm[a].partial_cmp(&sm[b]).unwrap())
        .unwrap();
    let peak = sm[peak_idx];
    // flat background = median of the outer 40% of bins (tails).
    let mut tails: Vec<f64> = Vec::new();
    for i in 0..NB {
        if !(NB * 3 / 10..=NB * 7 / 10).contains(&i) {
            tails.push(sm[i]);
        }
    }
    tails.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let baseline = tails[tails.len() / 2];
    let half = (peak + baseline) / 2.0;
    if peak <= baseline + 1.0 {
        return clipped_sigma(v.into_iter());
    }
    // walk out from the peak to the half-max crossing on each side.
    let mut l = peak_idx;
    while l > 0 && sm[l] > half {
        l -= 1;
    }
    let mut r = peak_idx;
    while r < NB - 1 && sm[r] > half {
        r += 1;
    }
    let hwhm = ((r - l) as f64 / 2.0) * bw;
    (hwhm / 1.1774).max(0.05) // FWHM = 2.355 sigma -> HWHM = 1.1774 sigma
}

/// Run the full scoring + FDR pipeline. Returns one [`Identification`] per
/// feature that matched at least one peptide.
pub fn score(
    matrix: &FeatureMatrix,
    db: &PeptideDb,
    pfms: &[Pfm],
    rt_model: Option<&RtModel>,
    im_model: Option<&crate::im::ImModel>,
    rt_library: Option<&std::collections::HashMap<String, f64>>,
    cfg: &ScoreConfig,
) -> ScoreResult {
    let n_features = matrix.features.len();
    let reduced = reduce_top_k(pfms, n_features, cfg.top_k);
    log::info!(
        "reduced {} PFMs to {} (top-{} per feature)",
        pfms.len(),
        reduced.len(),
        cfg.top_k
    );

    // Penultimate embeddings per unique peptide_idx, captured in the SAME pass that
    // predicts abstract RT below (the on-data RT fine-tune re-embeds exactly these
    // peptides, so a separate embed pass would repeat ~1.1M CNN forwards). Filled
    // only when the fine-tune will consume them; reused at the rt_feat build.
    // Abstract RT per reduced PFM. Prefer a precomputed DeepLC library (sequence-
    // aware, generalizes — the discriminating signal); fall back to the distilled
    // model. Either is then calibrated on-data to this gradient.
    let abstract_rt: Vec<Option<f64>> = if let Some(lib) = rt_library {
        let mut hits = 0usize;
        let v: Vec<Option<f64>> = reduced
            .iter()
            .map(|&i| {
                let seq = db.peptides[pfms[i].peptide_idx as usize].sequence.as_ref();
                let r = lib.get(seq).copied();
                if r.is_some() {
                    hits += 1;
                }
                r
            })
            .collect();
        log::info!(
            "abstract RT from DeepLC library: {}/{} reduced PFMs covered",
            hits,
            reduced.len()
        );
        v
    } else {
        match rt_model {
            Some(m) => {
                let t = std::time::Instant::now();
                // Predict once per UNIQUE peptide_idx, then scatter back. The reduced
                // set repeats each peptide across many features (~9M PFMs, ~1M unique),
                // so deduplicating cuts RT inference ~9x.
                let mut uniq: Vec<usize> = reduced
                    .iter()
                    .map(|&i| pfms[i].peptide_idx as usize)
                    .collect();
                uniq.sort_unstable();
                uniq.dedup();
                let seqs: Vec<&str> = uniq
                    .iter()
                    .map(|&pi| db.peptides[pi].sequence.as_ref())
                    .collect();
                let upreds = crate::rt_cache::predict_many_cached(m, &seqs);
                let pred_of: std::collections::HashMap<usize, f64> =
                    uniq.iter().copied().zip(upreds).collect();
                log::info!(
                    "predicted abstract RT for {} unique peptides ({} PFMs) ({:.1}s)",
                    uniq.len(),
                    reduced.len(),
                    t.elapsed().as_secs_f64()
                );
                reduced
                    .par_iter()
                    .map(|&i| pred_of.get(&(pfms[i].peptide_idx as usize)).copied())
                    .collect()
            }
            None => vec![None; reduced.len()],
        }
    };

    // uno's deliverable is the mass-anchor protein set. It needs only the reduced
    // PFMs + the abstract RT computed above: RT calibration, mass recalibration,
    // the iterative protein-bootstrap, and the per-protein binomial all run inside
    // `MassAnchor::run`.
    // RT is required — without it there is no protein evidence and no result.
    let has_rt = abstract_rt.iter().any(|a| a.is_some());
    // Precompute the entire target+decoy library before RT/IM rescoring.
    // Only charges with usable observed IM can consume these predictions.
    // The downstream shortlist and its per-charge calibration stay unchanged.
    if has_rt && cfg.ml_rescore && matrix.joint_evidence.is_none() {
        if let Some(model) = im_model {
            let charges: Vec<u8> = matrix
                .features
                .iter()
                .filter_map(|f| {
                    (f.charge > 0 && f.im.is_some_and(|v| v.is_finite() && v > 0.0))
                        .then_some(f.charge)
                })
                .collect();
            if !charges.is_empty() {
                let seqs: Vec<&str> = db.peptides.iter().map(|p| p.sequence.as_ref()).collect();
                model.precompute_library(&seqs, &charges);
            }
        }
    }
    if !has_rt {
        log::warn!("no RT model or RT library available; uno requires retention time -- no proteins produced");
    }
    let run_pass = |cfg: &ScoreConfig| {
        let search = has_rt
            .then(|| MassAnchor::new(&reduced, pfms, matrix, db, &abstract_rt, cfg, im_model))
            .flatten();
        let run_anchor = |broad_rt_bootstrap, retain_zero| {
            let (proteins, peptides) = search
                .as_ref()
                .and_then(|s| s.run(broad_rt_bootstrap, retain_zero))
                .unwrap_or_default();
            ScoreResult {
                proteins,
                peptides: peptides
                    .into_iter()
                    .map(|(peptide_idx, feature_idx, decoy)| PeptideHit {
                        peptide_idx,
                        feature_idx,
                        decoy,
                    })
                    .collect(),
                passes: Vec::new(),
            }
        };
        run_recovery_bootstraps(has_rt, run_anchor)
    };
    if cfg.consensus_passes <= 1 || !has_rt {
        return run_pass(cfg);
    }
    let (mut proteins, mut peptides, mut passes) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..cfg.consensus_passes {
        let pass_cfg = crate::consensus::pass_config(cfg, i);
        let result = run_pass(&pass_cfg);
        let summary = crate::consensus::summarise(&pass_cfg, &result.proteins);
        log::info!(
            "consensus pass {} of {}: {} targets at 1%",
            i + 1,
            cfg.consensus_passes,
            summary.targets_at_1pct
        );
        passes.push(summary);
        proteins.push(result.proteins);
        peptides.push(result.peptides);
    }
    let reported = crate::consensus::combine_proteins(&proteins);
    let peptides = crate::consensus::combine_peptides(&peptides, &proteins, &reported, |i| {
        &db.peptides[i as usize].proteins
    });
    ScoreResult {
        proteins: reported,
        peptides,
        passes,
    }
}

#[cfg(test)]
mod determinism_tests {
    use super::*;

    fn candidate(n: usize, feature: u32, q: f64) -> FinalizedCandidate {
        FinalizedCandidate {
            proteins: (0..n)
                .map(|i| ProteinId {
                    accession: format!("candidate_{feature}_{i}"),
                    decoy: false,
                    observed_peptides: 1,
                    theoretical_peptides: 1,
                    coverage: 1.0,
                    binomial_score: 1.0,
                    mean_rt_diff: 0.0,
                    mean_mass_z: 0.0,
                    mean_pep_score: 0.0,
                    q_value: q,
                })
                .collect(),
            n_confident: if q <= 0.01 { n } else { 0 },
            peptides: vec![(7, feature, false)],
            diagnostic: None,
            ml_selected: false,
        }
    }

    #[test]
    fn zero_discovery_cuts_retain_usable_training_evidence() {
        let weak = candidate(5, 10, 0.20).proteins;
        let useful = candidate(30, 20, 0.05).proteins;
        let mut decoys = candidate(100, 30, 0.005).proteins;
        for p in &mut decoys {
            p.decoy = true;
        }
        let cuts = [Vec::new(), weak, useful, decoys];
        let i = select_deviation_cut(cuts.iter().map(Vec::as_slice), true).unwrap();
        assert_eq!(i, 2);
        assert_eq!(
            cuts[i]
                .iter()
                .filter(|p| !p.decoy && p.q_value <= 0.01)
                .count(),
            0
        );
        assert_eq!(
            cuts[i]
                .iter()
                .filter(|p| !p.decoy && p.q_value <= 0.25)
                .count(),
            30
        );
        assert_eq!(select_deviation_cut(std::iter::empty(), true), None);
        // The first pass retains the exact legacy empty-cut behavior.
        assert_eq!(
            select_deviation_cut(cuts.iter().map(Vec::as_slice), false),
            None
        );
    }

    #[test]
    fn discovery_cut_selection_preserves_positive_counts_and_first_ties() {
        let training_only = candidate(1000, 10, 0.20).proteins;
        let discoveries = candidate(100, 20, 0.01).proteins;
        let mut tied = discoveries.clone();
        tied.extend(candidate(500, 30, 0.05).proteins);
        let cuts = [training_only, discoveries, tied];
        assert_eq!(
            select_deviation_cut(cuts.iter().map(Vec::as_slice), true),
            Some(1)
        );
        assert_eq!(
            select_deviation_cut(cuts.iter().map(Vec::as_slice), false),
            Some(1)
        );
        let empty = [Vec::new(), Vec::new()];
        assert_eq!(
            select_deviation_cut(empty.iter().map(Vec::as_slice), true),
            Some(0)
        );
    }

    /// A losing candidate evaluated later must never replace the winner's
    /// peptide-to-feature mapping used for grouping and quantification.
    #[test]
    fn finalized_candidate_retains_its_own_peptide_evidence() {
        let (i, winner) = select_finalized_candidate(
            vec![candidate(3, 10, 0.005), candidate(1, 20, 0.005)],
            true,
        );
        assert_eq!(i, 0);
        assert_eq!(winner.n_confident, 3);
        assert_eq!(winner.proteins[0].accession, "candidate_10_0");
        assert_eq!(winner.peptides, vec![(7, 10, false)]);
    }

    #[test]
    fn training_only_evidence_cannot_displace_confident_identifications() {
        // A broad training list has greater soft depth but no reportable hits.
        // This reproduces the low-input seed-3 regression in candidate selection.
        let training = candidate(300, 10, 0.02);
        let confident = candidate(117, 20, 0.01);
        assert!(soft_depth(&training.proteins) > soft_depth(&confident.proteins));
        let (i, winner) = select_finalized_candidate(vec![training, confident], true);
        assert_eq!(i, 1);
        assert_eq!(winner.n_confident, 117);
        assert_eq!(winner.peptides, vec![(7, 20, false)]);
        // When every candidate has zero discoveries, retain useful ranked
        // evidence; no confidence threshold is weakened to manufacture hits.
        let (i, winner) = select_finalized_candidate(
            vec![candidate(100, 10, 0.02), candidate(300, 20, 0.02)],
            true,
        );
        assert_eq!(i, 1);
        assert_eq!(winner.n_confident, 0);
    }

    #[test]
    fn original_pass_preserves_legacy_soft_depth_selection() {
        // Experimental modes can produce training-only legacy rankings. The
        // first pass must preserve their original selection semantics too.
        let (i, winner) = select_finalized_candidate(
            vec![candidate(300, 10, 0.02), candidate(117, 20, 0.01)],
            false,
        );
        assert_eq!(i, 0);
        assert_eq!(winner.n_confident, 0);
    }

    fn recovery_result(n: usize, feature: u32, q: f64) -> ScoreResult {
        let c = candidate(n, feature, q);
        ScoreResult {
            proteins: c.proteins,
            peptides: c
                .peptides
                .into_iter()
                .map(|(peptide_idx, feature_idx, decoy)| PeptideHit {
                    peptide_idx,
                    feature_idx,
                    decoy,
                })
                .collect(),
            passes: Vec::new(),
        }
    }

    #[test]
    fn successful_original_search_never_invokes_recovery() {
        let result = recover_zero_discoveries(recovery_result(117, 10, 0.01), || {
            panic!("a successful original ranking must not compete against rescue candidates")
        });
        assert_eq!(result.proteins.len(), 117);
        assert_eq!(result.peptides[0].feature_idx, 10);
    }

    #[test]
    fn failed_recovery_preserves_original_lower_confidence_evidence() {
        let mut calls = 0;
        let result = recover_zero_discoveries(recovery_result(30, 10, 0.03), || {
            calls += 1;
            recovery_result(300, 20, 0.02)
        });
        assert_eq!(calls, 1);
        assert_eq!(result.proteins.len(), 30);
        assert_eq!(result.peptides[0].feature_idx, 10);
    }

    #[test]
    fn recovery_requires_actual_target_discoveries_and_keeps_their_map() {
        let mut original = recovery_result(30, 10, 0.005);
        for p in &mut original.proteins {
            p.decoy = true;
        }
        let result = recover_zero_discoveries(original, || recovery_result(100, 20, 0.01));
        assert_eq!(result.proteins.len(), 100);
        assert_eq!(result.peptides[0].feature_idx, 20);
        let mut decoys = recovery_result(300, 30, 0.005);
        for p in &mut decoys.proteins {
            p.decoy = true;
        }
        let result = recover_zero_discoveries(recovery_result(30, 10, 0.03), || decoys);
        assert_eq!(result.peptides[0].feature_idx, 10);
    }

    #[test]
    fn rt_recovery_preserves_successful_initial_v3_lazily() {
        let mut calls = Vec::new();
        let result = run_recovery_bootstraps(true, |broad, retain| {
            calls.push((broad, retain));
            assert_eq!(
                (broad, retain),
                (false, false),
                "successful V3 must not run another pass"
            );
            recovery_result(117, 10, 0.01)
        });
        assert_eq!(calls, [(false, false)]);
        assert_eq!(result.proteins.len(), 117);
        assert_eq!(result.peptides[0].feature_idx, 10);
    }

    #[test]
    fn rt_recovery_waits_for_complete_v3_retention_policy() {
        let mut calls = Vec::new();
        let result = run_recovery_bootstraps(true, |broad, retain| {
            assert!(
                !broad,
                "V3 retention success must prevent broad RT from running"
            );
            calls.push((broad, retain));
            if retain {
                recovery_result(50, 20, 0.01)
            } else {
                recovery_result(30, 10, 0.02)
            }
        });
        assert_eq!(calls, [(false, false), (false, true)]);
        assert_eq!(result.proteins.len(), 50);
        assert_eq!(result.peptides[0].feature_idx, 20);
    }

    #[test]
    fn rt_recovery_requires_actual_targets_and_never_runs_broad_retention() {
        let mut calls = Vec::new();
        let result = run_recovery_bootstraps(true, |broad, retain| {
            calls.push((broad, retain));
            match (broad, retain) {
                (false, false) => {
                    let mut result = recovery_result(300, 10, 0.001);
                    for protein in &mut result.proteins {
                        protein.decoy = true;
                    }
                    result
                }
                (false, true) => recovery_result(400, 20, 0.02),
                (true, false) => recovery_result(25, 40, 0.01),
                (true, true) => panic!("bounded recovery must never run broad retention"),
            }
        });
        assert_eq!(calls, [(false, false), (false, true), (true, false)]);
        assert_eq!(result.proteins.len(), 25);
        assert_eq!(result.peptides[0].feature_idx, 40);
    }

    #[test]
    fn failed_broad_recovery_preserves_original_v3_proteins_and_peptides() {
        let mut calls = Vec::new();
        let result = run_recovery_bootstraps(true, |broad, retain| {
            calls.push((broad, retain));
            let feature = 10 + 10 * calls.len() as u32;
            let mut result = recovery_result(
                if broad { 1000 } else { 30 },
                feature,
                if broad { 0.001 } else { 0.03 },
            );
            if broad {
                for protein in &mut result.proteins {
                    protein.decoy = true;
                }
            }
            result
        });
        assert_eq!(calls, [(false, false), (false, true), (true, false)]);
        assert_eq!(result.proteins.len(), 30);
        assert!(result
            .proteins
            .iter()
            .all(|p| !p.decoy && p.q_value == 0.03));
        assert_eq!(result.proteins[0].accession, "candidate_20_0");
        assert_eq!(result.peptides[0].feature_idx, 20);
    }

    #[test]
    fn rt_recovery_without_predictions_never_runs_any_bootstrap() {
        let result = run_recovery_bootstraps(false, |_, _| {
            panic!("no RT must remain an early empty result")
        });
        assert!(result.proteins.is_empty());
        assert!(result.peptides.is_empty());
    }

    #[test]
    fn bounded_recovery_policy_repeats_identically_despite_fresh_timing() {
        let mut expected = None;
        for _ in 0..16 {
            let mut calls = Vec::new();
            let result = run_recovery_bootstraps(true, |broad, retain| {
                calls.push((broad, retain));
                assert!(!(broad && retain));
                recovery_result(
                    if broad { 11 } else { 30 },
                    if broad { 40 } else { 10 },
                    if broad { 0.01 } else { 0.02 },
                )
            });
            let signature = (
                calls,
                result
                    .proteins
                    .iter()
                    .map(|p| (p.accession.clone(), p.q_value.to_bits(), p.decoy))
                    .collect::<Vec<_>>(),
                result
                    .peptides
                    .iter()
                    .map(|p| (p.peptide_idx, p.feature_idx, p.decoy))
                    .collect::<Vec<_>>(),
            );
            if let Some(ref prior) = expected {
                assert_eq!(&signature, prior);
            } else {
                expected = Some(signature);
            }
        }
    }

    /// Ties retain the first candidate's entire result, while a later winner
    /// carries its own map; scoring mode changes must not change ownership.
    #[test]
    fn finalized_candidate_ties_and_later_winners_keep_matching_evidence() {
        let (i, tie) = select_finalized_candidate(
            vec![candidate(2, 10, 0.005), candidate(2, 20, 0.005)],
            true,
        );
        assert_eq!(i, 0);
        assert_eq!(tie.peptides, vec![(7, 10, false)]);
        let (i, later) = select_finalized_candidate(
            vec![candidate(1, 10, 0.005), candidate(3, 20, 0.005)],
            true,
        );
        assert_eq!(i, 1);
        assert_eq!(later.proteins[0].accession, "candidate_20_0");
        assert_eq!(later.peptides, vec![(7, 20, false)]);
    }

    /// `clipped_sigma` must not depend on the order it sees its sample.
    ///
    /// Every caller builds the input by iterating a `HashMap`, so the order is
    /// process-random, and the function reduces with `sum::<f64>()`, which is not
    /// associative in floating point. The resulting sigma feeds the `dev <= cut`
    /// acceptance, so a low-bit difference reaches the accepted protein set. This
    /// is the regression test for that fix: shuffled input, bit-identical output.
    #[test]
    fn clipped_sigma_is_order_invariant() {
        // A tight Gaussian-ish core plus a flat background, i.e. the shape the
        // function exists to handle, and large enough to pass its n >= 20 gate.
        let base: Vec<f64> = (0..400)
            .map(|i| {
                let x = (i % 41) as f64 - 20.0;
                if i % 17 == 0 {
                    x * 3.7
                } else {
                    x * 0.11
                }
            })
            .collect();

        let want = clipped_sigma(base.iter().copied());

        // Deterministic shuffles (no RNG: the test must not need one).
        for stride in [7usize, 13, 29, 97] {
            let mut shuffled = Vec::with_capacity(base.len());
            let mut i = 0usize;
            for _ in 0..base.len() {
                shuffled.push(base[i]);
                i = (i + stride) % base.len();
            }
            shuffled.reverse();
            let got = clipped_sigma(shuffled.into_iter());
            assert_eq!(
                want.to_bits(),
                got.to_bits(),
                "clipped_sigma changed with input order (stride {stride}): {want} vs {got}"
            );
        }
    }

    /// The same property for the degenerate branch (n < 20 -> `robust_sigma`).
    #[test]
    fn clipped_sigma_is_order_invariant_below_the_gate() {
        let base: Vec<f64> = vec![0.4, -1.2, 0.03, 2.9, -0.7, 0.11, -0.02, 1.4, 0.8, -0.35];
        let want = clipped_sigma(base.iter().copied());
        let mut rev = base.clone();
        rev.reverse();
        assert_eq!(want.to_bits(), clipped_sigma(rev.into_iter()).to_bits());
    }
}

#[cfg(test)]
mod stage_seed_tests {
    use super::*;

    #[test]
    fn old_configs_preserve_every_scoring_stream() {
        for seed in [0, 1, 42, u64::MAX] {
            let cfg: ScoreConfig =
                serde_json::from_value(serde_json::json!({ "seed": seed })).unwrap();
            assert_eq!(cfg.effective_rt_seed(), seed);
            assert_eq!(cfg.effective_cv_seed(), seed);
            assert_eq!(cfg.effective_classifier_seed(), seed);
            let old_folds: Vec<_> = (0..100).map(|i| fold_of(i, 3, seed)).collect();
            let new_folds: Vec<_> = (0..100)
                .map(|i| fold_of(i, 3, cfg.effective_cv_seed()))
                .collect();
            assert_eq!(old_folds, new_folds);
        }
    }

    #[test]
    fn explicit_zero_pins_stages_across_parent_seeds() {
        let mut cfg: ScoreConfig = serde_json::from_value(serde_json::json!({
            "seed": 9, "rt_seed": 0, "cv_seed": 0, "classifier_seed": 0,
        }))
        .unwrap();
        for seed in [0, 1, 9, u64::MAX] {
            cfg.seed = seed;
            assert_eq!(cfg.effective_rt_seed(), 0);
            assert_eq!(cfg.effective_cv_seed(), 0);
            assert_eq!(cfg.effective_classifier_seed(), 0);
        }
    }

    #[test]
    fn stage_overrides_are_independent() {
        let mut cfg = ScoreConfig {
            seed: 7,
            ..ScoreConfig::default()
        };
        cfg.rt_seed = Some(11);
        assert_eq!(
            (
                cfg.effective_rt_seed(),
                cfg.effective_cv_seed(),
                cfg.effective_classifier_seed()
            ),
            (11, 7, 7)
        );
        cfg.cv_seed = Some(13);
        assert_eq!(
            (
                cfg.effective_rt_seed(),
                cfg.effective_cv_seed(),
                cfg.effective_classifier_seed()
            ),
            (11, 13, 7)
        );
        cfg.classifier_seed = Some(17);
        assert_eq!(
            (
                cfg.effective_rt_seed(),
                cfg.effective_cv_seed(),
                cfg.effective_classifier_seed()
            ),
            (11, 13, 17)
        );
        let original_folds: Vec<_> = (0..100).map(|i| fold_of(i, 3, 7)).collect();
        let changed_folds: Vec<_> = (0..100)
            .map(|i| fold_of(i, 3, cfg.effective_cv_seed()))
            .collect();
        assert_ne!(original_folds, changed_folds);
    }
}

#[cfg(test)]
mod config_tests {
    use super::*;

    #[test]
    fn unusable_ensemble_and_classifier_settings_are_rejected() {
        let check = |v| serde_json::from_value::<ScoreConfig>(v).unwrap().validate();
        assert!(ScoreConfig::default().validate().is_ok());
        assert!(check(serde_json::json!({ "ensemble_bands_used": 0 })).is_err());
        assert!(check(serde_json::json!({ "ensemble_bands": 10 })).is_err());
        assert!(check(serde_json::json!({ "min_child_weight": -1.0 })).is_err());
        assert!(check(serde_json::json!({ "ensemble_bands": 14 })).is_ok());
    }

    /// Off, the key stays out of the run manifest, which is then the same as before it existed.
    #[test]
    fn rt_curve_bend_is_off_by_default_and_recorded_only_when_on() {
        let mut cfg = ScoreConfig::default();
        assert!(!cfg.rt_curve_bend);
        let shown = |c: &ScoreConfig| {
            serde_json::to_value(c)
                .unwrap()
                .get("rt_curve_bend")
                .cloned()
        };
        assert_eq!(shown(&cfg), None);
        cfg.rt_curve_bend = true;
        assert_eq!(shown(&cfg), Some(true.into()));
    }

    #[test]
    fn unused_keys_still_parse() {
        let shipped = serde_json::to_value(ScoreConfig::default()).unwrap();
        for key in UNUSED_SCORING_KEYS {
            assert!(shipped.get(key).is_some(), "{key}");
        }
    }
}
