//! The identification core: a mass-only protein bootstrap, an RT calibration on its
//! peptides, repeated mass + RT deviation searches, and the classifier rescoring.
//!
//! [`MassAnchor::run`] is the whole search for one bootstrap mode. Each stage is a
//! method that takes what it needs and returns its result; nothing is shared through
//! globals. Stages, in order: [`MassAnchor::new`] (matches per peptide),
//! [`MassAnchor::bootstrap`] (mass shift and anchors), [`MassAnchor::calibrate_rt`],
//! [`MassAnchor::stages`] per RT-sigma candidate, [`MassAnchor::rescore`], and
//! [`MassAnchor::finalize`].

use super::*;
use std::collections::{HashMap, HashSet};

/// One shortlisted peptide: index, decoy, position of its best match, deviation.
type Item = (usize, bool, usize, f64);
/// Per peptide: median and summed |RT difference|, median and summed |mass z|, distinct
/// charges, distinct mobilities, coherent matches.
type GroupStats = HashMap<usize, (f64, f64, f64, f64, f32, f32, usize)>;

/// Inputs of one search and the per-peptide matches every stage reads.
pub(super) struct MassAnchor<'a> {
    pub reduced: &'a [usize],
    pub pfms: &'a [Pfm],
    pub matrix: &'a FeatureMatrix,
    pub db: &'a PeptideDb,
    pub abstract_rt: &'a [Option<f64>],
    pub cfg: &'a ScoreConfig,
    pub im_model: Option<&'a crate::im::ImModel>,
    has_iso: bool,
    /// Best monoisotopic match per peptide: (mass error, position in `reduced`).
    best: HashMap<usize, (f64, usize)>,
    /// Every monoisotopic match per peptide, best feature first.
    pep_pfms: HashMap<usize, Vec<(f64, usize)>>,
    /// Theoretical peptide count per (decoy, accession).
    theo: rustc_hash::FxHashMap<(bool, &'a str), u32>,
    decoy_theo_sum: u64,
}

/// Result of the mass-only bootstrap.
struct MassFit<'a> {
    shift: f64,
    sigma: f64,
    anchor_pos: Vec<usize>,
    confident: HashSet<(bool, &'a str)>,
    /// The set came from the top-score rescue, so it is contaminated by construction.
    rescued: bool,
}

/// Mass window of the deviation search (ppm).
#[derive(Clone, Copy)]
struct Window {
    shift: f64,
    sigma: f64,
    gate: f64,
    rescued: bool,
}

/// How an estimated RT sigma is adjusted for one calibration candidate.
#[derive(Clone, Copy)]
struct SigmaScale {
    floor: f64,
    mult: f64,
}

struct RtFit {
    cal: Calibration,
    /// RANSAC-inlier anchors.
    clean: Vec<usize>,
    /// Keep this calibration through every stage instead of refitting it.
    frozen: bool,
}

struct Deviation {
    n: usize,
    cut: f64,
    proteins: Vec<ProteinId>,
    confident: HashSet<String>,
}

/// Best stage of one calibration candidate.
struct StageRun {
    n: usize,
    cut: f64,
    proteins: Vec<ProteinId>,
    cal: Calibration,
    soft: f64,
    scale: SigmaScale,
}

/// What a search publishes: proteins, and (peptide, feature, decoy) evidence.
pub(super) type Published = (Vec<ProteinId>, Vec<(u32, u32, bool)>);

impl<'a> MassAnchor<'a> {
    /// Group the monoisotopic matches by peptide. `None` when too few peptides match.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        reduced: &'a [usize],
        pfms: &'a [Pfm],
        matrix: &'a FeatureMatrix,
        db: &'a PeptideDb,
        abstract_rt: &'a [Option<f64>],
        cfg: &'a ScoreConfig,
        im_model: Option<&'a crate::im::ImModel>,
    ) -> Option<Self> {
        // Best mono (offset==0) match per peptide: (mass_error_ppm, reduced position).
        // A peptide is "matched" if this best error falls inside the current mass
        // window — binary set membership, exactly like ms1searchpy's `set(seqs)`.
        // Restrict to high-isotope features (ms1searchpy's `ci`=4 calibration quality)
        // when shape descriptors are present. Junk low-isotope features contribute most
        // of the random mass-coincidence background; excluding them drops the binomial's
        // p from ~0.44 toward ms1searchpy's ~0.10, which is the bulk of the mass-stage
        // depth gap. Inert (no filter) when the input lacks n_isotopes.
        const MIN_ISOTOPES: f64 = 3.0;
        let has_iso = matrix.features.iter().any(|f| f.n_isotopes.is_some());
        let mut best: HashMap<usize, (f64, usize)> = HashMap::new();
        for (pos, &i) in reduced.iter().enumerate() {
            if pfms[i].isotope_offset != 0 {
                continue;
            }
            if matrix.joint_evidence.as_ref().is_some_and(|groups| {
                !groups[pfms[i].feature_idx as usize]
                    .first()
                    .is_some_and(|o| o.bootstrap_eligible)
            }) {
                continue;
            }
            if has_iso
                && matrix.features[pfms[i].feature_idx as usize]
                    .n_isotopes
                    .unwrap_or(0.0)
                    < MIN_ISOTOPES
            {
                continue;
            }
            let cand_err = pfms[i].mass_error_ppm;
            let e = best
                .entry(pfms[i].peptide_idx as usize)
                .or_insert((f64::INFINITY, pos));
            let better = if cand_err.abs() < e.0.abs() {
                true
            } else if cand_err.abs() == e.0.abs() && e.0.is_finite() {
                // Exact mass-error tie (koth's exhaustive mode emits near-duplicate
                // features at the same mass). Break it on feature quality so the
                // representative feature — and thus this peptide's anchor RT — does not
                // depend on feature row order. Without this, `best` picks the first-seen
                // feature, making RANSAC calibration and the whole result swing with the
                // input's row order.
                let cf = &matrix.features[pfms[i].feature_idx as usize];
                let ef = &matrix.features[pfms[reduced[e.1]].feature_idx as usize];
                feature_cmp(cf, ef) == Ordering::Less
            } else {
                false
            };
            if better {
                *e = (cand_err, pos);
            }
        }
        if best.len() < 100 {
            return None;
        }
        // ALL mono PFMs per peptide (every feature it matches), no isotope filter —
        // used by the RT stage. A present peptide is "matched" if ANY of its features
        // is consistent in BOTH mass and RT (ms1searchpy's set membership over all
        // PFMs). Using only the best-MASS feature misses present peptides whose real
        // feature is out-massed by a random coincidence; checking every feature finds
        // the real one (tight mass AND tight RT) — this is the 7x RT multiplier.
        // ALL mono PFMs per peptide (every feature it matches), for the single-pass
        // any-feature RT stage: a peptide is "seen" if ANY of its features is consistent
        // in both mass and RT (recovers low-isotope real peptides -> the RT multiplier).
        let mut pep_pfms: HashMap<usize, Vec<(f64, usize)>> = HashMap::new();
        for (pos, &i) in reduced.iter().enumerate() {
            if pfms[i].isotope_offset != 0 {
                continue;
            }
            pep_pfms
                .entry(pfms[i].peptide_idx as usize)
                .or_default()
                .push((pfms[i].mass_error_ppm, pos));
        }
        // Canonicalize each peptide's PFM list best-feature-first (see `feature_cmp`),
        // so every downstream "best PFM" selection with a first-seen / strict-`<`
        // tie-break resolves identically regardless of the input's feature row order.
        // Without this, koth's exhaustive near-duplicate features (equal mass_error or
        // equal mass+RT deviation) let row order pick a different representative PFM,
        // perturbing the ML feature vectors and swinging the final protein count.
        for v in pep_pfms.values_mut() {
            v.sort_by(|&(_, pa), &(_, pb)| {
                let fa = &matrix.features[pfms[reduced[pa]].feature_idx as usize];
                let fb = &matrix.features[pfms[reduced[pb]].feature_idx as usize];
                feature_cmp(fa, fb)
            });
        }
        // Theoretical peptide count per (decoy, accession), and the decoy totals used
        // for the binomial background rate p = mean(decoy matched)/mean(decoy theo).
        let mut theo: rustc_hash::FxHashMap<(bool, &str), u32> = rustc_hash::FxHashMap::default();
        for pep in &db.peptides {
            for prot in &pep.proteins {
                *theo.entry((pep.decoy, prot.as_ref())).or_insert(0) += 1;
            }
        }
        let decoy_theo_sum: u64 = theo
            .iter()
            .filter(|((d, _), _)| *d)
            .map(|(_, &c)| c as u64)
            .sum();

        Some(Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            cfg,
            im_model,
            has_iso,
            best,
            pep_pfms,
            theo,
            decoy_theo_sum,
        })
    }

    /// One complete search. `None` when no calibration could be made.
    pub fn run(&self, broad_rt_bootstrap: bool, retain_zero: bool) -> Option<Published> {
        let mass = self.bootstrap();
        let rt = self.calibrate_rt(&mass, broad_rt_bootstrap)?;
        let window = Window {
            shift: mass.shift,
            sigma: mass.sigma,
            gate: (3.0_f64 * mass.sigma).min(self.cfg.mass_anchor_ppm),
            rescued: mass.rescued,
        };
        let confident = self.stage_one_proteins(mass, &rt.clean);
        let runs = self.candidates(&rt, window, &confident, retain_zero);
        Some(self.finalize(&runs, window, retain_zero))
    }

    /// Mass shift, mass sigma and anchor peptides from mass evidence alone.
    fn bootstrap(&self) -> MassFit<'a> {
        let &Self {
            db,
            cfg,
            ref best,
            ref theo,
            decoy_theo_sum,
            ..
        } = self;
        // Iterative bootstrap: start at the full search tolerance, identify confident
        // proteins by the size-adjusted binomial, recalibrate mass on THEIR peptides,
        // tighten the window to +/-3 sigma, and repeat. The discrimination comes from
        // the binomial detecting each real protein's ~n_present excess of matched
        // peptides over the p*n random background — it works at high p too.
        let (mut shift, mut sigma) = (0.0f64, 3.5f64);
        let mut anchor_pos: Vec<usize> = Vec::new();
        let (mut last_nt, mut last_p) = (0usize, 0.0f64);
        let mut mass_confident: HashSet<(bool, &str)> = HashSet::new();
        // The tol=3*sigma feedback loop is not guaranteed to converge monotonically: an
        // early round admitting a few extra random matches can inflate that round's
        // recalibrated sigma, which widens next round's tolerance, admitting MORE noise,
        // in a runaway spiral. Measured repeatedly (run10, multiple configs): round 1
        // finds the MOST confident proteins with the tightest sigma, then rounds 2-4
        // monotonically WORSEN (e.g. 174->85->87->70 confident, sigma 0.64->0.74) even
        // though the loop keeps running and unconditionally uses the LAST round's
        // result. Track the best round by confident-protein count and use IT, instead
        // of assuming the final round is the best one.
        #[allow(clippy::type_complexity)]
        let mut best_round: Option<(
            usize,
            f64,
            f64,
            Vec<usize>,
            f64,
            HashSet<(bool, &str)>,
        )> = None;
        // Both calibrations below (mass shift/sigma, RANSAC RT) need at least this
        // many anchor peptides; a bootstrap ending under it produces no calibration.
        const MIN_CALIB_ANCHORS: usize = 50;
        #[allow(clippy::type_complexity)]
        let mut rescue: Option<(usize, HashSet<(bool, &str)>, Vec<usize>, Vec<f64>, f64)> = None;
        let mut rescued_bootstrap = false;
        for round in 0..5 {
            let tol = if round == 0 {
                cfg.mass_anchor_ppm
            } else {
                (3.0 * sigma).min(cfg.mass_anchor_ppm)
            };
            // Matched peptides -> per-protein positions.
            let mut prot_peps: HashMap<(bool, &str), Vec<usize>> = HashMap::new();
            for (&pi, &(err, pos)) in best {
                if (err - shift).abs() > tol {
                    continue;
                }
                let pep = &db.peptides[pi];
                for prot in &pep.proteins {
                    prot_peps
                        .entry((pep.decoy, prot.as_ref()))
                        .or_default()
                        .push(pos);
                }
            }
            let decoy_matched: u64 = prot_peps
                .iter()
                .filter(|((d, _), _)| *d)
                .map(|(_, v)| v.len() as u64)
                .sum();
            let p = if decoy_theo_sum == 0 {
                0.5
            } else {
                (decoy_matched as f64 / decoy_theo_sum as f64).clamp(1e-4, 0.95)
            };
            // Size-adjusted binomial score per protein.
            let mut scored: Vec<(f64, bool, (bool, &str))> = prot_peps
                .iter()
                .map(|(&key, peps)| {
                    let n = theo.get(&key).copied().unwrap_or(peps.len() as u32);
                    let s = -crate::protein::binom_sf_ge_k(peps.len() as u32, n, p).log10();
                    (s, key.0, key)
                })
                .collect();
            scored.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then_with(|| a.2.cmp(&b.2)));
            // Target/decoy FDR walk -> confident target proteins (q <= 0.05).
            let (mut t, mut d) = (0usize, 0usize);
            let mut confident: HashSet<(bool, &str)> = HashSet::new();
            for (_, decoy, key) in &scored {
                if *decoy {
                    d += 1;
                } else {
                    t += 1;
                }
                let q = if t == 0 { 1.0 } else { d as f64 / t as f64 };
                if q <= 0.05 && !*decoy {
                    confident.insert(*key);
                }
                if t > 50 && q > 0.5 {
                    break;
                }
            }
            // Anchors + recalibration set = matched peptides of confident proteins.
            // Sorted key order: `best` is a HashMap, and `cerr` is reduced by
            // `clipped_sigma` below, which is a float reduction.
            let mut best_keys: Vec<usize> = best.keys().copied().collect();
            best_keys.sort_unstable();
            let collect_anchors = |confident: &HashSet<(bool, &str)>| -> (Vec<usize>, Vec<f64>) {
                let mut anchor_pos: Vec<usize> = Vec::new();
                let mut cerr: Vec<f64> = Vec::new();
                for &pi in &best_keys {
                    let (err, pos) = best[&pi];
                    if (err - shift).abs() > tol {
                        continue;
                    }
                    let pep = &db.peptides[pi];
                    // DECOY GUARD. `confident` is keyed (is_decoy, accession) and this
                    // asks only for the TARGET entry, but a decoy peptide carries the
                    // same parent accessions as the target it was shuffled from, so
                    // without this check a decoy peptide of a confident target protein
                    // is admitted as a mass anchor and into the recalibration sample.
                    // The RT path (`rt_sigma`) has always guarded this; the mass path
                    // did not, which is the asymmetry that gave it away.
                    if pep.decoy {
                        continue;
                    }
                    if pep
                        .proteins
                        .iter()
                        .any(|pr| confident.contains(&(false, pr.as_ref())))
                    {
                        anchor_pos.push(pos);
                        cerr.push(err);
                    }
                }
                (anchor_pos, cerr)
            };
            let (ap, cerr) = collect_anchors(&confident);
            // ANCHOR-STARVATION RESCUE (candidate only; applied after the loop). The
            // walk above uses the INSTANTANEOUS d/t, so the confident set is
            // essentially "the targets ranked above the first decoy protein" (after
            // the first decoy, d/t stays > 0.05 until t >= 20d). Where the first
            // decoy lands is a property of the decoy draw, not of the data: on timsTOF
            // Ultra 2 at p~0.22 the same run gives 21 targets above the first decoy
            // with one seed and 7 with another. 7 proteins carry ~35 anchor peptides,
            // below the 50 both calibrations need; when no round does better, mass
            // stays at the 3.5 ppm default, RT calibration is skipped, and the run
            // reports 0 proteins (5 of 20 seeds, 2026-09-11). A proper (suffix-min)
            // q-value does not help: at p~0.22 the mass-only binomial separates only
            // ~20 proteins from the decoys and below that the two interleave, so a
            // q-controlled set is intrinsically tiny and seed-dependent. The anchors
            // are a CALIBRATION sample, not a result: they feed median / clipped-sigma
            // / RANSAC, all of which tolerate contamination (a healthy seed's 258
            // anchors were themselves 59% RANSAC outliers). So take the top-scored
            // target proteins regardless of q until the sample is big enough — but
            // only as a fallback for a bootstrap that ends uncalibrated. Applying it
            // to any starved ROUND is too eager: seeds whose round 0 starves but whose
            // later rounds recover on their own lose depth to the contaminated set
            // (302->124, 301->200, 277->137, 221->170), while the post-loop fallback
            // leaves every run that calibrates at all byte-identical.
            const RESCUE_ANCHOR_PEPTIDES: usize = 250;
            const RESCUE_MAX_PROTEINS: usize = 150;
            if cerr.len() < MIN_CALIB_ANCHORS {
                let (mut t, mut d) = (0usize, 0usize);
                let mut rescued: HashSet<(bool, &str)> = HashSet::new();
                // Unique matched positions, so shared peptides are not double-counted.
                let mut est: HashSet<usize> = HashSet::new();
                let mut q_last = 0.0f64;
                for (_, decoy, key) in &scored {
                    if *decoy {
                        d += 1;
                        continue;
                    }
                    t += 1;
                    rescued.insert(*key);
                    if let Some(v) = prot_peps.get(key) {
                        est.extend(v.iter().copied());
                    }
                    q_last = d as f64 / t as f64;
                    if est.len() >= RESCUE_ANCHOR_PEPTIDES || rescued.len() >= RESCUE_MAX_PROTEINS {
                        break;
                    }
                }
                let (rap, rcerr) = collect_anchors(&rescued);
                log::info!(
                "mass-anchor round {}: strict walk left {} proteins / {} anchor peptides (< {}); top-score rescue candidate: {} proteins / {} anchor peptides (d/t at cut {:.2})",
                round, confident.len(), cerr.len(), MIN_CALIB_ANCHORS, rescued.len(), rcerr.len(), q_last
            );
                if rescue
                    .as_ref()
                    .is_none_or(|(_, _, ra, _, _)| rap.len() > ra.len())
                {
                    rescue = Some((round, rescued, rap, rcerr, p));
                }
            }
            anchor_pos = ap;
            // Recalibrate mass shift + Gaussian-core sigma on the confident peptides.
            if cerr.len() >= MIN_CALIB_ANCHORS {
                shift = median(&mut cerr.clone());
                sigma = clipped_sigma(cerr.iter().map(|&e| e - shift)).max(0.1);
            }
            last_nt = confident.len();
            last_p = p;
            mass_confident = confident.clone();
            log::info!(
            "mass-anchor round {}: tol={:.2} ppm p={:.3} -> {} confident target proteins, {} anchor peptides (shift={:.3} sigma={:.3})",
            round, tol, p, confident.len(), anchor_pos.len(), shift, sigma
        );
            let is_better = best_round.as_ref().is_none_or(|(bn, ..)| last_nt > *bn);
            if is_better {
                best_round = Some((
                    last_nt,
                    shift,
                    sigma,
                    anchor_pos.clone(),
                    last_p,
                    mass_confident.clone(),
                ));
            }
            if confident.is_empty() {
                break;
            }
        }
        if let Some((bn, bshift, bsigma, banchor, bp, bconf)) = best_round {
            last_nt = bn;
            shift = bshift;
            sigma = bsigma;
            anchor_pos = banchor;
            last_p = bp;
            mass_confident = bconf;
        }
        if anchor_pos.len() < MIN_CALIB_ANCHORS {
            if let Some((rr, rconf, rap, rcerr, rp)) = rescue.take() {
                if rap.len() >= MIN_CALIB_ANCHORS {
                    shift = median(&mut rcerr.clone());
                    sigma = clipped_sigma(rcerr.iter().map(|&e| e - shift)).max(0.1);
                    log::info!(
                    "mass-anchor bootstrap starved ({} anchor peptides < {}): using round {} top-score rescue, {} proteins / {} anchor peptides, mass shift={:.3} ppm sigma={:.3} ppm",
                    anchor_pos.len(), MIN_CALIB_ANCHORS, rr, rconf.len(), rap.len(), shift, sigma
                );
                    last_nt = rconf.len();
                    mass_confident = rconf;
                    anchor_pos = rap;
                    last_p = rp;
                    rescued_bootstrap = true;
                }
            }
        }
        anchor_pos.sort_unstable();
        anchor_pos.dedup();
        log::info!(
        "mass-anchor bootstrap: {} confident target proteins, {} anchor peptides, p={:.3}, mass shift={:.3} ppm sigma={:.3} ppm (best-of-rounds)",
        last_nt, anchor_pos.len(), last_p, shift, sigma
    );
        MassFit {
            shift,
            sigma,
            anchor_pos,
            confident: mass_confident,
            rescued: rescued_bootstrap,
        }
    }

    /// RT calibration on the anchors, or on the broad label-free evidence.
    fn calibrate_rt(&self, mass: &MassFit, broad_rt_bootstrap: bool) -> Option<RtFit> {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            cfg,
            has_iso,
            ..
        } = self;
        // Experimental broad evidence ignores target/decoy and protein labels. The
        // mass bootstrap is unchanged; only its shift/gate defines this larger pool.
        let broad = if broad_rt_bootstrap {
            let broad_gate = cfg.mass_anchor_ppm.min((3.0 * mass.sigma).max(1.0));
            let broad_evidence: Vec<_> = reduced
                .iter()
                .enumerate()
                .filter_map(|(pos, &i)| {
                    let p = &pfms[i];
                    let f = &matrix.features[p.feature_idx as usize];
                    crate::broad_rt::observation(
                        pos,
                        p,
                        f,
                        &db.peptides[p.peptide_idx as usize],
                        abstract_rt[pos],
                        mass.shift,
                        broad_gate,
                        has_iso,
                    )
                })
                .collect();
            let result = crate::broad_rt::fit(&broad_evidence);
            drop(broad_evidence);
            result
        } else {
            None
        };
        let frozen = broad.is_some();
        let (cal, clean) = if let Some(b) = broad {
            (b.calibration, b.clean)
        } else {
            if mass.anchor_pos.is_empty() {
                return None;
            }
            // 6. RANSAC RT calibration on the (abstract, observed) pairs of the anchors.
            let pair_positions: Vec<usize> = if broad_rt_bootstrap {
                mass.anchor_pos
                    .iter()
                    .copied()
                    .filter(|&pos| abstract_rt[pos].is_some())
                    .collect()
            } else {
                Vec::new()
            };
            let pair_source = if broad_rt_bootstrap {
                &pair_positions
            } else {
                &mass.anchor_pos
            };
            let pairs: Vec<(f64, f64)> = pair_source
                .iter()
                .filter_map(|&pos| {
                    abstract_rt[pos].map(|a| {
                        (
                            a,
                            matrix.features[pfms[reduced[pos]].feature_idx as usize].rt,
                        )
                    })
                })
                .collect();
            if pairs.len() < 50 {
                return None;
            }
            let (mut cal, mut inl) =
                Calibration::fit_ransac_seeded(&pairs, 2.5, 4000, cfg.effective_rt_seed());
            for thresh in [1.0_f64, 0.5, 0.3] {
                let sub: Vec<(f64, f64)> = inl.iter().map(|&k| pairs[k]).collect();
                if sub.len() < 50 {
                    break;
                }
                let (c, si) =
                    Calibration::fit_ransac_seeded(&sub, thresh, 4000, cfg.effective_rt_seed());
                if si.len() < 50 {
                    break;
                }
                inl = si.iter().map(|&j| inl[j]).collect();
                cal = c;
            }
            // keep only the RANSAC-inlier anchors (cleanest)
            let clean: Vec<usize> = inl
                .iter()
                .map(|&k| {
                    if broad_rt_bootstrap {
                        pair_positions[k]
                    } else {
                        // Preserve V3 bookkeeping as well as its ranking on the first path.
                        mass.anchor_pos[k.min(mass.anchor_pos.len() - 1)]
                    }
                })
                .collect();
            let mut resid: Vec<f64> = inl
                .iter()
                .map(|&k| (pairs[k].1 - cal.apply(pairs[k].0)).abs())
                .collect();
            let med = if resid.is_empty() {
                f64::NAN
            } else {
                median(&mut resid)
            };
            log::info!(
                "mass-anchor RT calibration: {} RANSAC inliers, median |residual| = {:.2} min",
                clean.len(),
                med
            );

            (cal, clean)
        };

        Some(RtFit { cal, clean, frozen })
    }

    /// Target proteins whose peptides seed the first RT-sigma estimate.
    fn stage_one_proteins(&self, mut mass: MassFit, clean: &[usize]) -> HashSet<String> {
        let &Self {
            reduced, pfms, db, ..
        } = self;
        // A rescued (top-score, q-unconstrained) bootstrap set is contaminated by
        // construction. That is fine for the median / RANSAC calibrators above, but
        // NOT for `rt_sigma`, which reads the RT spread of the confident proteins'
        // peptides: the random proteins contribute the population spread and the
        // estimate inflates (1.60 min vs 0.21 from a clean set on the same run), the
        // deviation stage under-gates and collapses. Keep only the rescued proteins
        // that own at least one RANSAC-inlier anchor — the RT-consistent ones.
        if mass.rescued && !clean.is_empty() {
            let inlier_accs: HashSet<&str> = clean
                .iter()
                .flat_map(|&pos| {
                    db.peptides[pfms[reduced[pos]].peptide_idx as usize]
                        .proteins
                        .iter()
                        .map(|p| p.as_ref())
                })
                .collect();
            let before = mass.confident.len();
            mass.confident.retain(|(_, acc)| inlier_accs.contains(acc));
            log::info!(
            "mass-anchor rescue: {} of {} rescued proteins own an RT-inlier anchor; using those as the stage-1 confident set",
            mass.confident.len(), before
        );
        }
        mass.confident
            .iter()
            .filter(|(d, _)| !d)
            .map(|(_, a)| a.to_string())
            .collect()
    }

    /// Observed minus predicted RT of one match (minutes).
    fn rt_diff(&self, cal: &Calibration, pos: usize) -> Option<f64> {
        let &Self {
            reduced,
            pfms,
            matrix,
            abstract_rt,
            ..
        } = self;

        abstract_rt[pos]
            .map(|a| matrix.features[pfms[reduced[pos]].feature_idx as usize].rt - cal.apply(a))
    }

    /// Observed RT used for calibration. Joint matrices pick the matching run's RT.
    fn observed_rt(&self, cal: &Calibration, pos: usize, w: Window) -> Option<f64> {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            ..
        } = self;
        let p = &pfms[reduced[pos]];
        if let Some(groups) = &matrix.joint_evidence {
            let predicted = cal.apply(abstract_rt[pos]?);
            crate::joint::calibration_rt(
                &groups[p.feature_idx as usize],
                db.peptides[p.peptide_idx as usize].mass,
                predicted,
                w.shift,
                w.gate,
            )
        } else {
            Some(matrix.features[p.feature_idx as usize].rt)
        }
    }

    /// RT accuracy (minutes) from the best RT residual of each confident peptide,
    /// clamped to 0.3-3.5 and then adjusted by `scale`.
    fn rt_sigma(
        &self,
        cal: &Calibration,
        confident: &HashSet<String>,
        w: Window,
        scale: SigmaScale,
    ) -> f64 {
        let &Self {
            matrix,
            db,
            abstract_rt,
            ref pep_pfms,
            ..
        } = self;
        let mut rr: Vec<f64> = Vec::new(); // best rt_diff per peptide (uno legacy)
                                           // Sorted key order, not `&pep_pfms` directly: HashMap iteration is
                                           // process-random, and while the resulting SET of residuals is the same
                                           // either way, the reducers below are float reductions whose result
                                           // depends on the order they see. Deterministic here, and `clipped_sigma`
                                           // sorts defensively as well.
        let mut pep_keys: Vec<usize> = pep_pfms.keys().copied().collect();
        pep_keys.sort_unstable();
        for pi in pep_keys {
            let pfm_list = &pep_pfms[&pi];
            let pep = &db.peptides[pi];
            if pep.decoy
                || !pep
                    .proteins
                    .iter()
                    .any(|pr| confident.contains(pr.as_ref()))
            {
                continue;
            }
            let mut best_rd: Option<f64> = None;
            for &(err, pos) in pfm_list {
                if matrix.joint_evidence.is_none() && (err - w.shift).abs() > w.gate {
                    continue;
                }
                let rd = if matrix.joint_evidence.is_some() {
                    self.observed_rt(cal, pos, w)
                        .zip(abstract_rt[pos])
                        .map(|(rt, a)| rt - cal.apply(a))
                } else {
                    self.rt_diff(cal, pos)
                };
                if let Some(rd) = rd {
                    if best_rd.is_none_or(|b: f64| rd.abs() < b.abs()) {
                        best_rd = Some(rd);
                    }
                }
            }
            if let Some(rd) = best_rd {
                rr.push(rd);
            }
        }
        // A Gaussian+baseline fit of the peak (ms1searchpy's `calibrate_RT_gaus`) was
        // tried here and is worse: its tight gate suits DeepLC's ~1 min accuracy and
        // rejects real peptides under uno's CNN. The clipped whole-spread is used.
        // A rescued bootstrap set is contaminated by construction, and clipped_sigma
        // is biased up by a flat background it cannot clip away (timsTOF Ultra 2,
        // seed 7: clipped 1.02 min on the rescued 20 proteins vs 0.50 on a healthy
        // seed's 28, while the Gaussian-core peak reads 0.38 on both; with 1.02 the
        // deviation stage finds nothing). Read the peak instead on that path only.
        if w.rescued {
            return gaussian_core_sigma(rr.into_iter(), 15.0)
                .clamp(0.3, 3.5)
                .max(scale.floor)
                * scale.mult;
        }
        clipped_sigma(rr.into_iter())
            .clamp(0.3, 3.5)
            .max(scale.floor)
            * scale.mult
    }

    /// One deviation pass (given a calibration + rt_sig): per peptide, ANY-FEATURE
    /// match by MINIMUM COMBINED deviation dev = mass_z^2 + (rt_diff/rt_sig)^2 (finds
    /// the real feature, tight in BOTH dims; rejects coincidences tight in one). Scan
    /// the cutoff, protein binomial, target/decoy FDR. Returns the best result and
    /// the confident (q<=1%) target accessions (for two-stage recalibration).
    fn deviation(&self, cal: &Calibration, rt_sig: f64, w: Window, retain_zero: bool) -> Deviation {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            ref pep_pfms,
            ref theo,
            decoy_theo_sum,
            ..
        } = self;
        let mut pep_dev: HashMap<usize, (bool, f64, usize)> = HashMap::new();
        // Per-peptide min-combined-deviation match over all its PFMs. Independent per
        // peptide -> parallel map, deterministic collect (results reinserted into the
        // maps; key order is irrelevant to correctness).
        let per_pep: Vec<(usize, (bool, f64, usize))> = pep_pfms
            .par_iter()
            .filter_map(|(&pi, pfm_list)| {
                let decoy = db.peptides[pi].decoy;
                let mut best: Option<(f64, usize)> = None;
                // Every PFM of a peptide shares the same abstract (predicted) RT, so the
                // calibration interpolation is identical across the list -- compute it
                // ONCE per peptide instead of per PFM (17M `cal.apply` -> ~1.1M).
                let pred = pfm_list
                    .first()
                    .and_then(|&(_, pos)| abstract_rt[pos])
                    .map(|a| cal.apply(a));
                for &(err, pos) in pfm_list {
                    let mz = (err - w.shift) / w.sigma;
                    if matrix.joint_evidence.is_none() && mz.abs() > w.gate / w.sigma {
                        continue;
                    }
                    if let Some(pr) = pred {
                        let rd = matrix.features[pfms[reduced[pos]].feature_idx as usize].rt - pr;
                        let dev = if let Some(groups) = &matrix.joint_evidence {
                            let Some(d) = crate::joint::best_deviation(
                                &groups[pfms[reduced[pos]].feature_idx as usize],
                                db.peptides[pi].mass,
                                pr,
                                w.shift,
                                w.sigma,
                                rt_sig,
                                w.gate,
                            ) else {
                                continue;
                            };
                            d
                        } else {
                            mz * mz + (rd / rt_sig).powi(2)
                        };
                        if best.is_none_or(|(b, _)| dev < b) {
                            best = Some((dev, pos));
                        }
                    }
                }
                best.map(|(dev, pos)| (pi, (decoy, dev, pos)))
            })
            .collect();
        pep_dev.extend(per_pep);
        let mut best_proteins: Vec<ProteinId> = Vec::new();
        let mut best_n = 0usize;
        let mut best_cut = 0.0f64;
        // Deviation-cut sweep extent. The sweep is a `par_iter` over cuts; the best
        // cut sits near ~6, and the high-dev tail cuts (>8) are BOTH the most expensive
        // tasks (they admit ~all peptides, so their build + greedy dominate the sweep
        // makespan) AND actively harmful: the raw best-cut-by-target-count selection
        // over-fits to a loose, decoy-heavy high cut. Capping at 8 drops them.
        // Measured: run10 BYTE-IDENTICAL to the old 25.0 cap (its best cut was <=8);
        // deephela 1954 -> 2044 honest @1% (+4.6%, the loose cut regularized away) with
        // the per-stage sweep roughly halved (~189s -> ~97s across 4 stages). Both
        // deterministic.
        const CUT_MAX: f64 = 8.0;
        let cut_grid: Vec<f64> = (2..)
            .map(|i| i as f64 * 0.5)
            .take_while(|&c| c <= CUT_MAX)
            .collect();
        // Each deviation cut is an INDEPENDENT protein-inference pass: build the
        // matched-peptide sets at that cut, then run the greedy competition. This is
        // the dominant cost (a ~30-way greedy sweep). Fan the cuts across cores; the
        // `collect` preserves cut_grid order, so the downstream best-cut pick and the
        // ensemble accumulation stay byte-identical to the old serial loop.
        let _sweep_t0 = std::time::Instant::now();
        let mut per_cut: Vec<(f64, usize, Vec<ProteinId>)> = cut_grid
            .par_iter()
            .map(|&cut| {
                // Matched peptides at this deviation cut -> protein -> peptide set.
                // GREEDY PARSIMONY (ms1searchpy final_iteration): assign each peptide
                // to one protein and pair-delete target/decoy.
                let mut observed: rustc_hash::FxHashMap<
                    (bool, &str),
                    rustc_hash::FxHashSet<usize>,
                > = rustc_hash::FxHashMap::default();
                // Peptide -> ALL MS1 features it matched at this cut (feature-level
                // competition: a peptide survives until every one of its peaks is
                // claimed, not just its single best PFM).
                let mut pep_feat: rustc_hash::FxHashMap<usize, Vec<usize>> =
                    rustc_hash::FxHashMap::default();
                for (&pi, &(decoy, dev, pos)) in &pep_dev {
                    if dev <= cut {
                        // Keeping every feature of a peptide HURT honest depth: the
                        // single best PFM acts as a useful selectivity filter.
                        pep_feat.insert(pi, vec![pfms[reduced[pos]].feature_idx as usize]);
                        for prot in &db.peptides[pi].proteins {
                            observed
                                .entry((decoy, prot.as_ref()))
                                .or_default()
                                .insert(pi);
                        }
                    }
                }
                // ms1searchpy-style feature-level competition + dynamic background rate.
                let scored = crate::protein::score_proteins_feature_compete(
                    observed,
                    &pep_feat,
                    theo,
                    decoy_theo_sum,
                    0.01,
                    |pi| self.rt_diff(cal, pep_dev[&pi].2).unwrap_or(0.0).abs(),
                );
                let nt = scored
                    .iter()
                    .filter(|p| !p.decoy && p.q_value <= 0.01)
                    .count();
                (cut, nt, scored)
            })
            .collect();
        log::info!(
            "run_deviation cut-sweep: {} cuts (max {:.0}) in {:.2}s",
            cut_grid.len(),
            CUT_MAX,
            _sweep_t0.elapsed().as_secs_f64()
        );
        // Deterministic serial reduction over the ordered per-cut results: pick the
        // FIRST (smallest) cut achieving the max target count.
        let best_idx =
            select_deviation_cut(per_cut.iter().map(|cut| cut.2.as_slice()), retain_zero);
        if let Some(i) = best_idx {
            let (cut, nt) = (per_cut[i].0, per_cut[i].1);
            best_n = nt;
            best_cut = cut;
            if nt == 0 {
                let training = per_cut[i]
                    .2
                    .iter()
                    .filter(|p| !p.decoy && p.q_value <= 0.25)
                    .count();
                log::info!("run_deviation: no 1% discoveries; retaining cut {:.1} with {} training targets at q<=25%", cut, training);
            }
            best_proteins = std::mem::take(&mut per_cut[i].2);
        }
        let conf: HashSet<String> = best_proteins
            .iter()
            .filter(|pp| !pp.decoy && pp.q_value <= 0.01)
            .map(|pp| pp.accession.clone())
            .collect();
        Deviation {
            n: best_n,
            cut: best_cut,
            proteins: best_proteins,
            confident: conf,
        }
    }

    /// (predicted, observed) RT of each confident peptide's best match, sorted.
    fn calibration_pairs(
        &self,
        conf: &HashSet<String>,
        cal: &Calibration,
        w: Window,
    ) -> Vec<(f64, f64)> {
        let &Self {
            matrix,
            db,
            abstract_rt,
            ref pep_pfms,
            ..
        } = self;
        let mut cp: Vec<(f64, f64)> = Vec::new();
        for (&pi, pfm_list) in pep_pfms {
            let pep = &db.peptides[pi];
            if pep.decoy || !pep.proteins.iter().any(|pr| conf.contains(pr.as_ref())) {
                continue;
            }
            let mut best: Option<(f64, usize, f64)> = None;
            for &(err, pos) in pfm_list {
                if matrix.joint_evidence.is_none() && (err - w.shift).abs() > w.gate {
                    continue;
                }
                if let (Some(observed), Some(a)) = (self.observed_rt(cal, pos, w), abstract_rt[pos])
                {
                    let rd = observed - cal.apply(a);
                    if best.is_none_or(|(b, _, _)| rd.abs() < b.abs()) {
                        best = Some((rd, pos, observed));
                    }
                }
            }
            if let Some((_, pos, observed)) = best {
                if let Some(a) = abstract_rt[pos] {
                    cp.push((a, observed));
                }
            }
        }
        cp.sort_by(|a, b| {
            a.0.partial_cmp(&b.0)
                .unwrap()
                .then(a.1.partial_cmp(&b.1).unwrap())
        });
        cp
    }

    /// Stage 1 + the iterative multi-stage RT calibration (ms1searchpy drives the
    /// random-match rate p 0.68->0.30->0.28->0.12 across stages; uno used to do ONE
    /// recalibration and stop at p~0.23-0.44). Each stage recalibrates RT on the
    /// CURRENT confident set, tightens rt_sig, and re-searches; the confident set
    /// purifies each round so the gate tightens and p falls. Deterministic:
    /// cal_pairs are total-ordered before the fit. Keeps the best-scoring stage.
    /// `seed` holds extra proteins for the stage-2 confident set, empty on the normal path.
    ///
    /// Mass stays at the bootstrap calibration in every stage. Re-estimating it per stage
    /// was measured negative (sigma 0.63 -> 0.91 ppm, looser than the bootstrap's
    /// tightest round; CNN 904 -> 705, DeepLC 723 -> 687).
    fn stages(
        &self,
        rt: &RtFit,
        w: Window,
        first: &HashSet<String>,
        scale: SigmaScale,
        seed: &HashSet<String>,
        retain_zero: bool,
    ) -> StageRun {
        const RT_STAGES: usize = 4;
        let sigma = self.rt_sigma(&rt.cal, first, w, scale);
        let one = self.deviation(&rt.cal, sigma, w, retain_zero);
        let mut confident: HashSet<String> = one.confident.union(seed).cloned().collect();
        let mut cal = rt.cal.clone();
        let mut best = StageRun {
            n: one.n,
            cut: one.cut,
            soft: soft_depth(&one.proteins),
            proteins: one.proteins,
            cal: cal.clone(),
            scale,
        };
        for stage in 2..=RT_STAGES {
            let pairs = self.calibration_pairs(&confident, &cal, w);
            if pairs.len() < 100 {
                break;
            }
            let next = crate::broad_rt::stage_map(rt.frozen.then_some(&rt.cal), || {
                Calibration::fit_robust(&pairs, 60, 200)
            });
            let sigma = self.rt_sigma(&next, &confident, w, scale);
            let found = self.deviation(&next, sigma, w, retain_zero);
            log::info!("mass-anchor stage {}: {} confident (rt_sig {:.2}, mass {:.2}+/-{:.2}ppm gate {:.2}, {} conf-peptides)",
                stage, found.n, sigma, w.shift, w.sigma, w.gate, pairs.len());
            if found.n > best.n {
                best = StageRun {
                    n: found.n,
                    cut: found.cut,
                    soft: soft_depth(&found.proteins),
                    proteins: found.proteins,
                    cal: next.clone(),
                    scale,
                };
            }
            if found.confident.len() <= confident.len() {
                break;
            }
            cal = next;
            confident = found.confident;
        }
        best
    }

    /// Candidate calibration runs (see the candidate-selection note above): the
    /// estimated sigma and 1.5x it, plus the seeded low-input retries when stage 1
    /// collapses. The ML stage runs on EVERY candidate; the final list decides.
    ///
    /// Calibration-candidate selection (shipped 2026-09-04). The stage loop and the ML
    /// stage pick winners by the count of proteins at q<=1%, a step function on short
    /// lists (one decoy needs 100 targets above it), so at low input two near-identical
    /// runs can land at 187 and 866 proteins. The unchanged pipeline therefore runs at
    /// two RT sigmas (x1.0 and x1.5) and the candidate whose FINAL list has the larger
    /// soft depth, sum over targets of clamp(1 - q/0.05, 0, 1), wins. Validated on the
    /// 14-file PXD066701 input series + 6 primary files: 1 ng rep4 187 -> 768, 1 ng rep2
    /// 688 -> 925 at 1% entrapment FDR, 16 of 20 files byte-identical, wall time +50-80%.
    fn candidates(
        &self,
        rt: &RtFit,
        w: Window,
        first: &HashSet<String>,
        retain_zero: bool,
    ) -> Vec<StageRun> {
        let none: HashSet<String> = HashSet::new();
        let mut scales = vec![1.0, 1.5];
        // Make the grid symmetric in log-sigma, but ONLY when the anchor set that
        // `rt_sigma` is fitted on is too small to trust. rt_sigma is a clipped_sigma
        // over the mass-anchor confident proteins; from a handful of them a few RT
        // outliers OVER-estimate it, and an over-wide gate admits enough random matches
        // to collapse the run to zero. With only 1.0x/1.5x there is no way back — every
        // candidate is at least as wide as the bad estimate. Measured on timsTOF Ultra 2
        // (17.9k features, anchor set 18 proteins, auto rt_sig 1.51): forced rt_sig
        // 1.5 -> 0 proteins, 1.2 -> 226, 0.9 -> 243, 0.6 -> 155; 2 of 12 Bruker runs
        // collapsed this way and the tightening candidate recovers all of them.
        // Gated because the extra candidate is not free above the threshold: Orbitrap
        // anchors 76+ proteins, rt_sigma is well determined, and letting x0.67 compete
        // there is ~35% more scoring time for a wash on honest entrapment depth
        // (09734 946->975, 09746 876->889, but 09778 1202->1165; run10/09950/deephela/
        // faims unchanged) — it can win on uno's own decoy count while LOSING honest
        // depth. 40 sits between the two regimes (Bruker 14-18, Orbitrap 76+).
        if first.len() < 40 {
            scales.push(1.0 / 1.5);
        }
        let mut runs: Vec<StageRun> = Vec::new();
        for mult in scales {
            let r = self.stages(
                rt,
                w,
                first,
                SigmaScale { floor: 0.0, mult },
                &none,
                retain_zero,
            );
            log::info!(
                "mass-anchor candidate (sigma x{:.1}): {} confident, soft depth {:.1}",
                mult,
                r.n,
                r.soft
            );
            runs.push(r);
        }
        // Low-input collapse (PXD066701 200 pg / 1 ng files, 2026-09-04): when stage 1
        // finds almost nothing at q<=1%, the stage loop has no confident set to
        // recalibrate on and the run exits EMPTY although the mass-anchor bootstrap
        // had a usable (small) confident set and a good RANSAC RT fit. Retry with the
        // bootstrap proteins seeding stage 2, once at the estimated sigma (which is
        // unreliable from <25 proteins) and once floored at 1.0 min. Only fires when
        // stage 1 collapses; every other run is unchanged.
        let base_n = runs.iter().map(|r| r.n).max().unwrap_or(0);
        if base_n < 20 && !first.is_empty() {
            for floor in [0.0, 1.0] {
                let r = self.stages(
                    rt,
                    w,
                    first,
                    SigmaScale { floor, mult: 1.0 },
                    first,
                    retain_zero,
                );
                log::info!(
                    "mass-anchor stage 1 collapsed ({} confident); retry seeded from {} bootstrap proteins, RT sigma floor {:.1}: {} confident (soft {:.1})",
                    base_n, first.len(), floor, r.n, r.soft
                );
                runs.push(r);
            }
        }
        runs
    }

    /// Classifier rescoring of one candidate. `None` when it is off or has too few
    /// proteins to learn from.
    fn rescore(&self, run: &StageRun, w: Window) -> Option<FinalizedCandidate> {
        let &Self { db, cfg, .. } = self;
        let cal = &run.cal;
        // ms1searchpy's semi-supervised positive set is peptides of 25%-FDR proteins
        // (top_25_targets), NOT 1% -- a loose gate gives far more positive training
        // signal. (Validated: 25%-label ML peptide-filter -> 899->1073 honest @1%.)
        let conf: HashSet<String> = run
            .proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.25)
            .map(|p| p.accession.clone())
            .collect();
        if !cfg.ml_rescore || conf.len() < 20 {
            return None;
        }
        let rt_sig = self.rt_sigma(cal, &conf, w, run.scale).max(0.5);
        let (items, peptides) = self.shortlist(cal, w, rt_sig);
        let im = self.im_differences(&items);
        let stats = self.group_stats(&items, cal, w, rt_sig);
        let feats: Vec<Vec<f32>> = items
            .iter()
            .map(|&(pi, _, pos, _)| self.ml_features(pos, pi, cal, w, rt_sig, im.as_ref(), &stats))
            .collect();
        // CV folds are PEPTIDE-disjoint (same peptide -> same fold): a peptide's
        // PFMs must never split across train/test or the model memorizes it.
        let folds: Vec<usize> = items
            .iter()
            .map(|&(pi, _, _, _)| fold_of(pi, cfg.n_folds, cfg.effective_cv_seed()))
            .collect();
        // SEMI-SUPERVISED labels (ms1searchpy's honesty mechanism): positives =
        // peptides of confident target proteins; negatives = dim target peptides;
        // DECOYS ARE EXCLUDED FROM TRAINING (label None) and held out purely to
        // estimate FDR. Training target-vs-decoy (the old scheme) leaks: real-but-
        // absent proteins look like targets in quality features, so the model
        // promotes them -> inflated FDR. Learning "what real IDs look like" from
        // confident-vs-dim targets keeps decoys a pristine null.
        let train_label: Vec<Option<f64>> = items
            .iter()
            .map(|&(pi, decoy, _, _)| {
                if decoy {
                    None
                } else if db.peptides[pi]
                    .proteins
                    .iter()
                    .any(|pr| conf.contains(pr.as_ref()))
                {
                    Some(1.0)
                } else {
                    Some(0.0)
                }
            })
            .collect();
        // Nonlinear CV-gbdt (ms1searchpy uses LightGBM): the composition + group
        // consistency features interact nonlinearly, which a linear LDA cannot
        // capture (it collapsed to ~0 separation). Predicts ALL rows incl. the
        // held-out decoys for the FDR step.
        let ml = cv_train_predict_lgbm(&feats, &folds, &train_label, cfg);
        // Only needed to fit the classifier: one Vec<f32> per candidate peptide.
        drop(feats);
        log_ml_diagnostics(&items, &train_label, &ml);
        let (proteins, diagnostic) = self.protein_ensemble(&items, &ml, cal, w, rt_sig, run.n);
        let n_confident = proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.01)
            .count();
        // VALIDATED (2026-07-07, human+yeast entrapment, PXD015669 QEHF1_09744_JB
        // native biosaur2 features): 223 real/4 yeast (deviation) -> 251 real/1
        // yeast (this ensemble) -- deeper AND more honest, not just deeper. The
        // `ml_n > best_n` check is itself a safe no-regression guard (only swaps
        // in a strictly deeper result).
        // If a feature file lacks the quality columns (isoerror/isoerror2 etc.)
        // the gbdt has no real signal over decoys (dim_mean ~= DECOY_mean) and
        // this correctly no-ops.
        Some(FinalizedCandidate {
            proteins,
            n_confident,
            peptides,
            diagnostic,
            ml_selected: true,
        })
    }

    /// One PFM per peptide: the MIN combined-deviation (mass_z^2 + rt_z^2) mono
    /// feature under the winning calibration. Scoring every PFM and taking the
    /// per-peptide MAX inflates random peptides (max-of-many); ms1searchpy
    /// applies the ML to mass+RT-gated PFMs, so we gate to the best one here.
    #[allow(clippy::type_complexity)]
    fn shortlist(
        &self,
        cal: &Calibration,
        w: Window,
        rt_sig: f64,
    ) -> (Vec<Item>, Vec<(u32, u32, bool)>) {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            ref pep_pfms,
            ..
        } = self;
        let mut pep_best: HashMap<usize, (bool, usize, f64)> = HashMap::new();
        for (&pi, pfm_list) in pep_pfms {
            let decoy = db.peptides[pi].decoy;
            let mut best: Option<(f64, usize)> = None;
            let predicted_rt = pfm_list
                .first()
                .and_then(|&(_, pos)| abstract_rt[pos])
                .map(|a| cal.apply(a));
            for &(err, pos) in pfm_list {
                let mz = (err - w.shift) / w.sigma;
                if matrix.joint_evidence.is_none() && mz.abs() > w.gate / w.sigma {
                    continue;
                }
                if let Some(rd) = self.rt_diff(cal, pos) {
                    let dev = if let Some(groups) = &matrix.joint_evidence {
                        let Some(d) = crate::joint::best_deviation(
                            &groups[pfms[reduced[pos]].feature_idx as usize],
                            db.peptides[pi].mass,
                            predicted_rt.unwrap(),
                            w.shift,
                            w.sigma,
                            rt_sig,
                            w.gate,
                        ) else {
                            continue;
                        };
                        d
                    } else {
                        mz * mz + (rd / rt_sig).powi(2)
                    };
                    if best.is_none_or(|(b, _)| dev < b) {
                        best = Some((dev, pos));
                    }
                }
            }
            if let Some((dev, pos)) = best {
                pep_best.insert(pi, (decoy, pos, dev));
            }
        }
        // Carry this candidate's RT+mass-gated peptide→feature map with its
        // result. Publishing here would leak the last evaluated candidate's
        // evidence into the winner's grouping and quantification outputs.
        let mut peptides: Vec<(u32, u32, bool)> = pep_best
            .iter()
            .map(|(&pi, &(decoy, pos, _))| (pi as u32, pfms[reduced[pos]].feature_idx, decoy))
            .collect();
        peptides.sort_unstable();
        // Candidate set = mass+RT-gated peptides. The gate must be LOOSE: uno's CNN
        // RT is ~2 min MAE (only ~half of real peptides within 1 min), so a tight
        // dev gate drops exactly the loose-RT real peptides the ML is meant to
        // recover (ms1searchpy promotes these via quality/consistency features). A
        // tight gate pre-decides the answer; the held-out-decoy FDR controls the
        // looseness. Keep a generous ceiling and let the classifier rank.
        let mut items: Vec<Item> = pep_best
            .iter()
            .filter(|(_, &(_, _, dev))| dev <= 100.0)
            .map(|(&pi, &(d, pos, dev))| (pi, d, pos, dev))
            .collect();
        // `pep_best` is a std HashMap (randomized per-process iteration order),
        // so the collected row order is nondeterministic. LightGBM bagging picks
        // rows by index, so an unsorted order makes the trained model — and thus
        // the honest depth — vary run-to-run (observed 466..692 @1% for the SAME
        // config). Sort by peptide index to make the ML rescoring reproducible.
        items.sort_unstable_by_key(|&(pi, _, _, _)| pi);
        (items, peptides)
    }

    /// Observed minus predicted ion mobility by match position; `None` without a model
    /// or without mobility data.
    fn im_differences(&self, items: &[Item]) -> Option<HashMap<usize, f64>> {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            im_model,
            ..
        } = self;
        // IM is a soft feature only after the mass/RT shortlist is fixed.
        // It cannot reject candidates, change RT anchors, or rescue RT failures.
        let residuals = if matrix.joint_evidence.is_none()
            && items.iter().any(|&(_, _, pos, _)| {
                matrix.features[pfms[reduced[pos]].feature_idx as usize]
                    .im
                    .is_some_and(|v| v.is_finite() && v > 0.0)
            }) {
            im_model.map(|model| {
                let queries: Vec<(&str, u8, Option<f64>)> = items
                    .iter()
                    .map(|&(pi, _, pos, _)| {
                        let f = &matrix.features[pfms[reduced[pos]].feature_idx as usize];
                        (db.peptides[pi].sequence.as_ref(), f.charge, f.im)
                    })
                    .collect();
                crate::im::soft_residuals(model, &queries)
            })
        } else {
            None
        };
        residuals.map(|residuals| {
            items
                .iter()
                .zip(&residuals)
                .filter_map(|(&(_, _, pos, _), &r)| r.map(|r| (pos, r)))
                .collect()
        })
    }

    /// Per-peptide group consistency stats over ALL the peptide's PFM matches
    /// (ms1searchpy's id_count/charge_count/im_count + within-group |dev|
    /// normalization): a real peptide recurs across charges / scans with a
    /// CONSISTENT mass+RT; random coincidences do not. This multi-feature
    /// evidence is exactly what the single-best-PFM deviation score discards.
    fn group_stats(&self, items: &[Item], cal: &Calibration, w: Window, rt_sig: f64) -> GroupStats {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            ref pep_pfms,
            ..
        } = self;
        let med = |v: &mut Vec<f64>| -> f64 {
            if v.is_empty() {
                return 0.0;
            }
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v[v.len() / 2]
        };
        let mut m: GroupStats = HashMap::new();
        for &(pi, _, _, _) in items {
            if m.contains_key(&pi) {
                continue;
            }
            let (mut rtds, mut mzs) = (Vec::new(), Vec::new());
            let mut chs: HashSet<u8> = HashSet::new();
            let mut ims: HashSet<i64> = HashSet::new();
            if let Some(list) = pep_pfms.get(&pi) {
                for &(err, pos) in list {
                    let f = &matrix.features[pfms[reduced[pos]].feature_idx as usize];
                    if let Some(groups) = &matrix.joint_evidence {
                        let Some(pr) = abstract_rt[pos].map(|a| cal.apply(a)) else {
                            continue;
                        };
                        let Some(e) = crate::joint::best_match(
                            &groups[pfms[reduced[pos]].feature_idx as usize],
                            db.peptides[pi].mass,
                            pr,
                            w.shift,
                            w.sigma,
                            rt_sig,
                            w.gate,
                        ) else {
                            continue;
                        };
                        // Coherent matches only. Off-RT mass coincidences must
                        // not define this peptide's consistency statistics.
                        if e.deviation > 9.0 {
                            continue;
                        }
                        mzs.push(((e.mass_error - w.shift) / w.sigma).abs());
                        rtds.push(e.rt_error.abs());
                    } else {
                        mzs.push(((err - w.shift) / w.sigma).abs());
                        if let Some(rd) = self.rt_diff(cal, pos) {
                            rtds.push(rd.abs());
                        }
                    }
                    chs.insert(f.charge);
                    ims.insert((f.im.unwrap_or(0.0) * 100.0) as i64);
                }
            }
            let (rtd_sum, mz_sum): (f64, f64) = (rtds.iter().sum(), mzs.iter().sum());
            let count = mzs.len();
            m.insert(
                pi,
                (
                    med(&mut rtds),
                    rtd_sum,
                    med(&mut mzs),
                    mz_sum,
                    chs.len() as f32,
                    ims.len() as f32,
                    count,
                ),
            );
        }
        m
    }

    /// Feature set = uno's PFM features + amino-acid COMPOSITION (20) +
    /// proline-context dipeptides (DP/KP/RP) + the per-peptide group
    /// consistency features. This is what ms1searchpy's `-ml 1` LightGBM uses.
    #[allow(clippy::too_many_arguments)]
    fn ml_features(
        &self,
        pos: usize,
        pi: usize,
        cal: &Calibration,
        w: Window,
        rt_sig: f64,
        im: Option<&HashMap<usize, f64>>,
        group_stats: &GroupStats,
    ) -> Vec<f32> {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            cfg,
            ref pep_pfms,
            ..
        } = self;
        const AAS: &[u8] = b"GASPVTCLINDQKEMHFRYW";
        let mut v = featurize(
            &pfms[reduced[pos]],
            matrix,
            db,
            self.rt_diff(cal, pos),
            im.and_then(|m| m.get(&pos).copied()),
        );
        if let Some(im) = im {
            v.push(if im.contains_key(&pos) { 1.0 } else { 0.0 });
        }
        if !cfg.matrix_recurrence && matrix.n_samples() > 1 {
            v[5] = 0.0;
            v[10] = 0.0;
        }
        let seq = db.peptides[pfms[reduced[pos]].peptide_idx as usize]
            .sequence
            .as_bytes();
        let mut comp = [0f32; 20];
        let len = seq.len().max(1) as f32;
        for &b in seq {
            if let Some(i) = AAS.iter().position(|&a| a == b) {
                comp[i] += 1.0;
            }
        }
        for c in comp.iter() {
            v.push(*c / len);
        }
        let (mut dp, mut kp, mut rp) = (0f32, 0f32, 0f32);
        for w in seq.windows(2) {
            match w {
                b"DP" => dp += 1.0,
                b"KP" => kp += 1.0,
                b"RP" => rp += 1.0,
                _ => {}
            }
        }
        v.push(dp);
        v.push(kp);
        v.push(rp);
        let (rtd_med, rtd_sum, mz_med, mz_sum, n_ch, n_im, coherent_count) = group_stats
            .get(&pi)
            .copied()
            .unwrap_or((0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0));
        let id_count = if matrix.joint_evidence.is_some() {
            coherent_count
        } else {
            pep_pfms.get(&pi).map_or(1, |l| l.len())
        };
        let rtd_abs = self.rt_diff(cal, pos).map(|x| x.abs()).unwrap_or(0.0);
        let mz_abs = ((pfms[reduced[pos]].mass_error_ppm - w.shift) / w.sigma).abs();
        v.push((1.0 + id_count as f64).ln() as f32);
        v.push((rtd_abs - rtd_med) as f32);
        v.push((rtd_abs / (rtd_sum + 0.01)) as f32);
        v.push((mz_abs - mz_med) as f32);
        v.push((mz_abs / (mz_sum + 0.01)) as f32);
        v.push((1.0 + n_ch as f64).ln() as f32);
        v.push((1.0 + n_im as f64).ln() as f32);
        // biosaur2 discriminators (isotope-pattern fit error + peak width):
        // the real-vs-random signal absent from n_isotopes/n_scans. 0 when the
        // feature file lacks them (inert there).
        let f = &matrix.features[pfms[reduced[pos]].feature_idx as usize];
        v.push(f.isoerror.unwrap_or(0.0) as f32);
        v.push(f.isoerror.map(|x| x.abs()).unwrap_or(0.0) as f32);
        v.push(f.isoerror2.unwrap_or(0.0) as f32);
        v.push(f.rt_width.unwrap_or(0.0) as f32);
        if let Some(groups) = &matrix.joint_evidence {
            let group = &groups[pfms[reduced[pos]].feature_idx as usize];
            let pr = cal.apply(abstract_rt[pos].expect("joint candidate requires RT"));
            let e = crate::joint::evidence(
                group,
                db.peptides[pi].mass,
                pr,
                w.shift,
                w.sigma,
                rt_sig,
                w.gate,
            )
            .expect("selected joint candidate must have evidence");
            let f = &group[e.best].feature;
            // All original-quality columns come from ONE actual candidate
            // observation. Cross-run summaries are separate learned features.
            v[0] = e.mass_error.abs() as f32;
            v[1] = e.mass_error as f32;
            v[3] = e.rt_error.abs() as f32;
            v[4] = f.combined_score as f32;
            v[5] = if cfg.matrix_joint_agreement && cfg.matrix_recurrence {
                e.values[0]
            } else {
                0.0
            };
            v[7] = (1.0 + f.intensities[0]).log10() as f32;
            v[10] = if cfg.matrix_joint_agreement && cfg.matrix_recurrence {
                e.values[1]
            } else {
                0.0
            };
            v[12] = f.n_isotopes.unwrap_or(0.0).ln_1p() as f32;
            v[13] = f.n_scans.unwrap_or(0.0).ln_1p() as f32;
            v[14] = f.cosine_score.unwrap_or(0.0) as f32;
            v[15] = f.isotope_score.unwrap_or(0.0) as f32;
            v[16] = f.ppm_error.unwrap_or(0.0) as f32;
            v[17] = f.neutron_offset.unwrap_or(0.0) as f32;
            let base = 18 + matrix.matrix_evidence.as_ref().map_or(0, |_| 9);
            v[base + 24] = (e.rt_error.abs() - rtd_med) as f32;
            v[base + 25] = (e.rt_error.abs() / (rtd_sum + 0.01)) as f32;
            let mass_z = ((e.mass_error - w.shift) / w.sigma).abs();
            v[base + 26] = (mass_z - mz_med) as f32;
            v[base + 27] = (mass_z / (mz_sum + 0.01)) as f32;
            // Original shape values stay attached to the selected observation.
            let n = v.len();
            v[n - 4] = f.isoerror.unwrap_or(0.0) as f32;
            v[n - 3] = f.isoerror.unwrap_or(0.0).abs() as f32;
            v[n - 2] = f.isoerror2.unwrap_or(0.0) as f32;
            v[n - 1] = f.rt_width.unwrap_or(0.0) as f32;
            if cfg.matrix_joint_agreement {
                v.extend_from_slice(&e.values);
            } else {
                v.extend_from_slice(&[0.0; 14]);
            }
            if cfg.matrix_joint_cell_quality {
                let cells = matrix
                    .joint_cell_evidence
                    .as_ref()
                    .expect("joint cell quality requires long-bundle extraction summaries");
                // The same row summary is used for every target or decoy
                // peptide candidate; MBR does not create peptide observations.
                v.extend_from_slice(&crate::cell_evidence::select(
                    cells[pfms[reduced[pos]].feature_idx as usize],
                    cfg.matrix_joint_cell_counts,
                    cfg.matrix_joint_cell_q,
                ));
            }
        }
        v
    }

    /// Protein list averaged over cumulative inclusion bands of the ranked peptides.
    #[allow(clippy::type_complexity)]
    fn protein_ensemble(
        &self,
        items: &[Item],
        ml: &[f64],
        cal: &Calibration,
        w: Window,
        rt_sig: f64,
        deviation_n: usize,
    ) -> (Vec<ProteinId>, Option<Vec<DiagnosticRow>>) {
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            abstract_rt,
            cfg,
            ref pep_pfms,
            ref theo,
            decoy_theo_sum,
            ..
        } = self;
        // ms1searchpy `final_iteration` (main.py:140, 1965-2010): NOT a single
        // peptide-quality cutoff. Rank peptides by ML score (best first), then
        // sweep 10 CUMULATIVE inclusion thresholds (top 10%, 20%, ..., 100% of
        // ranked peptides == ms1searchpy's `mass_koef` 0..9 on `qpreds`), run the
        // full protein engine (feature competition + dynamic p) at each threshold,
        // and score every protein by the MEAN of its binomial score across the 10
        // passes (missing passes count as 0 -- consistency across thresholds is
        // rewarded).
        // DECISIVE (2026-06-29, uno-ml-protein-scoring memory): collapsing this to
        // a SINGLE cutoff (the old peptide-filter here) throws away most of the
        // lever -- an isolated Python test went 1073 (10-step ensemble) -> 632
        // (single cutoff) on the identical ranked peptide list. This is that missing
        // ensemble, ported to Rust.
        let pep_feat_ml: rustc_hash::FxHashMap<usize, Vec<usize>> = items
            .iter()
            .map(|&(pi, _, pos, _)| {
                let best_fi = pfms[reduced[pos]].feature_idx as usize;
                let mut features = vec![best_fi];
                if cfg.matrix_joint_alternative_groups {
                    if let Some(groups) = &matrix.joint_evidence {
                        let pr = cal.apply(abstract_rt[pos].expect("joint candidate requires RT"));
                        for &(_, other) in &pep_pfms[&pi] {
                            let fi = pfms[reduced[other]].feature_idx as usize;
                            if fi == best_fi {
                                continue;
                            }
                            if crate::joint::best_deviation(
                                &groups[fi],
                                db.peptides[pi].mass,
                                pr,
                                w.shift,
                                w.sigma,
                                rt_sig,
                                w.gate,
                            )
                            .is_some_and(|d| d <= 9.0)
                            {
                                features.push(fi);
                            }
                        }
                        features.sort_unstable();
                        features.dedup();
                    }
                }
                (pi, features)
            })
            .collect();
        let abs_rt_diff: rustc_hash::FxHashMap<usize, f64> = items
            .iter()
            .map(|&(pi, _, pos, _)| (pi, self.rt_diff(cal, pos).unwrap_or(0.0).abs()))
            .collect();
        // One row per peptide, ranked by ML score, best first.
        let mut rows: Vec<(f64, bool, usize)> = items
            .iter()
            .enumerate()
            .map(|(k, &(pi, decoy, _, _))| (ml[k], decoy, pi))
            .collect();
        rows.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(a.2.cmp(&b.2)));
        let n = rows.len();
        // Ensemble cutoff sweep. The binomial background `p` is a global decoy
        // fraction, so LOOSE steps (keep 90-100%) admit many decoys -> p high ->
        // real peptide-rich proteins barely beat chance (scores collapse ~2.5 at
        // the FDR margin). Restricting to TIGHTER steps lowers the averaged p.
        //
        // By default average only the 14 TIGHTEST of 40
        // inclusion bands (roughly the top 2.5-35% of ML-ranked peptides), dropping
        // the loose junk-heavy passes that inflate the random-match background p.
        // Validated 2026-07-20 on 2 large HeLa runs (run10 775->1218, deephela-240min
        // 1585->1752; neutral on a small run), dual-null calibrated (internal decoy
        // FDR and yeast-entrapment agree) and byte-deterministic. Takes uno from
        // behind ms1searchpy-DeepLC to a tie.
        //
        // NOTE: this band was SELECTED by maximizing yeast-entrapment depth on
        // run10 and deephela, which are development datasets from the same family
        // as the published benchmark. The manuscript discloses it as a tuned
        // default; do not present it as an independent result.
        let (bands, bands_used) = (cfg.ensemble_bands, cfg.ensemble_bands_used);
        let steps: Vec<usize> = (1..=bands_used)
            .map(|step| (n * step / bands).max(1).min(n))
            .collect();
        let diagnostic = cfg.diagnostic_peptides_path.as_ref().map(|_| {
            let rank_by: HashMap<usize, usize> = rows
                .iter()
                .enumerate()
                .map(|(i, &(_, _, pi))| (pi, i))
                .collect();
            let max_keep = steps.iter().copied().max().unwrap_or(0);
            items
                .iter()
                .enumerate()
                .map(|(i, &(pi, decoy, pos, dev))| {
                    let rank = rank_by[&pi];
                    (
                        pi,
                        pfms[reduced[pos]].feature_idx as usize,
                        decoy,
                        ml[i],
                        dev,
                        (rank + 1) as f64 / n as f64,
                        rank < max_keep,
                    )
                })
                .collect()
        });
        // The inclusion steps are INDEPENDENT protein-inference passes -> run them
        // in parallel (each the dominant per-pass greedy cost). Results collect in
        // `steps` order, and the `acc` accumulation is then done SERIALLY in that
        // same order, so the float sums stay bit-identical to the old serial loop.
        let per_step: Vec<Vec<ProteinId>> = steps
            .par_iter()
            .map(|&keep| {
                let mut observed: rustc_hash::FxHashMap<
                    (bool, &str),
                    rustc_hash::FxHashSet<usize>,
                > = rustc_hash::FxHashMap::default();
                for &(_, decoy, pi) in &rows[..keep] {
                    for prot in &db.peptides[pi].proteins {
                        observed
                            .entry((decoy, prot.as_ref()))
                            .or_default()
                            .insert(pi);
                    }
                }
                crate::protein::score_proteins_feature_compete(
                    observed,
                    &pep_feat_ml,
                    theo,
                    decoy_theo_sum,
                    0.01,
                    |pi| abs_rt_diff[&pi],
                )
            })
            .collect();
        let mut acc: HashMap<(bool, String), (f64, usize, usize, f64)> = HashMap::new();
        for scored in &per_step {
            for p in scored {
                let e = acc
                    .entry((p.decoy, p.accession.clone()))
                    .or_insert((0.0, 0, 0, 0.0));
                e.0 += p.binomial_score;
                if p.observed_peptides > e.1 {
                    (e.1, e.3) = (p.observed_peptides, p.mean_rt_diff);
                }
                e.2 = p.theoretical_peptides;
            }
        }
        // Average per-pass binomial score; pair-compete target/decoy; (d+1)/t FDR.
        let mut ensembled: Vec<ProteinId> = acc
            .into_iter()
            .map(|((decoy, accession), (s, obs, theo, rt))| ProteinId {
                accession,
                decoy,
                observed_peptides: obs,
                theoretical_peptides: theo,
                coverage: if theo > 0 {
                    obs as f64 / theo as f64
                } else {
                    0.0
                },
                binomial_score: s / bands_used as f64,
                mean_rt_diff: rt,
                mean_mass_z: 0.0,
                mean_pep_score: 0.0,
                q_value: 1.0,
            })
            .collect();
        ensembled.sort_by(|a, b| {
            b.binomial_score
                .partial_cmp(&a.binomial_score)
                .unwrap()
                .then_with(|| a.accession.cmp(&b.accession))
                .then(a.decoy.cmp(&b.decoy))
        });
        let score_by: HashMap<(bool, String), f64> = ensembled
            .iter()
            .map(|p| ((p.decoy, p.accession.clone()), p.binomial_score))
            .collect();
        ensembled.retain(|p| match score_by.get(&(!p.decoy, p.accession.clone())) {
            Some(&cs) => p.binomial_score > cs || (p.binomial_score == cs && !p.decoy),
            None => true,
        });
        let (mut t, mut d) = (0usize, 0usize);
        for p in ensembled.iter_mut() {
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
        for i in (0..ensembled.len()).rev() {
            run = run.min(ensembled[i].q_value);
            ensembled[i].q_value = run.min(1.0);
        }
        let ml_n = ensembled
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.01)
            .count();
        log::info!("mass-anchor ML qpred-ensemble: {} peptides ranked, {}-step cumulative sweep; {} confident proteins (vs {} deviation)",
            n, bands_used, ml_n, deviation_n);
        (ensembled, diagnostic)
    }

    /// Rescore every candidate, keep the ML list only where it is strictly deeper, and
    /// publish the best candidate's proteins with that same candidate's peptides.
    fn finalize(&self, runs: &[StageRun], w: Window, retain_zero: bool) -> Published {
        let mut finals = Vec::new();
        for (i, r) in runs.iter().enumerate() {
            let f = match self.rescore(r, w) {
                Some(result) if result.n_confident > r.n => result,
                // Preserve the deviation list and this same calibration's peptide
                // evidence when its ML rescore does not improve it.
                Some(result) => FinalizedCandidate {
                    ml_selected: false,
                    proteins: r.proteins.clone(),
                    n_confident: r.n,
                    ..result
                },
                None => FinalizedCandidate {
                    proteins: r.proteins.clone(),
                    n_confident: r.n,
                    peptides: Vec::new(),
                    diagnostic: None,
                    ml_selected: false,
                },
            };
            log::info!("mass-anchor candidate {} (floor {:.1}, sigma x{:.1}): final {} proteins at q<=1%, soft depth {:.1}", i, r.scale.floor, r.scale.mult, f.n_confident, soft_depth(&f.proteins));
            finals.push(f);
        }
        let (chosen, winner) = select_finalized_candidate(finals, retain_zero);
        log::info!(
            "mass-anchor: {} confident target proteins (q<=1%, min-deviation any-feature, dev_cut={:.0})",
            winner.n_confident, runs[chosen].cut
        );
        if let Some(path) = &self.cfg.diagnostic_peptides_path {
            self.write_diagnostic(path, winner.diagnostic, winner.ml_selected);
        }
        if let Some(path) = std::env::var_os("UNO_MATCH_CANDIDATES") {
            self.write_candidates(path.as_ref(), &runs[chosen], w);
        }
        (winner.proteins, winner.peptides)
    }

    /// Diagnostic, study branch only: every monoisotopic match inside the mass gate of the
    /// published calibration with a combined deviation of at most 100, `shortlist`'s limit.
    /// Reads the finished search and changes nothing in it.
    fn write_candidates(&self, path: &std::path::Path, run: &StageRun, w: Window) {
        use std::io::Write;
        let &Self {
            reduced,
            pfms,
            matrix,
            db,
            ref pep_pfms,
            ..
        } = self;
        assert!(
            matrix.joint_evidence.is_none(),
            "UNO_MATCH_CANDIDATES does not support joint evidence"
        );
        // The same 25% set and sigma as `rescore`.
        let conf: HashSet<String> = run
            .proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.25)
            .map(|p| p.accession.clone())
            .collect();
        let rt_sig = self.rt_sigma(&run.cal, &conf, w, run.scale).max(0.5);
        let mut rows: Vec<(u32, usize, f64, f64, f64)> = Vec::new();
        for (&pi, list) in pep_pfms {
            for &(err, pos) in list {
                let mz = (err - w.shift) / w.sigma;
                if mz.abs() > w.gate / w.sigma {
                    continue;
                }
                if let Some(rd) = self.rt_diff(&run.cal, pos) {
                    let dev = mz * mz + (rd / rt_sig).powi(2);
                    if dev <= 100.0 {
                        rows.push((pfms[reduced[pos]].feature_idx, pi, err - w.shift, rd, dev));
                    }
                }
            }
        }
        rows.sort_unstable_by_key(|r| (r.0, r.1));
        let mut out = std::io::BufWriter::new(
            std::fs::File::create(path).expect("cannot create match candidates"),
        );
        writeln!(
            out,
            "# rt_sigma {rt_sig} mass_sigma {} mass_gate {}",
            w.sigma, w.gate
        )
        .unwrap();
        writeln!(
            out,
            "feature\tcharge\tmass\trt\tpeptide\tdecoy\tproteins\tppm\trt_diff\tdeviation"
        )
        .unwrap();
        for (fi, pi, err, rd, dev) in &rows {
            let pep = &db.peptides[*pi];
            let f = &matrix.features[*fi as usize];
            writeln!(
                out,
                "{fi}\t{}\t{:.5}\t{:.4}\t{}\t{}\t{}\t{err:.3}\t{rd:.3}\t{dev:.4}",
                f.charge,
                f.mass,
                f.rt,
                pep.sequence,
                u8::from(pep.decoy),
                pep.proteins.join(";")
            )
            .unwrap();
        }
        out.flush().expect("cannot flush match candidates");
        log::info!(
            "match candidates: {} rows, rt_sigma {rt_sig:.3}",
            rows.len()
        );
    }

    fn write_diagnostic(&self, path: &str, rows: Option<Vec<DiagnosticRow>>, ml_selected: bool) {
        let &Self { matrix, db, .. } = self;
        use std::io::Write;
        let mut w = std::io::BufWriter::new(
            std::fs::File::create(path).expect("cannot create selected-peptide diagnostic"),
        );
        writeln!(w, "peptide\tdecoy\tproteins\tfeature_idx\tml\tdeviation\trank_fraction\tin_ensemble\tml_selected\tgroup_anchor_run\tgroup_anchor_observation").unwrap();
        for (pi, fi, decoy, ml, dev, rank, included) in rows.into_iter().flatten() {
            let pep = &db.peptides[pi];
            let prots = pep
                .proteins
                .iter()
                .map(|p| p.as_ref())
                .collect::<Vec<_>>()
                .join(";");
            let anchor = matrix.joint_evidence.as_ref().map(|g| &g[fi][0]);
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                pep.sequence,
                u8::from(decoy),
                prots,
                fi,
                ml,
                dev,
                rank,
                u8::from(included),
                u8::from(ml_selected),
                anchor.map(|o| o.run_id.to_string()).unwrap_or_default(),
                anchor
                    .map(|o| o.observation_id.to_string())
                    .unwrap_or_default()
            )
            .unwrap();
        }
        w.flush().expect("cannot flush selected-peptide diagnostic");
    }
}

/// Log how far the classifier separates confident, other and decoy peptides.
fn log_ml_diagnostics(items: &[Item], train_label: &[Option<f64>], ml: &[f64]) {
    let (mut ps, mut pn, mut ng, mut nn, mut ds, mut dn) =
        (0.0f64, 0usize, 0.0f64, 0usize, 0.0f64, 0usize);
    for (k, &(_, _, _, _)) in items.iter().enumerate() {
        match train_label[k] {
            Some(l) if l >= 0.5 => {
                ps += ml[k];
                pn += 1;
            }
            Some(_) => {
                ng += ml[k];
                nn += 1;
            }
            None => {
                ds += ml[k];
                dn += 1;
            }
        }
    }
    // Target-peptide depth at 1% peptide-level decoy-FDR (the number that
    // matters: how many target peptides outrank the decoys).
    let mut rk: Vec<(f64, bool)> = items
        .iter()
        .enumerate()
        .map(|(k, &(_, decoy, _, _))| (ml[k], decoy))
        .collect();
    rk.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    let (mut t, mut d, mut depth) = (0usize, 0usize, 0usize);
    for &(_, decoy) in &rk {
        if decoy {
            d += 1;
        } else {
            t += 1;
        }
        if t > 0 && (d as f64 / t as f64) <= 0.01 {
            depth = t;
        }
    }
    log::info!("ML diag: conf_mean={:.3} dim_mean={:.3} DECOY_mean={:.3} (conf={} dim={} decoy={}); target peptides @1% pep-FDR = {}",
                    ps / pn.max(1) as f64, ng / nn.max(1) as f64, ds / dn.max(1) as f64, pn, nn, dn, depth);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 400 proteins of 10 peptides with one decoy twin each. Peptides of the first 150
    /// targets are present (a 1% q-value needs over 100): mass error 0.5 +/- 0.3 ppm, RT = 1 + 0.2 x prediction
    /// +/- 0.05 min. One in five of the others matches at random mass error and RT.
    struct World {
        reduced: Vec<usize>,
        pfms: Vec<Pfm>,
        matrix: FeatureMatrix,
        db: PeptideDb,
        abstract_rt: Vec<Option<f64>>,
        cfg: ScoreConfig,
    }

    const PRESENT: usize = 150;

    fn world() -> World {
        let mut state = 7u64;
        let mut unit = || {
            state = crate::seed_mix(state.wrapping_add(1));
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let (mut peptides, mut features) = (Vec::new(), Vec::new());
        let (mut pfms, mut abstract_rt) = (Vec::new(), Vec::new());
        for (decoy, protein) in [false, true]
            .into_iter()
            .flat_map(|d| (0..400).map(move |p| (d, p)))
        {
            for _ in 0..10 {
                let peptide_idx = peptides.len() as u32;
                peptides.push(crate::TheoPeptide {
                    sequence: "PEPTIDEK".into(),
                    mass: 900.0 + peptide_idx as f64,
                    decoy,
                    missed_cleavages: 0,
                    proteins: vec![format!("P{protein:03}").into()],
                });
                let predicted = 30.0 * unit();
                let present = !decoy && protein < PRESENT;
                if !present && unit() > 0.2 {
                    continue;
                }
                let (error, rt) = if present {
                    let noise = 0.1 * (unit() - 0.5);
                    (0.5 + 0.6 * (unit() - 0.5), 1.0 + 0.2 * predicted + noise)
                } else {
                    (20.0 * (unit() - 0.5), 1.0 + 6.0 * unit())
                };
                pfms.push(Pfm {
                    mass_error_ppm: error,
                    feature_idx: features.len() as u32,
                    peptide_idx,
                    isotope_offset: 0,
                    decoy,
                });
                abstract_rt.push(Some(predicted));
                features.push(Feature {
                    mass: 900.0 + peptide_idx as f64,
                    mz: 451.0,
                    charge: 2,
                    rt,
                    im: None,
                    combined_score: 1.0,
                    n_contributing_runs: 1,
                    n_isotopes: Some(4.0),
                    n_scans: None,
                    isoerror: None,
                    isoerror2: None,
                    rt_width: None,
                    cosine_score: None,
                    isotope_score: None,
                    ppm_error: None,
                    neutron_offset: None,
                    intensities: vec![1.0],
                });
            }
        }
        World {
            reduced: (0..pfms.len()).collect(),
            pfms,
            matrix: FeatureMatrix {
                run_names: vec!["run".into()],
                features,
                matrix_evidence: None,
                joint_evidence: None,
                joint_cell_evidence: None,
            },
            db: PeptideDb {
                peptides,
                n_targets: 4000,
                n_decoys: 4000,
            },
            abstract_rt,
            cfg: ScoreConfig {
                ml_rescore: false,
                ..ScoreConfig::default()
            },
        }
    }

    impl World {
        fn search(&self) -> Option<MassAnchor<'_>> {
            MassAnchor::new(
                &self.reduced,
                &self.pfms,
                &self.matrix,
                &self.db,
                &self.abstract_rt,
                &self.cfg,
                None,
            )
        }
    }

    fn window(mass: &MassFit) -> Window {
        Window {
            shift: mass.shift,
            sigma: mass.sigma,
            gate: 3.0 * mass.sigma,
            rescued: mass.rescued,
        }
    }

    #[test]
    fn too_few_matched_peptides_give_no_search() {
        let mut w = world();
        w.reduced.truncate(99);
        assert!(w.search().is_none());
    }

    #[test]
    fn isotope_offset_matches_never_reach_the_evidence() {
        let mut w = world();
        let before = w.search().unwrap().pep_pfms.len();
        w.pfms[0].isotope_offset = 1;
        let search = w.search().unwrap();
        assert_eq!(search.pep_pfms.len(), before - 1);
        assert!(!search.best.contains_key(&(w.pfms[0].peptide_idx as usize)));
    }

    #[test]
    fn bootstrap_finds_the_mass_shift_and_anchors_only_targets() {
        let w = world();
        let mass = w.search().unwrap().bootstrap();
        assert!((mass.shift - 0.5).abs() < 0.1, "shift {}", mass.shift);
        assert!(mass.sigma < 0.5, "sigma {}", mass.sigma);
        assert!(!mass.rescued);
        assert!(mass.anchor_pos.len() >= 1200);
        assert!(mass.anchor_pos.iter().all(|&p| !w.pfms[p].decoy));
    }

    #[test]
    fn rt_calibration_recovers_the_gradient() {
        let w = world();
        let search = w.search().unwrap();
        let rt = search.calibrate_rt(&search.bootstrap(), false).unwrap();
        assert!(!rt.frozen);
        for a in [5.0, 15.0, 25.0] {
            let error = rt.cal.apply(a) - (1.0 + 0.2 * a);
            assert!(error.abs() < 0.1, "at {a}: {error}");
        }
    }

    #[test]
    fn rt_sigma_is_clamped_then_floored_then_scaled() {
        let w = world();
        let search = w.search().unwrap();
        let mass = search.bootstrap();
        let rt = search.calibrate_rt(&mass, false).unwrap();
        let present: HashSet<String> = (0..PRESENT).map(|p| format!("P{p:03}")).collect();
        let sigma = |floor, mult| {
            search.rt_sigma(&rt.cal, &present, window(&mass), SigmaScale { floor, mult })
        };
        // The true spread is about 0.03 min, below the 0.3 min clamp.
        assert_eq!(sigma(0.0, 1.0), 0.3);
        assert_eq!(sigma(0.0, 1.5), 0.3 * 1.5);
        assert_eq!(sigma(1.0, 1.0), 1.0);
    }

    #[test]
    fn rescued_bootstrap_keeps_only_proteins_with_an_rt_inlier() {
        let w = world();
        let search = w.search().unwrap();
        let fit = |rescued| MassFit {
            shift: 0.0,
            sigma: 1.0,
            anchor_pos: Vec::new(),
            confident: HashSet::from([(false, "P000"), (false, "P001")]),
            rescued,
        };
        // Position 0 is the first peptide of P000.
        let kept = search.stage_one_proteins(fit(true), &[0]);
        assert_eq!(kept, HashSet::from(["P000".to_string()]));
        assert_eq!(search.stage_one_proteins(fit(false), &[0]).len(), 2);
    }

    #[test]
    fn whole_search_reports_the_present_proteins_and_repeats_exactly() {
        let w = world();
        let (proteins, _) = w.search().unwrap().run(false, false).unwrap();
        let found: Vec<&str> = proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.01)
            .map(|p| p.accession.as_str())
            .collect();
        let present = found.iter().filter(|a| **a < "P150").count();
        assert!(present >= 145, "found {present} of {PRESENT}");
        assert!(found.len() - present <= 3, "{found:?}");
        // The present peptides elute within 0.05 min of the line they were made on.
        for p in proteins
            .iter()
            .filter(|p| found.contains(&p.accession.as_str()) && p.accession.as_str() < "P150")
        {
            assert!(p.mean_rt_diff > 0.0 && p.mean_rt_diff < 0.2, "{p:?}");
        }
        let (again, _) = w.search().unwrap().run(false, false).unwrap();
        assert_eq!(format!("{proteins:?}"), format!("{again:?}"));
    }
}
