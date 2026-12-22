//! External MS/MS PSM anchors for RT and IM calibration (`--psm-anchors`).
//!
//! By default uno calibrates predicted RT to the run from its own MS1 evidence:
//! a mass-only protein bootstrap picks anchor peptides, then RANSAC fits a
//! monotone piecewise-linear map. When confident MS/MS identifications of the
//! same run are available (for example Sage PSMs at 1% FDR), they are far
//! cleaner anchors. This module reads them, maps them onto uno's peptide
//! database, and fits the RT calibration, the RT sigma and the per-charge IM
//! scale from them.
//!
//! FDR: the anchors set ONE calibration curve (and one IM scale per charge) for
//! the run, and that curve is applied identically to target and decoy peptides.
//! They never mark a peptide or protein as present and never lock a feature to a
//! peptide, so they do not bias target-decoy competition.
//!
//! Input: a TSV with header columns `peptide`, `charge`, `rt` and optional
//! `ion_mobility`. `peptide` is in Sage notation (`PEPM[+15.9949]K`,
//! `[+42.0106]-PEPTIDE`, `PEPTIDE-[+0.984]`; I and L are distinct). `rt` is in
//! minutes, the unit of the feature table's `rtApex`. `ion_mobility` is 1/K0,
//! the unit of the feature table's `im`. Extra columns are ignored.

use crate::calibrate::Calibration;
use crate::database::PeptideDb;
use anyhow::{bail, Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

/// Mass agreement (Da) between an anchor's modified peptide and a uno modform.
const MASS_TOL_DA: f64 = 0.02;
/// Fewest anchors per charge before that charge's IM scale comes from anchors.
pub const MIN_IM_ANCHORS_PER_CHARGE: usize = 10;
/// Fewest distinct anchor peptides needed to fit an RT calibration.
pub const MIN_RT_ANCHORS: usize = 20;

/// One PSM row from the anchor table.
#[derive(Debug, Clone, PartialEq)]
pub struct PsmAnchor {
    /// The peptide as given (Sage notation).
    pub peptide: String,
    /// Stripped sequence, uno's `TheoPeptide::sequence` form.
    pub stripped: String,
    /// Neutral monoisotopic mass including modifications, if every residue is standard.
    pub mass: Option<f64>,
    pub charge: u8,
    /// Retention time, minutes.
    pub rt: f64,
    /// Ion mobility (1/K0), when the table has the column and the row a value.
    pub ion_mobility: Option<f64>,
}

/// All anchors read from one table.
#[derive(Debug, Clone, Default)]
pub struct PsmAnchors {
    pub anchors: Vec<PsmAnchor>,
    /// `--psm-locks`: how the anchors' MS1 features are used (off by default).
    pub lock_mode: LockMode,
    /// Anchors pinned to MS1 features; filled by [`resolve_locks`].
    pub locks: Vec<PsmLock>,
}

/// Parse a Sage-notation peptide into (stripped sequence, summed modification
/// delta). Bracketed deltas may follow a residue, precede the sequence as
/// `[+x]-`, or follow it as `-[+x]`.
pub fn parse_sage_peptide(s: &str) -> Result<(String, f64)> {
    let mut stripped = String::with_capacity(s.len());
    let mut delta = 0.0;
    let b = s.trim().as_bytes();
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'[' => {
                let end = b[i..]
                    .iter()
                    .position(|&c| c == b']')
                    .map(|p| i + p)
                    .with_context(|| format!("unclosed '[' in peptide {s:?}"))?;
                let txt = std::str::from_utf8(&b[i + 1..end]).unwrap();
                let v: f64 = txt
                    .trim()
                    .parse()
                    .with_context(|| format!("bad modification {txt:?} in peptide {s:?}"))?;
                delta += v;
                i = end + 1;
            }
            b'-' => i += 1,
            c if c.is_ascii_uppercase() => {
                stripped.push(c as char);
                i += 1;
            }
            c => bail!("unexpected character {:?} in peptide {s:?}", c as char),
        }
    }
    if stripped.is_empty() {
        bail!("empty peptide {s:?}");
    }
    Ok((stripped, delta))
}

impl PsmAnchors {
    pub fn load(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("reading PSM anchors {}", path.display()))?;
        Self::parse(&text).with_context(|| format!("parsing PSM anchors {}", path.display()))
    }

    /// Parse the anchor TSV. Rows with an empty or non-finite RT are an error;
    /// an empty `ion_mobility` cell means "no IM for this row".
    pub fn parse(text: &str) -> Result<Self> {
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let header: Vec<&str> = lines
            .next()
            .context("empty anchor file")?
            .split('\t')
            .map(str::trim)
            .collect();
        let col = |name: &str| header.iter().position(|h| *h == name);
        let c_pep = col("peptide").context("anchor table needs a 'peptide' column")?;
        let c_z = col("charge").context("anchor table needs a 'charge' column")?;
        let c_rt = col("rt").context("anchor table needs an 'rt' column (minutes)")?;
        let c_im = col("ion_mobility");
        let mut anchors = Vec::new();
        for (n, line) in lines.enumerate() {
            let row: Vec<&str> = line.split('\t').map(str::trim).collect();
            let get = |c: usize| -> Result<&str> {
                row.get(c)
                    .copied()
                    .with_context(|| format!("anchor row {}: too few columns", n + 2))
            };
            let peptide = get(c_pep)?.to_string();
            let (stripped, delta) = parse_sage_peptide(&peptide)?;
            let charge: u8 = get(c_z)?
                .parse()
                .with_context(|| format!("anchor row {}: bad charge", n + 2))?;
            let rt: f64 = get(c_rt)?
                .parse()
                .with_context(|| format!("anchor row {}: bad rt", n + 2))?;
            if !rt.is_finite() {
                bail!("anchor row {}: non-finite rt", n + 2);
            }
            let ion_mobility = c_im
                .and_then(|c| row.get(c))
                .and_then(|v| v.parse::<f64>().ok())
                .filter(|v| v.is_finite() && *v > 0.0);
            let mass = stripped
                .bytes()
                .try_fold(crate::mass::H2O, |m, aa| {
                    crate::mass::residue(aa).map(|r| m + r)
                })
                .map(|m| m + delta);
            anchors.push(PsmAnchor {
                peptide,
                stripped,
                mass,
                charge,
                rt,
                ion_mobility,
            });
        }
        Ok(Self {
            anchors,
            ..Default::default()
        })
    }
}

/// Anchors mapped onto uno's database.
#[derive(Debug, Clone, Default)]
pub struct ResolvedAnchors {
    /// Per distinct stripped sequence: median observed RT over its PSMs.
    pub rt: Vec<(String, f64)>,
    /// Per (stripped sequence, charge): median observed IM over its PSMs.
    pub im: Vec<(String, u8, f64)>,
    pub n_rows: usize,
    pub n_used: usize,
    /// Rows whose stripped sequence is not a uno target peptide.
    pub n_missing_sequence: usize,
    /// Rows whose sequence is present but whose modified mass matches no uno modform.
    pub n_missing_modform: usize,
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    (v[(n - 1) / 2] + v[n / 2]) / 2.0
}

/// Map anchors to uno's target peptides (stripped sequence + modform mass).
/// Decoy peptides are never matched.
pub fn resolve(anchors: &PsmAnchors, db: &PeptideDb) -> ResolvedAnchors {
    let wanted: std::collections::HashSet<&str> = anchors
        .anchors
        .iter()
        .map(|a| a.stripped.as_str())
        .collect();
    let mut masses: HashMap<&str, Vec<f64>> = HashMap::new();
    for p in &db.peptides {
        if !p.decoy && wanted.contains(p.sequence.as_ref()) {
            masses.entry(p.sequence.as_ref()).or_default().push(p.mass);
        }
    }
    let mut out = ResolvedAnchors {
        n_rows: anchors.anchors.len(),
        ..Default::default()
    };
    let mut rt: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
    let mut im: BTreeMap<(&str, u8), Vec<f64>> = BTreeMap::new();
    for a in &anchors.anchors {
        let Some(ms) = masses.get(a.stripped.as_str()) else {
            out.n_missing_sequence += 1;
            continue;
        };
        let modform_ok = match a.mass {
            Some(m) => ms.iter().any(|&x| (x - m).abs() <= MASS_TOL_DA),
            None => true,
        };
        if !modform_ok {
            out.n_missing_modform += 1;
            continue;
        }
        out.n_used += 1;
        rt.entry(a.stripped.as_str()).or_default().push(a.rt);
        if let Some(v) = a.ion_mobility {
            if a.charge > 0 {
                im.entry((a.stripped.as_str(), a.charge))
                    .or_default()
                    .push(v);
            }
        }
    }
    out.rt = rt
        .into_iter()
        .map(|(s, mut v)| (s.to_string(), median(&mut v)))
        .collect();
    out.im = im
        .into_iter()
        .map(|((s, z), mut v)| (s.to_string(), z, median(&mut v)))
        .collect();
    out
}

/// RT calibration fitted from anchors.
#[derive(Debug, Clone)]
pub struct AnchorRtFit {
    pub calibration: Calibration,
    /// Pairs (predicted, observed) after trimming outliers.
    pub n_inliers: usize,
    pub n_pairs: usize,
    /// Median absolute residual of the inliers, minutes.
    pub mad: f64,
    /// Gaussian-core RT sigma of the inlier residuals, minutes (1.4826 * MAD).
    pub sigma: f64,
}

/// Fit the monotone RT calibration from (predicted abstract RT, observed RT)
/// anchor pairs. MS/MS anchors are high-confidence but not perfect, so the fit
/// is the per-bin-median monotone `Calibration::fit` with two rounds of
/// trimming: pairs with |residual| > max(5 * 1.4826 * MAD, 0.5 min) are dropped
/// and the curve refitted. `None` when fewer than [`MIN_RT_ANCHORS`] pairs.
pub fn fit_rt(pairs: &[(f64, f64)]) -> Option<AnchorRtFit> {
    let mut p: Vec<(f64, f64)> = pairs
        .iter()
        .copied()
        .filter(|(a, o)| a.is_finite() && o.is_finite())
        .collect();
    p.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let n_pairs = p.len();
    if n_pairs < MIN_RT_ANCHORS {
        return None;
    }
    let resid = |cal: &Calibration, p: &[(f64, f64)]| -> Vec<f64> {
        p.iter().map(|&(a, o)| o - cal.apply(a)).collect()
    };
    let mut inl = p.clone();
    let mut cal = Calibration::fit(&inl);
    for _ in 0..2 {
        let mut abs: Vec<f64> = resid(&cal, &p).iter().map(|r| r.abs()).collect();
        let mad = median(&mut abs);
        let cut = (5.0 * 1.4826 * mad).max(0.5);
        let next: Vec<(f64, f64)> = p
            .iter()
            .copied()
            .filter(|&(a, o)| (o - cal.apply(a)).abs() <= cut)
            .collect();
        if next.len() < MIN_RT_ANCHORS || next.len() == inl.len() {
            break;
        }
        inl = next;
        cal = Calibration::fit(&inl);
    }
    let mut abs: Vec<f64> = resid(&cal, &inl).iter().map(|r| r.abs()).collect();
    let mad = median(&mut abs);
    Some(AnchorRtFit {
        calibration: cal,
        n_inliers: inl.len(),
        n_pairs,
        mad,
        sigma: 1.4826 * mad,
    })
}

/// Per-charge IM scale (median observed / predicted) from anchors
/// `(charge, observed, predicted)`. Charges with fewer than
/// [`MIN_IM_ANCHORS_PER_CHARGE`] usable anchors are left out.
pub fn im_scales(items: &[(u8, f64, f64)]) -> BTreeMap<u8, f64> {
    let mut ratios: BTreeMap<u8, Vec<f64>> = BTreeMap::new();
    for &(z, o, p) in items {
        if z > 0 && o.is_finite() && o > 0.0 && p.is_finite() && p > 0.0 {
            ratios.entry(z).or_default().push(o / p);
        }
    }
    ratios
        .into_iter()
        .filter(|(_, v)| v.len() >= MIN_IM_ANCHORS_PER_CHARGE)
        .map(|(z, mut v)| (z, median(&mut v)))
        .filter(|(_, s)| s.is_finite() && *s > 0.0)
        .collect()
}

/// Everything the scorer takes from the anchors, computed once per run.
#[derive(Debug, Clone)]
pub struct AnchorCalibration {
    pub rt: Option<AnchorRtFit>,
    pub im_scales: BTreeMap<u8, f64>,
    /// `--psm-locks force`: locked target peptide -> reduced position of its locked PFM.
    pub locked: HashMap<usize, usize>,
}

/// `--psm-locks` mode.
///
/// `block`: an anchor's MS1 feature may only be matched by the anchor's peptide;
/// every other target and decoy PFM on that feature is removed. Applies to targets
/// and decoys alike.
///
/// `force`: `block`, plus each locked peptide counts as observed (deviation 0, ranked
/// first by the ML step). Only target peptides have MS/MS anchors, so this is a
/// target-only boost: uno's own protein q-values are no longer decoy-calibrated and
/// must be controlled downstream (Sherlock mirrors uno scores onto decoy PSMs).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum LockMode {
    #[default]
    Off,
    Block,
    Force,
}

/// One MS/MS anchor pinned to an MS1 feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PsmLock {
    pub feature_idx: u32,
    pub peptide_idx: u32,
}

/// Largest |anchor RT - feature apex RT| (minutes) for a lock.
pub const LOCK_RT_WINDOW_MIN: f64 = 1.0;

/// Pin each anchor to the MS1 feature with its charge, its modform's mass within
/// `ppm` (monoisotopic, no isotope offset) and the apex nearest its RT within
/// [`LOCK_RT_WINDOW_MIN`]. A feature claimed by two different peptides is not locked.
pub fn resolve_locks(
    anchors: &PsmAnchors,
    db: &PeptideDb,
    matrix: &crate::input::FeatureMatrix,
    ppm: f64,
) -> Vec<PsmLock> {
    let mut by_seq: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, p) in db.peptides.iter().enumerate() {
        if !p.decoy {
            by_seq.entry(p.sequence.as_ref()).or_default().push(i);
        }
    }
    let mut by_mass: Vec<usize> = (0..matrix.features.len()).collect();
    by_mass.sort_by(|&a, &b| matrix.features[a].mass.total_cmp(&matrix.features[b].mass));
    let mut owner: HashMap<u32, Option<u32>> = HashMap::new();
    let (mut n_no_peptide, mut n_no_feature) = (0usize, 0usize);
    for a in &anchors.anchors {
        let (Some(m), Some(cands)) = (a.mass, by_seq.get(a.stripped.as_str())) else {
            n_no_peptide += 1;
            continue;
        };
        let Some(&pi) = cands
            .iter()
            .filter(|&&i| (db.peptides[i].mass - m).abs() <= MASS_TOL_DA)
            .min_by(|&&i, &&j| {
                (db.peptides[i].mass - m)
                    .abs()
                    .total_cmp(&(db.peptides[j].mass - m).abs())
            })
        else {
            n_no_peptide += 1;
            continue;
        };
        let pm = db.peptides[pi].mass;
        let tol = pm * ppm * 1e-6;
        let start = by_mass.partition_point(|&f| matrix.features[f].mass < pm - tol);
        let best = by_mass[start..]
            .iter()
            .take_while(|&&f| matrix.features[f].mass <= pm + tol)
            .filter(|&&f| {
                let f = &matrix.features[f];
                f.charge == a.charge && (f.rt - a.rt).abs() <= LOCK_RT_WINDOW_MIN
            })
            .min_by(|&&f, &&g| {
                (matrix.features[f].rt - a.rt)
                    .abs()
                    .total_cmp(&(matrix.features[g].rt - a.rt).abs())
            });
        let Some(&fi) = best else {
            n_no_feature += 1;
            continue;
        };
        let e = owner.entry(fi as u32).or_insert(Some(pi as u32));
        if *e != Some(pi as u32) {
            *e = None;
        }
    }
    let n_conflict = owner.values().filter(|o| o.is_none()).count();
    let mut locks: Vec<PsmLock> = owner
        .into_iter()
        .filter_map(|(f, p)| {
            p.map(|p| PsmLock {
                feature_idx: f,
                peptide_idx: p,
            })
        })
        .collect();
    locks.sort_unstable_by_key(|l| (l.feature_idx, l.peptide_idx));
    log::info!(
        "PSM locks: {} features locked from {} anchors; {} anchors without a uno modform, {} without a feature (charge, {} ppm, {} min), {} features claimed by two peptides (not locked)",
        locks.len(),
        anchors.anchors.len(),
        n_no_peptide,
        n_no_feature,
        ppm,
        LOCK_RT_WINDOW_MIN,
        n_conflict
    );
    locks
}

/// Remove every PFM on a locked feature that is not the locked peptide (targets and
/// decoys alike) and add the locked monoisotopic PFM when top-k matching dropped it.
pub fn apply_locks(
    pfms: &mut Vec<crate::matching::Pfm>,
    locks: &[PsmLock],
    db: &PeptideDb,
    matrix: &crate::input::FeatureMatrix,
) {
    let owner: HashMap<u32, u32> = locks
        .iter()
        .map(|l| (l.feature_idx, l.peptide_idx))
        .collect();
    let before = pfms.len();
    pfms.retain(|p| {
        owner
            .get(&p.feature_idx)
            .is_none_or(|&pi| pi == p.peptide_idx)
    });
    let removed = before - pfms.len();
    let present: std::collections::HashSet<(u32, u32)> = pfms
        .iter()
        .filter(|p| p.isotope_offset == 0)
        .map(|p| (p.feature_idx, p.peptide_idx))
        .collect();
    let mut added = 0;
    for l in locks {
        if present.contains(&(l.feature_idx, l.peptide_idx)) {
            continue;
        }
        let center = matrix.features[l.feature_idx as usize].mass;
        pfms.push(crate::matching::Pfm {
            mass_error_ppm: (db.peptides[l.peptide_idx as usize].mass - center) / center * 1e6,
            feature_idx: l.feature_idx,
            peptide_idx: l.peptide_idx,
            isotope_offset: 0,
            decoy: false,
        });
        added += 1;
    }
    log::info!("PSM locks: removed {removed} competing PFMs, added {added} locked PFMs");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sage_notation_strips_mods_and_sums_deltas() {
        let (s, d) = parse_sage_peptide("PEPM[+15.9949]K").unwrap();
        assert_eq!(s, "PEPMK");
        assert!((d - 15.9949).abs() < 1e-9);
        let (s, d) = parse_sage_peptide("[+42.0106]-AC[+57.0215]DEFLIK-[-0.984]").unwrap();
        assert_eq!(s, "ACDEFLIK");
        assert!((d - (42.0106 + 57.0215 - 0.984)).abs() < 1e-9);
        // I and L stay distinct.
        assert_ne!(
            parse_sage_peptide("PEPLIK").unwrap().0,
            parse_sage_peptide("PEPIIK").unwrap().0
        );
        assert!(parse_sage_peptide("PEP[+1").is_err());
        assert!(parse_sage_peptide("pep").is_err());
    }

    #[test]
    fn table_with_and_without_ion_mobility() {
        let t = "peptide\tcharge\trt\tion_mobility\textra\n\
                 PEPM[+15.9949]K\t2\t12.5\t0.91\tx\n\
                 LESLIEK\t3\t30.0\t\tx\n";
        let a = PsmAnchors::parse(t).unwrap().anchors;
        assert_eq!(a.len(), 2);
        assert_eq!(a[0].stripped, "PEPMK");
        assert_eq!(a[0].charge, 2);
        assert_eq!(a[0].rt, 12.5);
        assert_eq!(a[0].ion_mobility, Some(0.91));
        assert_eq!(a[1].ion_mobility, None);
        let unmod = crate::mass::H2O
            + "PEPMK"
                .bytes()
                .map(|b| crate::mass::residue(b).unwrap())
                .sum::<f64>();
        assert!((a[0].mass.unwrap() - unmod - 15.9949).abs() < 1e-9);

        let no_im = "rt\tpeptide\tcharge\n5.0\tPEPTIDEK\t2\n";
        let a = PsmAnchors::parse(no_im).unwrap().anchors;
        assert_eq!(a.len(), 1);
        assert_eq!(a[0].ion_mobility, None);
        assert_eq!(a[0].rt, 5.0);

        assert!(PsmAnchors::parse("peptide\tcharge\nPEPK\t2\n").is_err());
    }

    #[test]
    fn anchor_fit_recovers_monotone_map_despite_outliers() {
        // Known monotone map: observed = 5 + 2x + 0.02x^2 on x in [0, 60).
        let truth = |x: f64| 5.0 + 2.0 * x + 0.02 * x * x;
        let pairs: Vec<(f64, f64)> = (0..600)
            .map(|i| {
                let x = i as f64 * 0.1;
                let noise = ((i * 37 % 11) as f64 - 5.0) * 0.02; // +/-0.1 min
                let y = if i % 25 == 0 {
                    truth(x) + 40.0 // 4% gross outliers
                } else {
                    truth(x) + noise
                };
                (x, y)
            })
            .collect();
        let fit = fit_rt(&pairs).unwrap();
        assert_eq!(fit.n_pairs, 600);
        // All 24 gross outliers go; a few edge points beyond the first/last knot
        // (where `Calibration::apply` clamps) may go too.
        assert!(
            (560..=576).contains(&fit.n_inliers),
            "inliers {}",
            fit.n_inliers
        );
        assert!(fit.mad < 0.15, "mad {}", fit.mad);
        for x in [3.0, 15.0, 30.0, 45.0, 57.0] {
            let err = (fit.calibration.apply(x) - truth(x)).abs();
            assert!(err < 0.5, "x={x} err={err}");
        }
        assert!(fit_rt(&pairs[..10]).is_none());
    }

    #[test]
    fn im_scale_is_per_charge_and_needs_enough_anchors() {
        let mut items = vec![(2u8, 1.8, 2.0); 12];
        items.extend(vec![(3u8, 3.3, 3.0); 12]);
        items.extend(vec![(4u8, 1.0, 1.0); 3]);
        let s = im_scales(&items);
        assert_eq!(s.len(), 2);
        assert!((s[&2] - 0.9).abs() < 1e-12);
        assert!((s[&3] - 1.1).abs() < 1e-12);
    }
}
