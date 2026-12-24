//! Seed consensus: one decoy set, several scoring passes that differ only in their
//! RT-fit, cross-validation and classifier seeds, combined into one protein list.
//!
//! A protein's score is its mean binomial score over the passes, counting 0 where a
//! pass did not list it, for targets and decoys alike. Target-decoy pair competition
//! and the usual (decoys + 1) / targets walk follow. The decoy set must stay fixed:
//! averaging over reshuffled decoys weakens decoys but not false targets, and the
//! q-values come out far too small.

use crate::protein::ProteinId;
use crate::score::{PeptideHit, ScoreConfig};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::Arc;

/// Seeds and yield of one scoring pass, for the run manifest.
#[derive(Debug, Clone, serde::Serialize)]
pub struct PassSummary {
    pub rt_seed: u64,
    pub cv_seed: u64,
    pub classifier_seed: u64,
    pub targets_at_1pct: usize,
}

/// Configuration of pass `i`. Pass 0 is the plain search; pass `i` adds `100 + i` to
/// each of the three stream seeds. The decoy seed is not part of `ScoreConfig`.
pub(crate) fn pass_config(cfg: &ScoreConfig, i: usize) -> ScoreConfig {
    let mut pass = cfg.clone();
    if i > 0 {
        let step = 100 + i as u64;
        pass.rt_seed = Some(cfg.effective_rt_seed().wrapping_add(step));
        pass.cv_seed = Some(cfg.effective_cv_seed().wrapping_add(step));
        pass.classifier_seed = Some(cfg.effective_classifier_seed().wrapping_add(step));
    }
    pass
}

pub(crate) fn summarise(cfg: &ScoreConfig, proteins: &[ProteinId]) -> PassSummary {
    PassSummary {
        rt_seed: cfg.effective_rt_seed(),
        cv_seed: cfg.effective_cv_seed(),
        classifier_seed: cfg.effective_classifier_seed(),
        targets_at_1pct: proteins
            .iter()
            .filter(|p| !p.decoy && p.q_value <= 0.01)
            .count(),
    }
}

/// The score as `--out-proteins` prints it. Combining printed scores means the
/// consensus can be recomputed exactly from the tables of separate searches.
fn printed(score: f64) -> f64 {
    format!("{score:.3}").parse().unwrap_or(score)
}

/// Combine the protein lists of all passes. The other columns are means over the
/// passes too, so `observed_peptides` is a rounded mean. `mean_rt_diff` averages only
/// the passes that list the protein: a missing one has no RT difference, not 0.
pub fn combine_proteins(passes: &[Vec<ProteinId>]) -> Vec<ProteinId> {
    let k = passes.len() as f64;
    let mut merged: BTreeMap<(&str, bool), (ProteinId, f64, f64)> = BTreeMap::new();
    for p in passes.iter().flatten() {
        let (sum, observed, listed) = merged.entry((&p.accession, p.decoy)).or_insert_with(|| {
            let zero = ProteinId {
                binomial_score: 0.0,
                coverage: 0.0,
                mean_rt_diff: 0.0,
                mean_mass_z: 0.0,
                mean_pep_score: 0.0,
                q_value: 1.0,
                ..p.clone()
            };
            (zero, 0.0, 0.0)
        });
        sum.binomial_score += printed(p.binomial_score) / k;
        sum.coverage += p.coverage / k;
        sum.mean_rt_diff += p.mean_rt_diff;
        *listed += 1.0;
        sum.mean_mass_z += p.mean_mass_z / k;
        sum.mean_pep_score += p.mean_pep_score / k;
        *observed += p.observed_peptides as f64 / k;
    }
    // Pair competition: the lower-scoring member is dropped; a tie keeps the decoy.
    let mut kept: Vec<ProteinId> = merged
        .iter()
        .filter(|((accession, decoy), (p, _, _))| {
            let rival = merged
                .get(&(*accession, !decoy))
                .map_or(0.0, |(r, _, _)| r.binomial_score);
            p.binomial_score > rival || (p.binomial_score == rival && *decoy)
        })
        .map(|(_, (p, observed, listed))| ProteinId {
            observed_peptides: observed.round() as usize,
            mean_rt_diff: p.mean_rt_diff / listed,
            ..p.clone()
        })
        .collect();
    // Decoys first within a score tie, the conservative order.
    kept.sort_by(|a, b| {
        b.binomial_score
            .total_cmp(&a.binomial_score)
            .then(b.decoy.cmp(&a.decoy))
            .then_with(|| a.accession.cmp(&b.accession))
    });
    let (mut targets, mut decoys) = (0usize, 0usize);
    for p in &mut kept {
        if p.decoy {
            decoys += 1;
        } else {
            targets += 1;
        }
        p.q_value = if targets == 0 {
            1.0
        } else {
            (decoys + 1) as f64 / targets as f64
        };
    }
    let mut low = 1.0f64;
    for p in kept.iter_mut().rev() {
        low = low.min(p.q_value);
        p.q_value = low;
    }
    kept
}

/// Peptide-feature pairs for grouping and quantification: a peptide is kept when more
/// than half of the passes report it, on the feature most of them chose (a tie goes to
/// the earlier pass).
///
/// A reported protein left without any such peptide takes all of its peptides from the
/// pass that scored it highest (a tie goes to the earlier pass), so that it is still
/// grouped by observed evidence. `proteins_of` maps a peptide index to accessions.
pub(crate) fn combine_peptides<'a>(
    passes: &[Vec<PeptideHit>],
    pass_proteins: &[Vec<ProteinId>],
    reported: &[ProteinId],
    proteins_of: impl Fn(u32) -> &'a [Arc<str>],
) -> Vec<PeptideHit> {
    let mut votes: BTreeMap<(u32, bool), Vec<(u32, usize)>> = BTreeMap::new();
    for hit in passes.iter().flatten() {
        let seen = votes.entry((hit.peptide_idx, hit.decoy)).or_default();
        match seen.iter_mut().find(|(f, _)| *f == hit.feature_idx) {
            Some((_, n)) => *n += 1,
            None => seen.push((hit.feature_idx, 1)),
        }
    }
    let mut chosen: BTreeMap<(u32, bool), u32> = votes
        .into_iter()
        .filter(|(_, v)| 2 * v.iter().map(|(_, n)| n).sum::<usize>() > passes.len())
        .map(|((peptide_idx, decoy), v)| {
            let most = v.iter().map(|(_, n)| *n).max().unwrap_or(0);
            let feature_idx = v.iter().find(|(_, n)| *n == most).map_or(0, |(f, _)| *f);
            ((peptide_idx, decoy), feature_idx)
        })
        .collect();

    let covered: HashSet<(&str, bool)> = chosen
        .keys()
        .flat_map(|&(pi, decoy)| proteins_of(pi).iter().map(move |a| (a.as_ref(), decoy)))
        .collect();
    let bare: HashSet<(&str, bool)> = reported
        .iter()
        .map(|p| (p.accession.as_str(), p.decoy))
        .filter(|key| !covered.contains(key))
        .collect();
    // (score, pass) of the best pass holding peptides for each bare protein.
    let mut source: HashMap<(&str, bool), (f64, Vec<&PeptideHit>)> = HashMap::new();
    for (hits, proteins) in passes.iter().zip(pass_proteins) {
        let mut own: HashMap<(&str, bool), Vec<&PeptideHit>> = HashMap::new();
        for hit in hits {
            for accession in proteins_of(hit.peptide_idx) {
                let key = (accession.as_ref(), hit.decoy);
                if bare.contains(&key) {
                    own.entry(key).or_default().push(hit);
                }
            }
        }
        let score: HashMap<(&str, bool), f64> = proteins
            .iter()
            .map(|p| ((p.accession.as_str(), p.decoy), p.binomial_score))
            .collect();
        for (key, hits) in own {
            let s = score.get(&key).copied().unwrap_or(0.0);
            if source.get(&key).is_none_or(|(best, _)| s > *best) {
                source.insert(key, (s, hits));
            }
        }
    }
    // Reported order, so a peptide shared by two bare proteins has one defined feature.
    for p in reported {
        if let Some((_, hits)) = source.get(&(p.accession.as_str(), p.decoy)) {
            for hit in hits {
                chosen
                    .entry((hit.peptide_idx, hit.decoy))
                    .or_insert(hit.feature_idx);
            }
        }
    }
    chosen
        .into_iter()
        .map(|((peptide_idx, decoy), feature_idx)| PeptideHit {
            peptide_idx,
            feature_idx,
            decoy,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn protein(accession: &str, decoy: bool, score: f64) -> ProteinId {
        ProteinId {
            accession: accession.into(),
            decoy,
            observed_peptides: 4,
            theoretical_peptides: 10,
            coverage: 0.4,
            binomial_score: score,
            mean_rt_diff: 0.0,
            mean_mass_z: 0.0,
            mean_pep_score: 0.0,
            q_value: 0.5,
        }
    }

    #[test]
    fn missing_counts_as_zero_and_q_uses_decoys_plus_one() {
        let passes = vec![
            vec![protein("A", false, 9.0), protein("B", false, 6.0)],
            vec![protein("A", false, 9.0), protein("D", true, 3.0)],
            vec![protein("A", false, 9.0), protein("D", true, 3.0)],
        ];
        let out = combine_proteins(&passes);
        let names: Vec<&str> = out.iter().map(|p| p.accession.as_str()).collect();
        // B and D both average 2.0: the decoy ranks first.
        assert_eq!(names, ["A", "D", "B"]);
        assert!((out[2].binomial_score - 2.0).abs() < 1e-12);
        assert_eq!(out[2].observed_peptides, 1);
        // Raw q is 1, 2, 1 down the list; the running minimum keeps it at 1.
        assert!(out.iter().all(|p| p.q_value == 1.0));
    }

    #[test]
    fn rt_difference_averages_only_the_passes_that_list_the_protein() {
        let at = |rt| ProteinId {
            mean_rt_diff: rt,
            ..protein("A", false, 9.0)
        };
        let out = combine_proteins(&[vec![at(0.2)], vec![], vec![at(0.4)]]);
        assert!((out[0].mean_rt_diff - 0.3).abs() < 1e-12);
        assert!((out[0].binomial_score - 6.0).abs() < 1e-12);
    }

    #[test]
    fn pair_competition_keeps_the_better_member_and_the_decoy_on_a_tie() {
        let out = combine_proteins(&[vec![
            protein("A", false, 5.0),
            protein("A", true, 4.0),
            protein("B", false, 3.0),
            protein("B", true, 3.0),
        ]]);
        let kept: Vec<_> = out
            .iter()
            .map(|p| (p.accession.as_str(), p.decoy))
            .collect();
        assert_eq!(kept, [("A", false), ("B", true)]);
    }

    #[test]
    fn result_does_not_depend_on_row_order() {
        let mut a = vec![
            protein("A", false, 5.1),
            protein("B", false, 5.1),
            protein("C", true, 5.1),
        ];
        let first = format!("{:?}", combine_proteins(&[a.clone(), a.clone()]));
        a.reverse();
        assert_eq!(first, format!("{:?}", combine_proteins(&[a.clone(), a])));
    }

    fn hit(peptide_idx: u32, feature_idx: u32) -> PeptideHit {
        PeptideHit {
            peptide_idx,
            feature_idx,
            decoy: false,
        }
    }

    fn pairs(hits: &[PeptideHit]) -> Vec<(u32, u32)> {
        hits.iter()
            .map(|h| (h.peptide_idx, h.feature_idx))
            .collect()
    }

    #[test]
    fn peptides_need_a_majority_and_take_the_commonest_feature() {
        let map: Vec<Vec<Arc<str>>> = vec![vec!["A".into()]; 4];
        let passes = [
            vec![hit(1, 10), hit(2, 20)],
            vec![hit(1, 11)],
            vec![hit(1, 11), hit(3, 30)],
        ];
        let proteins = vec![vec![protein("A", false, 5.0)]; 3];
        let out = combine_peptides(&passes, &proteins, &proteins[0], |i| &map[i as usize]);
        assert_eq!(pairs(&out), [(1, 11)]);
    }

    #[test]
    fn a_protein_without_a_majority_peptide_uses_its_best_pass() {
        // A keeps peptide 0. B has only one-pass peptides: 1 in pass 0, 2 and 3 in pass 1.
        let map: Vec<Vec<Arc<str>>> = vec![
            vec!["A".into()],
            vec!["B".into()],
            vec!["B".into()],
            vec!["B".into(), "B2".into()],
        ];
        let passes = [
            vec![hit(0, 5), hit(1, 10)],
            vec![hit(0, 5), hit(2, 20), hit(3, 30)],
            vec![hit(0, 5)],
        ];
        let listed = |b: f64| vec![protein("A", false, 9.0), protein("B", false, b)];
        let proteins = vec![listed(2.0), listed(4.0), listed(0.0)];
        let reported = combine_proteins(&proteins);
        let out = combine_peptides(&passes, &proteins, &reported, |i| &map[i as usize]);
        assert_eq!(pairs(&out), [(0, 5), (2, 20), (3, 30)]);
        // Every reported protein now has a peptide to be grouped by.
        assert!(reported.iter().all(|p| out.iter().any(|h| {
            map[h.peptide_idx as usize]
                .iter()
                .any(|a| a.as_ref() == p.accession)
        })));
    }

    #[test]
    fn passes_change_only_the_stream_seeds() {
        let cfg = ScoreConfig {
            seed: 7,
            cv_seed: Some(3),
            ..ScoreConfig::default()
        };
        let base = pass_config(&cfg, 0);
        assert_eq!((base.rt_seed, base.cv_seed), (None, Some(3)));
        let next = pass_config(&cfg, 2);
        assert_eq!(next.seed, 7);
        assert_eq!(
            (next.rt_seed, next.cv_seed, next.classifier_seed),
            (Some(109), Some(105), Some(109))
        );
    }
}
