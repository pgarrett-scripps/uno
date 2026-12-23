//! On-disk cache of abstract RT predictions.
//!
//! The RT model's *abstract* RT is a pure function of `(model, peptide
//! sequence)` — it does not depend on the run being searched (the run-specific
//! part is the on-data calibration applied downstream). So predicting ~1.2M
//! unique peptides (~18s) is repeated in full on every search over the same
//! FASTA/digest/model. This module memoizes those predictions to files keyed by
//! the model's content fingerprint, so repeat runs only predict sequences not
//! seen before.
//!
//! Cache values are the model's exact `f64` output, written with Rust's
//! round-trippable float formatting, so a cache hit yields a bit-identical
//! prediction to recomputing — search output is unchanged whether cached or not.
//!
//! Each write publishes an immutable shard: the rows go to a temporary file in
//! the same directory and are renamed into place only once complete, as the IM
//! cache does. An earlier version appended every run's rows to one shared file,
//! which concurrent searches interleaved mid-line; readers then accepted the
//! torn rows and fed wrong predictions into scoring. Shards cannot interleave,
//! readers ignore unfinished temporary files, and every row is validated on the
//! way in, so a damaged shard costs cache hits and never changes a result.
//!
//! Location: `<root>/<FORMAT>/<fingerprint>/`, where root is
//! `$UNO_RT_CACHE_DIR` if set, else `$XDG_CACHE_HOME/uno/rt`, else
//! `~/.cache/uno/rt`. The `FORMAT` segment means a new layout never reads an
//! old one's files. Set `UNO_RT_CACHE=0` to disable (always recompute, never
//! read or write).

use std::collections::HashMap;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::rt::RtModel;

/// On-disk layout. Bumping this abandons every older cache file in place:
/// `tsv-v1` was the single append-only `<fingerprint>.tsv` file that concurrent
/// writers could tear, and is never read.
const FORMAT: &str = "tsv-v2";

/// Predict abstract RT for `seqs`, reusing an on-disk cache keyed by the model
/// fingerprint. Only sequences missing from the cache are run through the model;
/// newly predicted `(seq, rt)` pairs are published as a new shard. The returned
/// vec is aligned to `seqs` and bit-identical to `model.predict_many(seqs)`.
pub fn predict_many_cached(model: &RtModel, seqs: &[&str]) -> Vec<f64> {
    let cache_path = match cache_dir_for(model.fingerprint()) {
        Some(p) => p,
        // Caching disabled or no home dir: fall straight through to the model.
        None => return model.predict_many(seqs),
    };

    BATCH_CACHE.with(|state| {
        let mut state = state.borrow_mut();
        if let Some(models) = state.as_mut() {
            let cached = models
                .entry(model.fingerprint())
                .or_insert_with(|| load_cache(&cache_path));
            predict_into(model, seqs, &cache_path, cached)
        } else {
            predict_into(model, seqs, &cache_path, &mut load_cache(&cache_path))
        }
    })
}

thread_local! {
    static BATCH_CACHE: std::cell::RefCell<Option<HashMap<u64,HashMap<String,f64>>>> = const { std::cell::RefCell::new(None) };
}

/// Retain prediction maps across sequential per-run searches on this thread.
/// The guard restores the previous scope even on early return or panic.
pub fn with_memory_cache<T>(work: impl FnOnce() -> T) -> T {
    struct Restore(Option<HashMap<u64, HashMap<String, f64>>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            BATCH_CACHE.with(|s| *s.borrow_mut() = self.0.take());
        }
    }
    let previous = BATCH_CACHE.with(|s| s.replace(Some(HashMap::new())));
    let _guard = Restore(previous);
    work()
}

fn predict_into(
    model: &RtModel,
    seqs: &[&str],
    path: &Path,
    cached: &mut HashMap<String, f64>,
) -> Vec<f64> {
    let mut miss_seqs = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for &s in seqs {
        if !cached.contains_key(s) && seen.insert(s) {
            miss_seqs.push(s);
        }
    }
    log::info!(
        "RT cache {}: {} unique misses of {} requested ({} rows cached)",
        path.display(),
        miss_seqs.len(),
        seqs.len(),
        cached.len()
    );
    if !miss_seqs.is_empty() {
        let predictions = model.predict_many(&miss_seqs);
        if let Err(e) = append_cache(path, &miss_seqs, &predictions) {
            log::warn!(
                "RT cache write {}: {e}; retaining in-memory predictions",
                path.display()
            );
        }
        for (s, p) in miss_seqs.into_iter().zip(predictions) {
            cached.insert(s.to_owned(), p);
        }
    }
    seqs.iter().map(|s| cached[*s]).collect()
}

/// The cache directory for a model fingerprint, or `None` if caching is disabled
/// or no cache directory can be determined.
fn cache_dir_for(fingerprint: u64) -> Option<PathBuf> {
    if std::env::var("UNO_RT_CACHE").as_deref() == Ok("0") {
        return None;
    }
    Some(layout(&cache_dir()?, fingerprint))
}

/// Where one model's shards live under a cache root. The `FORMAT` segment is
/// what keeps a new layout from reading an older one's files.
fn layout(root: &Path, fingerprint: u64) -> PathBuf {
    root.join(FORMAT).join(format!("{fingerprint:016x}"))
}

fn cache_dir() -> Option<PathBuf> {
    if let Ok(d) = std::env::var("UNO_RT_CACHE_DIR") {
        return Some(PathBuf::from(d));
    }
    if let Ok(d) = std::env::var("XDG_CACHE_HOME") {
        if !d.is_empty() {
            return Some(PathBuf::from(d).join("uno").join("rt"));
        }
    }
    std::env::var("HOME")
        .or_else(|_| std::env::var("USERPROFILE"))
        .ok()
        .map(|h| PathBuf::from(h).join(".cache").join("uno").join("rt"))
}

/// A row is kept only if it is exactly a peptide sequence and a finite RT. Any
/// other shape is a damaged shard, and a damaged shard must cost cache hits
/// rather than change a prediction.
fn parse_row(line: &str) -> Option<(&str, f64)> {
    let mut it = line.split('\t');
    let (seq, rt, rest) = (it.next()?, it.next()?, it.next());
    if rest.is_some() || seq.is_empty() || !seq.bytes().all(|b| b.is_ascii_uppercase()) {
        return None;
    }
    let rt = rt.parse::<f64>().ok()?;
    rt.is_finite().then_some((seq, rt))
}

/// Load every published shard into one map. Missing directory, unreadable shard
/// or damaged row: those rows are simply absent and get recomputed.
fn load_cache(path: &Path) -> HashMap<String, f64> {
    let mut shards = Vec::new();
    match std::fs::read_dir(path) {
        Ok(entries) => {
            for entry in entries.flatten() {
                let p = entry.path();
                if p.extension().is_some_and(|e| e == "tsv") && p.is_file() {
                    shards.push(p);
                }
            }
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return HashMap::new(),
        Err(e) => {
            log::warn!("RT cache read {}: {e}", path.display());
            return HashMap::new();
        }
    }
    shards.sort();
    let mut map = HashMap::new();
    for shard in shards {
        let f = match std::fs::File::open(&shard) {
            Ok(f) => f,
            Err(e) => {
                log::warn!("RT cache ignoring shard {}: {e}", shard.display());
                continue;
            }
        };
        let mut skipped = 0usize;
        for line in BufReader::new(f).lines().map_while(Result::ok) {
            match parse_row(&line) {
                Some((seq, rt)) => {
                    map.insert(seq.to_string(), rt);
                }
                None => skipped += 1,
            }
        }
        if skipped > 0 {
            log::warn!(
                "RT cache shard {}: skipped {skipped} malformed rows",
                shard.display()
            );
        }
    }
    map
}

/// Publish newly predicted `(seq, rt)` pairs as one immutable shard: write a
/// temporary file in the same directory, then rename it into place. Concurrent
/// searches therefore never interleave rows, and a killed process leaves only a
/// `.tmp` file that readers skip.
fn append_cache(path: &Path, seqs: &[&str], preds: &[f64]) -> std::io::Result<()> {
    std::fs::create_dir_all(path)?;
    let mut temp = tempfile::Builder::new()
        .prefix(".pending-")
        .suffix(".tmp")
        .tempfile_in(path)?;
    {
        let mut w = BufWriter::new(temp.as_file_mut());
        for (s, p) in seqs.iter().zip(preds) {
            // Rust's default f64 formatting is the shortest round-trippable
            // decimal, so parsing it back yields the identical bit pattern.
            debug_assert!(parse_row(&format!("{s}\t{p}")).is_some());
            writeln!(w, "{s}\t{p}")?;
        }
        w.flush()?;
    }
    temp.as_file().sync_all()?;
    let stem = temp
        .path()
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .trim_start_matches(".pending-")
        .to_string();
    let published = path.join(format!("part-{stem}.tsv"));
    temp.persist_noclobber(published).map_err(|e| e.error)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn warm_predictions_are_bit_exact_and_append_only_misses() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("model");
        let model = RtModel::bundled().unwrap();
        let seqs = ["PEPTIDEK", "AAAAAAAR", "PEPTIDEK"];
        let expected = model.predict_many(&seqs);
        let mut map = HashMap::new();
        let first = predict_into(&model, &seqs, &path, &mut map);
        let before = shard_bytes(&path);
        let second = predict_into(&model, &seqs, &path, &mut map);
        assert_eq!(first, expected);
        assert_eq!(second, expected);
        // A warm run has no misses, so it publishes no second shard.
        assert_eq!(shard_bytes(&path), before);
        assert_eq!(before.len(), 1);
        let disk = load_cache(&path);
        assert_eq!(disk.len(), 2);
        assert_eq!(disk["PEPTIDEK"].to_bits(), expected[0].to_bits());
        assert_eq!(disk["AAAAAAAR"].to_bits(), expected[1].to_bits());
    }

    fn shard_bytes(path: &Path) -> Vec<(PathBuf, Vec<u8>)> {
        let mut files: Vec<_> = std::fs::read_dir(path)
            .map(|entries| {
                entries
                    .flatten()
                    .map(|e| (e.path(), std::fs::read(e.path()).unwrap()))
                    .collect()
            })
            .unwrap_or_default();
        files.sort();
        files
    }

    #[test]
    fn concurrent_writers_leave_every_shard_well_formed_and_readable() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().to_path_buf();
        const WRITERS: usize = 8;
        // Enough rows per writer that one shard spans many BufWriter flushes,
        // which is what tore rows when all writers shared one file.
        const ROWS: usize = 4096;
        // Sequences must look like peptides, since a row that does not is
        // exactly what the loader is required to drop.
        const AA: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
        let peptide = |w: usize, i: usize| -> String {
            let mut s = String::from("PEPTIDEK");
            s.push(AA[w % AA.len()] as char);
            for place in [400, 20, 1] {
                s.push(AA[(i / place) % AA.len()] as char);
            }
            s
        };
        let rows: Vec<Vec<(String, f64)>> = (0..WRITERS)
            .map(|w| {
                (0..ROWS)
                    .map(|i| (peptide(w, i), w as f64 + i as f64))
                    .collect()
            })
            .collect();
        std::thread::scope(|scope| {
            for batch in &rows {
                let path = path.clone();
                scope.spawn(move || {
                    let seqs: Vec<&str> = batch.iter().map(|(s, _)| s.as_str()).collect();
                    let preds: Vec<f64> = batch.iter().map(|(_, p)| *p).collect();
                    append_cache(&path, &seqs, &preds).unwrap();
                });
            }
        });
        // Every published shard parses completely: no torn or malformed row.
        for (shard, bytes) in shard_bytes(&path) {
            assert_eq!(shard.extension().unwrap(), "tsv");
            let text = String::from_utf8(bytes).unwrap();
            assert!(text.ends_with('\n'), "{} is truncated", shard.display());
            for line in text.lines() {
                assert!(parse_row(line).is_some(), "malformed row {line:?}");
            }
        }
        let disk = load_cache(&path);
        assert_eq!(disk.len(), WRITERS * ROWS);
        for batch in &rows {
            for (seq, rt) in batch {
                assert_eq!(disk[seq].to_bits(), rt.to_bits());
            }
        }
    }

    #[test]
    fn damaged_rows_and_unfinished_files_cost_hits_but_never_values() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path();
        append_cache(path, &["PEPTIDEK"], &[1.25]).unwrap();
        // A torn row of the kind concurrent appends used to produce, plus a
        // value that is not a number, plus an unfinished temporary file.
        std::fs::write(
            path.join("part-torn.tsv"),
            "AAALHFAEFTEEASDK\t12.MASGCDR\t1.697\nGOOD\t2.5\nBAD\tnan\nLOW\t1e-3\nnot-a-row\n",
        )
        .unwrap();
        std::fs::write(path.join(".pending-interrupted.tmp"), "PEPTIDER\t9.0\n").unwrap();
        let disk = load_cache(path);
        assert_eq!(disk.len(), 3);
        assert_eq!(disk["PEPTIDEK"], 1.25);
        assert_eq!(disk["GOOD"], 2.5);
        assert_eq!(disk["LOW"], 1e-3);
        assert!(!disk.contains_key("AAALHFAEFTEEASDK"));
        assert!(!disk.contains_key("BAD"));
        assert!(!disk.contains_key("PEPTIDER"));
    }

    #[test]
    fn the_torn_single_file_layout_is_never_read() {
        let dir = tempfile::tempdir().unwrap();
        // What tsv-v1 wrote: one file per fingerprint, directly under the root.
        std::fs::write(dir.path().join("0123456789abcdef.tsv"), "PEPTIDEK\t1.25\n").unwrap();
        let path = layout(dir.path(), 0x0123_4567_89ab_cdef);
        assert!(path.ends_with(Path::new(FORMAT).join("0123456789abcdef")));
        assert!(load_cache(&path).is_empty());
    }

    #[test]
    fn missing_and_unwritable_caches_fall_back_to_prediction() {
        let dir = tempfile::tempdir().unwrap();
        assert!(load_cache(&dir.path().join("absent")).is_empty());
        let blocked = dir.path().join("not-a-directory");
        std::fs::write(&blocked, b"keep me").unwrap();
        let model = RtModel::bundled().unwrap();
        let mut map = HashMap::new();
        let got = predict_into(&model, &["PEPTIDEK"], &blocked, &mut map);
        assert_eq!(got, model.predict_many(&["PEPTIDEK"]));
        assert_eq!(std::fs::read(&blocked).unwrap(), b"keep me");
    }

    #[test]
    fn batch_cache_scope_restores_previous_state() {
        with_memory_cache(|| {
            BATCH_CACHE.with(|s| {
                s.borrow_mut().as_mut().unwrap().insert(42, HashMap::new());
            });
            with_memory_cache(|| {
                assert!(BATCH_CACHE.with(|s| s.borrow().as_ref().unwrap().is_empty()))
            });
            assert!(BATCH_CACHE.with(|s| s.borrow().as_ref().unwrap().contains_key(&42)));
        });
        assert!(BATCH_CACHE.with(|s| s.borrow().is_none()));
    }
}
