//! Run manifest: what a search was given and the settings it used, written as
//! JSON beside its first output file so a result can be traced and repeated.

use anyhow::{Context, Result};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

/// `proteins.tsv` -> `proteins.tsv.manifest.json`.
pub fn path_for(output: &Path) -> PathBuf {
    let mut name = output.as_os_str().to_owned();
    name.push(".manifest.json");
    name.into()
}

/// UNO_* variables that are set. Many change results, so all are recorded.
pub fn uno_env(vars: impl Iterator<Item = (String, String)>) -> BTreeMap<String, String> {
    vars.filter(|(k, _)| k.starts_with("UNO_")).collect()
}

/// UNO_* variables uno still reads.
const KNOWN_ENV: [&str; 5] = [
    "UNO_RT_CACHE",
    "UNO_RT_CACHE_DIR",
    "UNO_IM_CACHE",
    "UNO_IM_CACHE_DIR",
    "UNO_ML_LIGHTGBM",
];

/// Names that are set but have no effect, so that an old script which tuned a removed
/// experiment is told instead of silently getting the default search.
pub fn unread_env(env: &BTreeMap<String, String>) -> Vec<&str> {
    env.keys()
        .map(String::as_str)
        .filter(|k| !KNOWN_ENV.contains(k))
        .collect()
}

fn hash_file(path: &Path) -> Result<(u64, String)> {
    let mut file =
        std::fs::File::open(path).with_context(|| format!("hashing {}", path.display()))?;
    let (mut hasher, mut bytes) = (Sha256::new(), 0u64);
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = file.read(&mut buf)?;
        if n == 0 {
            return Ok((bytes, format!("{:x}", hasher.finalize())));
        }
        hasher.update(&buf[..n]);
        bytes += n as u64;
    }
}

fn walk(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    for entry in std::fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_dir() {
            walk(&path, out)?;
        } else {
            out.push(path);
        }
    }
    Ok(())
}

/// Path, size and SHA-256 of an input. A directory (Bruker `.d`, matrix bundle)
/// hashes the sorted list of its relative file names and their hashes.
pub fn describe(path: &Path) -> Result<Value> {
    let shown = std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf());
    if !path.is_dir() {
        let (bytes, sha256) = hash_file(path)?;
        return Ok(json!({"path": shown, "bytes": bytes, "sha256": sha256}));
    }
    let mut files = Vec::new();
    walk(path, &mut files)?;
    files.sort();
    let (mut hasher, mut total) = (Sha256::new(), 0u64);
    for file in &files {
        let (bytes, sha256) = hash_file(file)?;
        let name = file.strip_prefix(path)?.to_string_lossy();
        hasher.update(format!("{name}\t{sha256}\n"));
        total += bytes;
    }
    Ok(json!({
        "path": shown, "bytes": total, "files": files.len(),
        "sha256": format!("{:x}", hasher.finalize()),
        "sha256_of": "sorted lines of relative file name, tab, file sha256",
    }))
}

/// Write via a temporary file and rename, so a reader never sees half a manifest.
pub fn write(path: &Path, manifest: &Value) -> Result<()> {
    let dir = match path.parent() {
        Some(p) if !p.as_os_str().is_empty() => p,
        _ => Path::new("."),
    };
    let mut tmp = tempfile::NamedTempFile::new_in(dir)?;
    serde_json::to_writer_pretty(&mut tmp, manifest)?;
    tmp.persist(path)
        .with_context(|| format!("writing {}", path.display()))?;
    log::info!("wrote run manifest to {}", path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn file_and_directory_hashes_follow_content_and_names() {
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("a.txt");
        std::fs::write(&file, "abc").unwrap();
        let one = describe(&file).unwrap();
        assert_eq!(one["bytes"], 3);
        assert_eq!(
            one["sha256"],
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        let before = describe(dir.path()).unwrap();
        assert_eq!(before, describe(dir.path()).unwrap());
        std::fs::rename(&file, dir.path().join("b.txt")).unwrap();
        assert_ne!(before["sha256"], describe(dir.path()).unwrap()["sha256"]);
        assert!(describe(&dir.path().join("missing")).is_err());
    }

    #[test]
    fn only_uno_variables_are_recorded() {
        let vars = [("UNO_SMOOTH", "0"), ("HOME", "/x"), ("NOT_UNO_X", "1")];
        let env = uno_env(vars.iter().map(|(k, v)| (k.to_string(), v.to_string())));
        assert_eq!(env.len(), 1);
        assert_eq!(env["UNO_SMOOTH"], "0");
    }

    #[test]
    fn unread_variables_are_named_and_live_ones_are_not() {
        let vars = ["UNO_ENS_HI", "UNO_RT_CACHE", "UNO_ML_LIGHTGBM"];
        let env = uno_env(vars.iter().map(|k| (k.to_string(), "1".to_string())));
        assert_eq!(unread_env(&env), ["UNO_ENS_HI"]);
    }

    #[test]
    fn manifest_sits_beside_the_output_and_replaces_an_old_one() {
        let dir = tempfile::tempdir().unwrap();
        let path = path_for(&dir.path().join("proteins.tsv"));
        assert!(path.ends_with("proteins.tsv.manifest.json"));
        write(&path, &json!({"a": 1})).unwrap();
        write(&path, &json!({"a": 2})).unwrap();
        let back: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        assert_eq!(back, json!({"a": 2}));
    }
}
