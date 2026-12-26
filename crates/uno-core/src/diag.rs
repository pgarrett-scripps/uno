//! Diagnosis of searches that collapse by seed. Branch exp/seed-collapse only, never merged.
//! Without `UNO_DIAG_DIR` and `UNO_DIAG_CAL` nothing here runs and the output is unchanged.

use crate::calibrate::Calibration;
use std::sync::atomic::{AtomicUsize, Ordering};

static NEXT: AtomicUsize = AtomicUsize::new(0);

/// Write `UNO_DIAG_DIR/NN.name.tsv`; NN counts the files of this process in order.
pub fn write(name: &str, text: impl FnOnce() -> String) {
    let Ok(dir) = std::env::var("UNO_DIAG_DIR") else {
        return;
    };
    let n = NEXT.fetch_add(1, Ordering::SeqCst);
    let path = std::path::Path::new(&dir).join(format!("{n:02}.{name}.tsv"));
    std::fs::write(&path, text()).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
}

/// The knots of an RT curve: predicted (abstract), observed (minutes).
pub fn curve(cal: &Calibration) -> String {
    cal.knots().map(|(x, y)| format!("{x}\t{y}\n")).collect()
}

/// The curve in `UNO_DIAG_CAL`, to replace the first RT calibration of a search.
pub fn replacement() -> Option<Calibration> {
    let path = std::env::var("UNO_DIAG_CAL").ok()?;
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let knots = text
        .lines()
        .map(|l| {
            let (x, y) = l.split_once('\t').expect("two columns");
            (x.parse().expect("number"), y.parse().expect("number"))
        })
        .collect();
    log::warn!("DIAGNOSIS: first RT calibration replaced by {path}");
    Some(Calibration::from_knots(knots))
}
