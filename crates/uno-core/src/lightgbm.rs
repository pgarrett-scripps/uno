//! The optional LightGBM trainer. Without the `lightgbm` feature the same type exists but
//! cannot be trained, so callers need no feature gates of their own.

/// Whether this build contains the LightGBM trainer.
pub const AVAILABLE: bool = cfg!(feature = "lightgbm");

#[cfg(feature = "lightgbm")]
pub(crate) use uno_lightgbm_sys::LgbmBooster;

#[cfg(not(feature = "lightgbm"))]
pub(crate) enum LgbmBooster {}

#[cfg(not(feature = "lightgbm"))]
impl LgbmBooster {
    pub(crate) fn train(_: &[Vec<f32>], _: &[f32], _: &str, _: usize) -> anyhow::Result<Self> {
        anyhow::bail!("this build has no LightGBM (cargo feature `lightgbm`)")
    }

    pub(crate) fn predict(&self, _: &[Vec<f32>]) -> anyhow::Result<Vec<f64>> {
        match *self {}
    }
}
