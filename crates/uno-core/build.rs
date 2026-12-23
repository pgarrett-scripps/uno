/// The unit tests run a whole search, which can reach the LightGBM trainer, so the test
/// binaries need the vendored library on their loader path. Cargo does not pass on the
/// rpath set by `uno-ms-lightgbm-sys` (see `crates/uno/build.rs`).
fn main() {
    if let Some(dir) = std::env::var_os("DEP_LIGHTGBM_VENDOR_DIR") {
        println!(
            "cargo:rustc-link-arg=-Wl,-rpath,{}",
            std::path::Path::new(&dir).display()
        );
    }
}
