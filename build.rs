fn main() {
    if std::env::var_os("CARGO_FEATURE_PROJECTION").is_some() {
        println!("cargo:rustc-link-lib=lapack");
    }
}
