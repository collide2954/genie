fn main() {
    println!("cargo:rerun-if-changed=assets/icon/icon.res");
    let target = |key: &str, value: &str| std::env::var(key).is_ok_and(|found| found == value);
    if target("CARGO_CFG_TARGET_OS", "windows") && target("CARGO_CFG_TARGET_ENV", "msvc") {
        let folder = std::env::var("CARGO_MANIFEST_DIR").unwrap_or_default();
        println!("cargo:rustc-link-arg-bins={folder}/assets/icon/icon.res");
    }
    viewer();
}

/// Puts the module of the web viewer in the build, for the web pages that genie saves. The release
/// builds give its path in `GENIE_WASM`. Other builds get a module without bytes, and genie then
/// says that it cannot save web pages.
fn viewer() {
    println!("cargo:rerun-if-env-changed=GENIE_WASM");
    let path = std::env::var_os("GENIE_WASM").filter(|path| !path.is_empty());
    let module = match path {
        Some(path) => {
            let path = std::path::PathBuf::from(path);
            println!("cargo:rerun-if-changed={}", path.display());
            std::fs::read(&path)
                .unwrap_or_else(|error| panic!("genie cannot read {}. {error}", path.display()))
        }
        None => Vec::new(),
    };
    let out = std::env::var_os("OUT_DIR").expect("Cargo gives the folder of the build");
    std::fs::write(std::path::Path::new(&out).join("viewer.wasm"), module)
        .expect("the module of the web viewer can be written");
}
