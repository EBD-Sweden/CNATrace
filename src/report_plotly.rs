//! Plotly report engine — the validated renderer, shipped inside the binary.
//!
//! `viewer/generate_report.py` and the pinned Plotly wheels are embedded at build
//! time. On first use they are unpacked into a cache directory and run with the
//! system `python3`; later runs reuse that directory.
//!
//! Why Python rather than rendering from Rust: this is the renderer that produced
//! every validated report, with the feature set the analysts rely on (WebGL bins +
//! segment layers, legend toggles, 3x PNG export, CN distribution bar). A
//! reimplementation is a second thing to keep in sync, and drift there is silent —
//! it already cost us a release whose plots dropped every no-coverage bin.
//!
//! The only runtime requirement is `python3` >= 3.9. Nothing is installed
//! system-wide, no venv, no network, no root.

use anyhow::{bail, Context, Result};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Pinned: this Plotly bundles plotly.js v3.4.0, the pair behind the validated
/// reports. Bumping it changes the rendering — do so deliberately.
pub const PLOTLY_VERSION: &str = "6.6.0";

const SCRIPT: &str = include_str!("../viewer/generate_report.py");

const WHEELS: &[(&str, &[u8])] = &[
    (
        "plotly-6.6.0-py3-none-any.whl",
        include_bytes!("../viewer/wheels/plotly-6.6.0-py3-none-any.whl"),
    ),
    (
        "narwhals-2.26.0-py3-none-any.whl",
        include_bytes!("../viewer/wheels/narwhals-2.26.0-py3-none-any.whl"),
    ),
    (
        "packaging-26.3-py3-none-any.whl",
        include_bytes!("../viewer/wheels/packaging-26.3-py3-none-any.whl"),
    ),
];

/// Locate a usable interpreter. `CNUNIFY_PYTHON` wins so a user can point at a
/// specific one on a box with several.
fn find_python() -> Result<String> {
    let mut candidates: Vec<String> = Vec::new();
    if let Ok(p) = std::env::var("CNUNIFY_PYTHON") {
        if !p.is_empty() {
            candidates.push(p);
        }
    }
    candidates.push("python3".into());
    candidates.push("python".into());

    for c in &candidates {
        let ok = Command::new(c)
            .arg("-c")
            .arg("import sys; sys.exit(0 if sys.version_info[:2] >= (3,9) else 1)")
            .status();
        if let Ok(s) = ok {
            if s.success() {
                return Ok(c.clone());
            }
        }
    }
    bail!(
        "the report needs python3 >= 3.9 on PATH, and none was found.\n\
         Set CNUNIFY_PYTHON=/path/to/python3 if it lives somewhere unusual.\n\
         (Only the interpreter is needed — Plotly ships inside this binary.)"
    )
}

/// Where the unpacked engine lives. Keyed by Plotly version so a version bump
/// lands in a fresh directory instead of mixing with the old one.
fn engine_dir() -> PathBuf {
    let base = std::env::var_os("XDG_CACHE_HOME")
        .map(PathBuf::from)
        .or_else(|| std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".cache")))
        .unwrap_or_else(std::env::temp_dir);
    base.join("cnunify")
        .join(format!("report-plotly-{PLOTLY_VERSION}"))
}

/// Unpack the embedded wheels + script, unless already done.
fn ensure_engine(py: &str) -> Result<PathBuf> {
    let dir = engine_dir();
    let lib = dir.join("lib");
    let script = dir.join("generate_report.py");
    let stamp = dir.join(".complete");

    let _ = (&lib, &script);
    if stamp.exists() && script.exists() {
        return Ok(dir);
    }

    // Unpack into a private staging directory and rename it into place, so
    // concurrent cnunify processes cannot interleave writes into a shared tree
    // and leave a half-written engine behind. Batch runs do hit this: a parallel
    // sweep starts many `report` calls at once against a cold cache.
    let parent = dir.parent().unwrap_or(Path::new("."));
    std::fs::create_dir_all(parent)
        .with_context(|| format!("creating {}", parent.display()))?;
    let staging = parent.join(format!(
        ".staging-{PLOTLY_VERSION}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&staging);
    let stage_lib = staging.join("lib");
    std::fs::create_dir_all(&stage_lib)
        .with_context(|| format!("creating report engine dir {}", stage_lib.display()))?;

    eprintln!(
        "      Unpacking bundled Plotly {PLOTLY_VERSION} → {} (first run)",
        dir.display()
    );

    // Wheels are zips; let Python unpack them so we need no zip crate and no pip.
    let wheel_dir = staging.join("wheels");
    std::fs::create_dir_all(&wheel_dir)?;
    for (name, bytes) in WHEELS {
        std::fs::write(wheel_dir.join(name), bytes).with_context(|| format!("writing {name}"))?;
    }
    let unpack = r#"
import sys, zipfile, pathlib
src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
for whl in sorted(src.glob("*.whl")):
    with zipfile.ZipFile(whl) as z:
        z.extractall(dst)
"#;
    let st = Command::new(py)
        .arg("-c")
        .arg(unpack)
        .arg(&wheel_dir)
        .arg(&stage_lib)
        .status()
        .context("running python to unpack the bundled Plotly wheels")?;
    if !st.success() {
        let _ = std::fs::remove_dir_all(&staging);
        bail!(
            "failed to unpack the bundled Plotly wheels into {}",
            stage_lib.display()
        );
    }
    let _ = std::fs::remove_dir_all(&wheel_dir);

    std::fs::write(staging.join("generate_report.py"), SCRIPT)
        .with_context(|| format!("writing {}", staging.join("generate_report.py").display()))?;
    std::fs::write(staging.join(".complete"), PLOTLY_VERSION)?;

    // Atomic publish. If another process won the race the destination already
    // exists — its copy is equally valid, so drop ours and use theirs.
    match std::fs::rename(&staging, &dir) {
        Ok(()) => {}
        Err(_) if dir.join(".complete").exists() => {
            let _ = std::fs::remove_dir_all(&staging);
        }
        Err(e) => {
            let _ = std::fs::remove_dir_all(&staging);
            return Err(e).with_context(|| format!("installing report engine to {}", dir.display()));
        }
    }
    Ok(dir)
}

/// Render `profile` to an HTML report. Returns the path written.
pub fn generate(profile: &Path, output: Option<&Path>) -> Result<PathBuf> {
    let py = find_python()?;
    let dir = ensure_engine(&py)?;

    // Decide the output path here so the caller gets it back, rather than
    // re-deriving the script's naming rule and risking the two disagreeing.
    let out = match output {
        Some(o) => o.to_path_buf(),
        None => {
            let name = profile
                .file_name()
                .map(|s| s.to_string_lossy().to_string())
                .unwrap_or_default();
            let stem = name
                .strip_suffix(".cn_profile.tsv")
                .map(|s| s.to_string())
                .unwrap_or_else(|| {
                    name.strip_suffix(".tsv").unwrap_or(&name).to_string()
                });
            profile
                .parent()
                .unwrap_or_else(|| Path::new("."))
                .join(format!("{stem}.report.html"))
        }
    };

    let status = Command::new(&py)
        .arg(dir.join("generate_report.py"))
        .arg(profile)
        .arg(&out)
        // The script announces the path on stdout; the caller does too, so drop
        // ours to avoid printing it twice. Errors still surface on stderr.
        .stdout(std::process::Stdio::null())
        .env("PYTHONPATH", dir.join("lib"))
        // Keep a user's site-packages out of the way: the pinned Plotly must win,
        // otherwise the rendering silently depends on whatever they have installed.
        .env("PYTHONNOUSERSITE", "1")
        .status()
        .context("running the Plotly report engine")?;
    if !status.success() {
        bail!("the Plotly report engine failed (see the output above)");
    }
    Ok(out)
}
