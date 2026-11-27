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

/// Locate a usable interpreter. `CNATRACE_PYTHON` wins so a user can point at a
/// specific one on a box with several.
fn find_python() -> Result<String> {
    let mut candidates: Vec<String> = Vec::new();
    if let Ok(p) = std::env::var("CNATRACE_PYTHON") {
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
         Set CNATRACE_PYTHON=/path/to/python3 if it lives somewhere unusual.\n\
         (Only the interpreter is needed — Plotly ships inside this binary.)"
    )
}

/// Fingerprint of the embedded script, so a changed renderer lands in a new
/// cache directory instead of being masked by a stale one.
///
/// This was a real, shipped bug: the cache was keyed on `PLOTLY_VERSION` alone,
/// so a box that had run any earlier release kept executing that release's
/// `generate_report.py` after upgrading the binary — every renderer fix from
/// v0.6.5 to v0.6.8 silently did nothing there, and the report still claimed the
/// new version because the version comes from the binary, not the script. Keying
/// the path on the content also avoids invalidation races: two versions running
/// side by side use different directories rather than overwriting each other.
///
/// FNV-1a, not a cryptographic hash — this guards against staleness, not tampering.
fn script_fingerprint() -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in SCRIPT.as_bytes() {
        h ^= *b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    format!("{h:016x}")
}

/// Can we actually create files under `dir`? A path existing, or `$HOME` being
/// set, does not mean it is writable — read-only home directories are normal on
/// HPC login nodes, and containers often run as a uid whose `$HOME` does not
/// exist. Probing beats assuming: the alternative is a confusing permission error
/// from deep inside the unpack.
fn is_writable(dir: &Path) -> bool {
    // An empty path is not "the current directory" for our purposes:
    // `create_dir_all("")` succeeds, which would drop the probe file — and later
    // the whole engine — into the working directory.
    if dir.as_os_str().is_empty() || std::fs::create_dir_all(dir).is_err() {
        return false;
    }
    let probe = dir.join(format!(".write-probe-{}", std::process::id()));
    match std::fs::write(&probe, b"") {
        Ok(()) => {
            let _ = std::fs::remove_file(&probe);
            true
        }
        Err(_) => false,
    }
}

/// First writable cache root. `CNATRACE_CACHE_DIR` lets a site point this at
/// shared scratch; otherwise the XDG location, then `$HOME/.cache`, then the temp
/// dir — which always works but is wiped between reboots, costing one re-unpack.
fn base_cache_dir() -> PathBuf {
    let candidates = [
        std::env::var_os("CNATRACE_CACHE_DIR").map(PathBuf::from),
        std::env::var_os("XDG_CACHE_HOME").map(PathBuf::from),
        std::env::var_os("HOME").map(|h| PathBuf::from(h).join(".cache")),
    ];
    for c in candidates.into_iter().flatten() {
        // Absolute only. `HOME=""` yields the *relative* ".cache" once joined, and
        // a relative cache root would unpack the engine into whatever directory
        // the user happened to run cnatrace from — or fail outright when that is
        // read-only, which is what containers running as a non-root uid hit.
        if c.is_absolute() && is_writable(&c) {
            return c;
        }
    }
    std::env::temp_dir()
}

/// Where the unpacked engine lives. Keyed by Plotly version *and* script content
/// so neither a version bump nor a script change can be served from a stale tree.
fn engine_dir() -> PathBuf {
    base_cache_dir().join("cnatrace").join(format!(
        "report-plotly-{PLOTLY_VERSION}-{}",
        &script_fingerprint()[..12]
    ))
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
    // concurrent cnatrace processes cannot interleave writes into a shared tree
    // and leave a half-written engine behind. Batch runs do hit this: a parallel
    // sweep starts many `report` calls at once against a cold cache.
    let parent = dir.parent().unwrap_or(Path::new("."));
    std::fs::create_dir_all(parent).with_context(|| format!("creating {}", parent.display()))?;
    let staging = parent.join(format!(
        ".staging-{PLOTLY_VERSION}-{}-{}",
        &script_fingerprint()[..12],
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
    std::fs::write(
        staging.join(".complete"),
        format!(
            "plotly {PLOTLY_VERSION}\nscript {}\ncnatrace {}\n",
            script_fingerprint(),
            env!("CARGO_PKG_VERSION")
        ),
    )?;

    // Atomic publish. If another process won the race the destination already
    // exists — its copy is equally valid, so drop ours and use theirs.
    match std::fs::rename(&staging, &dir) {
        Ok(()) => {}
        Err(_) if dir.join(".complete").exists() => {
            let _ = std::fs::remove_dir_all(&staging);
        }
        Err(e) => {
            let _ = std::fs::remove_dir_all(&staging);
            return Err(e)
                .with_context(|| format!("installing report engine to {}", dir.display()));
        }
    }
    Ok(dir)
}

/// Render `profile` to an HTML report. Returns the path written.
pub fn generate(
    profile: &Path,
    output: Option<&Path>,
    genome: Option<&str>,
    plotlyjs: &str,
) -> Result<PathBuf> {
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
                .unwrap_or_else(|| name.strip_suffix(".tsv").unwrap_or(&name).to_string());
            profile
                .parent()
                .unwrap_or_else(|| Path::new("."))
                .join(format!("{stem}.report.html"))
        }
    };

    // The resolved view the renderer draws: assembly, chromosomes, order, sex
    // chromosomes, CN buckets. Computed in render_model so both engines share one
    // implementation — deriving it again in Python is what let three v0.7.1 fixes
    // land on one engine and not the other.
    let model_path = out.with_extension("render_model.json");
    write_model(profile, genome, &model_path)?;

    let mut cmd = Command::new(&py);
    cmd.arg(dir.join("generate_report.py"))
        .arg(profile)
        .arg(&out)
        .arg("--model")
        .arg(&model_path);
    // Only forward an explicit choice. With none, the script reads `reference`
    // from run_summary.json, and stops with instructions if that is absent too.
    if let Some(g) = genome {
        cmd.arg("--genome").arg(g);
    }
    if plotlyjs != "embed" {
        cmd.arg("--plotlyjs").arg(plotlyjs);
    }
    let status = cmd
        // The script announces the path on stdout; the caller does too, so drop
        // ours to avoid printing it twice. Errors still surface on stderr.
        .stdout(std::process::Stdio::null())
        .env("PYTHONPATH", dir.join("lib"))
        // Keep a user's site-packages out of the way: the pinned Plotly must win,
        // otherwise the rendering silently depends on whatever they have installed.
        .env("PYTHONNOUSERSITE", "1")
        // Label the report with the build that produced it. A report from another
        // machine is otherwise impossible to tie to a version, which is the first
        // thing you need when two runs disagree.
        .env("CNATRACE_VERSION", env!("CARGO_PKG_VERSION"))
        .status()
        .context("running the Plotly report engine")?;
    if !status.success() {
        bail!("the Plotly report engine failed (see the output above)");
    }
    // The model is an implementation detail of the handoff, not an output.
    let _ = std::fs::remove_file(&model_path);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn engine_dir_is_keyed_on_script_content() {
        // Regression: the cache was keyed on PLOTLY_VERSION alone, so a machine
        // that had run an older release kept executing its generate_report.py
        // after upgrading — every renderer fix silently did nothing there.
        let fp = script_fingerprint();
        let dir = engine_dir();
        let name = dir.file_name().unwrap().to_string_lossy().to_string();
        assert!(
            name.contains(PLOTLY_VERSION),
            "{name} should pin the Plotly version"
        );
        assert!(
            name.contains(&fp[..12]),
            "{name} should pin the script fingerprint"
        );
    }

    #[test]
    fn cache_root_skips_an_unwritable_home() {
        let tmp = tempfile::tempdir().unwrap();
        let readonly = tmp.path().join("ro");
        std::fs::create_dir_all(&readonly).unwrap();
        let mut perm = std::fs::metadata(&readonly).unwrap().permissions();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            perm.set_mode(0o500); // r-x: exists, but nothing can be created in it
        }
        std::fs::set_permissions(&readonly, perm).unwrap();
        assert!(
            !is_writable(&readonly.join("sub")),
            "read-only dir must not pass the probe"
        );

        let good = tmp.path().join("good");
        assert!(
            is_writable(&good),
            "a creatable dir must pass and be created"
        );
        assert!(good.is_dir());
    }

    #[test]
    fn relative_cache_roots_are_rejected() {
        // `HOME=""` -> PathBuf::from("").join(".cache") == ".cache".
        let from_empty_home = PathBuf::from("").join(".cache");
        assert!(
            !from_empty_home.is_absolute(),
            "an empty HOME must produce a path base_cache_dir() rejects"
        );
        // And with a nonsense HOME the fallback must still be usable.
        assert!(base_cache_dir().is_absolute());
    }

    #[test]
    fn empty_path_is_never_writable() {
        // A set-but-empty env var must not resolve to the working directory:
        // `create_dir_all("")` succeeds, so without this guard the engine would
        // unpack into wherever the user happened to run cnatrace.
        assert!(!is_writable(Path::new("")));
        assert!(!Path::new(".write-probe-0").exists());
    }

    #[test]
    fn fingerprint_is_stable_and_content_sensitive() {
        assert_eq!(script_fingerprint(), script_fingerprint());
        let mut h: u64 = 0xcbf2_9ce4_8422_2325;
        for b in b"a-different-script" {
            h ^= *b as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
        assert_ne!(script_fingerprint(), format!("{h:016x}"));
    }
}

/// Resolve the profile and write the render model the Python renderer consumes.
fn write_model(profile: &Path, genome: Option<&str>, to: &Path) -> Result<()> {
    let segments = crate::io::read_cn_calls(profile)
        .with_context(|| format!("reading {}", profile.display()))?;

    // Same lookup order as the renderers: <stem>.run_summary.json belongs to this
    // profile, the bare name is the shared pre-v0.7.1 fallback.
    let dir = profile.parent().unwrap_or(Path::new("."));
    let fname = profile
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    let stem = fname
        .strip_suffix(".cn_profile.tsv")
        .or_else(|| fname.strip_suffix(".tsv"))
        .unwrap_or(fname);
    let summary_path = {
        let per_sample = dir.join(format!("{stem}.run_summary.json"));
        if per_sample.exists() {
            per_sample
        } else {
            dir.join("run_summary.json")
        }
    };
    let summary: Option<serde_json::Value> = std::fs::read_to_string(&summary_path)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok());
    let sstr = |k: &str| -> String {
        summary
            .as_ref()
            .and_then(|v| v.get(k))
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string()
    };
    let recorded: Vec<(String, u64)> = summary
        .as_ref()
        .and_then(|s| s.get("chrom_lengths"))
        .and_then(|v| v.as_object())
        .map(|m| {
            m.iter()
                .filter_map(|(k, v)| v.as_u64().map(|n| (k.clone(), n)))
                .collect()
        })
        .unwrap_or_default();

    let model = crate::render_model::build(
        &segments,
        &recorded,
        &format!("{} {}", sstr("reference"), sstr("fasta")),
        &sstr("reference"),
        genome,
    )?;
    // Not printed here: the renderer emits the model's warnings, and doing it in
    // both places prints every warning twice.
    std::fs::write(to, serde_json::to_string(&model)?)
        .with_context(|| format!("writing {}", to.display()))?;
    Ok(())
}
