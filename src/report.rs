//! `cnunify report` — generate a self-contained interactive HTML report from a
//! cn_profile.tsv, with zero external dependencies (no Python, no Plotly).
//!
//! Reads the segment profile (and, if present alongside it, the per-bin file and
//! run_summary.json), and writes a single offline HTML file: a genome-wide
//! copy-number plot (canvas), a genome-coverage-by-CN-state bar, run metadata,
//! and the reconstructed run command. Faithful to viewer/generate_report.py but
//! rendered with a small inline canvas script instead of a bundled Plotly.

use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};

use serde_json::json;

use crate::io::{self, CnCall, CorrectedBin};

// Standard chromosomes + sizes. Species chosen from the run's reference field.
fn norm_chrom(c: &str) -> String {
    if c.starts_with("chr") {
        c.to_string()
    } else {
        format!("chr{c}")
    }
}

/// Segment CN → color-key used by both the plot and the coverage bar.
/// 0 hom-del · 1 del · 2 normal · 3 gain · 4 amp.
fn cn_key(cn: i32) -> u8 {
    if cn <= 0 {
        0
    } else if cn == 1 {
        1
    } else if cn == 2 {
        2
    } else if cn <= 4 {
        3
    } else {
        4
    }
}

fn fmt_bp(bp: u64) -> String {
    if bp >= 1_000_000 {
        format!("{:.1} Mb", bp as f64 / 1e6)
    } else if bp >= 1_000 {
        format!("{:.0} kb", bp as f64 / 1e3)
    } else {
        format!("{bp} bp")
    }
}

/// Generate the report. Returns the path written.
pub fn generate(
    profile_path: &str,
    output: Option<&str>,
    genome_opt: Option<&str>,
) -> Result<PathBuf> {
    let profile = PathBuf::from(profile_path);
    let dir = profile.parent().unwrap_or(Path::new(".")).to_path_buf();
    let fname = profile
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("sample");
    let stem = fname
        .strip_suffix(".cn_profile.tsv")
        .or_else(|| fname.strip_suffix(".tsv"))
        .unwrap_or(fname)
        .to_string();

    let out_path = match output {
        Some(o) => PathBuf::from(o),
        None => dir.join(format!("{stem}.report.html")),
    };

    let segments: Vec<CnCall> =
        io::read_cn_calls(&profile).with_context(|| format!("reading {}", profile.display()))?;

    let bins_path = dir.join(format!("{stem}.cn_bins.tsv"));
    let bins: Vec<CorrectedBin> = if bins_path.exists() {
        io::read_corrected(&bins_path).unwrap_or_default()
    } else {
        Vec::new()
    };

    // `<stem>.run_summary.json` belongs to this profile; the bare name is what runs
    // before v0.7.1 wrote and is shared by every sample in the directory, so it is
    // the fallback. Preferring it would hand this profile another sample's metadata
    // and chromosome lengths. Same order as the Plotly engine.
    let summary_path = {
        let per_sample = dir.join(format!("{stem}.run_summary.json"));
        if per_sample.exists() {
            per_sample
        } else {
            dir.join("run_summary.json")
        }
    };
    let summary: Option<serde_json::Value> = fs::read_to_string(&summary_path)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok());
    let sget = |k: &str| -> Option<serde_json::Value> {
        summary
            .as_ref()
            .and_then(|m| m.get(k).cloned())
            .filter(|v| !v.is_null())
    };
    let sstr = |k: &str| -> String {
        match sget(k) {
            Some(serde_json::Value::String(s)) => s,
            Some(v) => v.to_string(),
            None => String::new(),
        }
    };

    let sample_name = {
        let s = sstr("sample_id");
        if s.is_empty() {
            stem.clone()
        } else {
            s
        }
    };

    // Assembly from --genome, else the run's reference/fasta field. Never guessed:
    // an empty hint used to fall through to HUMAN, which silently laid mouse
    // samples out on human chromosomes — same defect as the Plotly engine had, and
    // not visibly wrong (CN=2 reads 48.26% instead of 54.68% on a real mm10 WGS
    // sample). Matches the Plotly path so both engines refuse the same inputs.
    // Lengths recorded by the run are authoritative and cover any genome, so they
    // are read *before* the assembly name is resolved — a name that matches no
    // built-in table must not veto a profile that carries its own lengths. This is
    // what lets a rat or wheat profile render at all.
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

    // Every genome judgement — assembly, which sequences are chromosomes, their
    // order, which are sex chromosomes, and the CN buckets — is made once in
    // render_model and shared with the Plotly engine. This used to be a second
    // implementation, and it drifted three times in this release alone.
    let model = crate::render_model::build(
        &segments,
        &recorded,
        &format!("{} {}", sstr("reference"), sstr("fasta")),
        &sstr("reference"),
        genome_opt,
    )?;
    let assembly = model.assembly.clone();
    let is_mouse = assembly.starts_with("mm");
    let owned: Vec<(String, u64)> = model
        .chromosomes
        .iter()
        .map(|c| (c.name.clone(), c.length))
        .collect();
    let order: Vec<&str> = owned.iter().map(|(c, _)| c.as_str()).collect();
    let sizes = |c: &str| {
        owned
            .iter()
            .find(|(n, _)| n == c)
            .map(|(_, s)| *s)
            .unwrap_or(0)
    };
    let sex_chrom: Option<String> = model.primary_sex_chromosome.clone();
    for w in &model.warnings {
        eprintln!("WARNING: {w}");
    }
    let sex_legend = {
        let names = model.sex_chromosomes.clone();
        if names.is_empty() {
            "sex chromosome at CN&lt;2".to_string()
        } else {
            format!("{} at CN&lt;2", names.join(", "))
        }
    };

    // Which chromosomes are actually present, in canonical order → x offsets.
    let present: std::collections::HashSet<String> =
        segments.iter().map(|s| norm_chrom(&s.chrom)).collect();
    let used: Vec<&str> = order
        .iter()
        .copied()
        .filter(|c| present.contains(*c))
        .collect();
    let mut offset = std::collections::HashMap::new();
    let mut cum: u64 = 0;
    for c in &used {
        offset.insert(c.to_string(), cum);
        cum += sizes(c);
    }
    let genome_len = cum;

    // y-range from bins + segments. Bins with no usable coverage (assembly gaps,
    // repeats filtered out by --min-mapq, an absent chrY) carry the -5.0 sentinel.
    // They ARE plotted — as a floor line, matching the Plotly report — but they must
    // not drive the range, so derive the range from real values and extend afterwards.
    let mut ys: Vec<f64> = Vec::new();
    let mut has_sentinel = false;
    for b in &bins {
        if !offset.contains_key(&norm_chrom(&b.chrom)) {
            continue;
        }
        if b.log2_ratio <= -5.0 {
            has_sentinel = true;
        } else if b.log2_ratio < 20.0 {
            ys.push(b.log2_ratio);
        }
    }
    for s in &segments {
        if s.log2_ratio > -5.0 && s.log2_ratio < 20.0 {
            ys.push(s.log2_ratio);
        }
    }
    let y_max = ys.iter().cloned().fold(f64::MIN, f64::max);
    let y_min = ys.iter().cloned().fold(f64::MAX, f64::min);
    let y_max = if ys.is_empty() {
        2.5
    } else {
        (y_max + 0.5).max(2.0)
    };
    let y_min = if ys.is_empty() {
        -2.0
    } else {
        (y_min - 0.3).max(-5.0)
    };
    // Leave headroom so the no-coverage floor line is visible instead of clipped.
    let y_min = if has_sentinel { y_min.min(-5.2) } else { y_min };

    // ── coverage-by-CN-state, computed once in render_model ──
    let cn_dist = model.cn_pct;
    let chrx_loss = cn_dist[2];

    // ── data payload for the canvas renderer ──
    let chroms_json: Vec<_> = used
        .iter()
        .map(|c| {
            json!({
                "name": c.trim_start_matches("chr"),
                "x0": offset[*c], "x1": offset[*c] + sizes(c),
            })
        })
        .collect();
    let bins_json: Vec<[f64; 2]> = bins
        .iter()
        .filter_map(|b| {
            let c = norm_chrom(&b.chrom);
            offset
                .get(&c)
                .map(|o| [(*o + (b.start + b.end) / 2) as f64, b.log2_ratio])
        })
        .collect();
    let segs_json: Vec<serde_json::Value> = segments
        .iter()
        .filter_map(|s| {
            let c = norm_chrom(&s.chrom);
            offset.get(&c).map(|o| {
                json!({
                    "x0": *o + s.start, "x1": *o + s.end, "y": s.log2_ratio,
                    "k": cn_key(s.cn_state), "cn": s.cn_state,
                    "lab": format!("{}:{}-{}", c, s.start, s.end),
                })
            })
        })
        .collect();
    let data = json!({
        "chroms": chroms_json, "genomeLen": genome_len,
        "yMin": y_min, "yMax": y_max,
        "bins": bins_json, "segs": segs_json,
    });
    let data_str = serde_json::to_string(&data)?;

    // ── coverage bar + legend (HTML) ──
    // One bucket per colour of the genome figure, in the figure's palette.
    let bar_defs: [(usize, &str, &str); 10] = [
        (0, "#2166ac", "Hom. deletion, autosomal (CN 0)"),
        (1, "#92c5de", "Deletion, autosomal (CN 1)"),
        (2, "#a78bfa", sex_legend.as_str()),
        (3, "#9ca3af", "Normal (CN 2)"),
        (4, "#fddbc7", "Gain (CN 3)"),
        (8, "#f4a582", "Gain (CN 4)"),
        (5, "#d6604d", "Amplification (CN 5–7)"),
        (9, "#b2182b", "Amplification (≥ 8 copies)"),
        (6, "#e5e7eb", "Uncalled / unmappable"),
        (7, "#6b7280", "Masked (blacklisted, not evidence)"),
    ];
    let mut bar = String::new();
    let mut leg = String::new();
    for (b, col, lbl) in bar_defs {
        let p = cn_dist[b];
        if p < 0.05 {
            continue;
        }
        let label = if p > 3.0 {
            format!("{p:.1}%")
        } else {
            String::new()
        };
        // Dark text on the light fills, or the percentage disappears.
        let txt = if matches!(b, 1 | 4 | 6 | 8) {
            "#374151"
        } else {
            "#fff"
        };
        bar.push_str(&format!(
            "<div class=\"cn-seg\" style=\"width:{p:.3}%;background:{col};color:{txt}\" title=\"{lbl}: {p:.2}%\">{label}</div>"
        ));
        leg.push_str(&format!(
            "<div class=\"cn-li\"><div class=\"cn-swatch\" style=\"background:{col}\"></div>{lbl} — {p:.1}%</div>"
        ));
    }
    let mut notes = String::new();
    // A report without the bin layer looks complete — the segment line is still
    // there — so say so. Same note as the Plotly engine.
    if bins.is_empty() {
        notes.push_str(&format!(
            "<div class=\"cn-note\">ⓘ <b>Bin-level detail not shown</b>: <code>{stem}.cn_bins.tsv</code> \
             was not found beside this profile, so the plot shows segment calls only and the \
             scatter they were derived from is absent. Re-run without <code>--no-output-bins</code> \
             to include it (per-bin output is on by default from v0.7.1).</div>"
        ));
    }
    if chrx_loss > 5.0 {
        // Describe, do not diagnose. A single X and a real deletion look identical
        // in copy number alone; sex is not inferred from the data.
        let sx = sex_chrom.as_deref().unwrap_or("sex chromosome");
        notes.push_str(&format!(
            "<div class=\"cn-note\">ⓘ <b>{sx} (purple)</b>: {chrx_loss:.1}% of the reference is \
             {sx} called below CN 2, counted separately from autosomal deletions. Consistent with a \
             single copy (a hemizygous sample, or loss of one copy) when it spans the whole \
             chromosome; anything focal is a deletion like any other.</div>"
        ));
    }
    let chry = if is_mouse {
        "<b>mm10 chrY</b>: mouse chrY is &gt;95% ampliconic repeats and heterochromatin — no unique alignments, so all bins hit the log₂ = −5 floor and are excluded from this plot."
    } else {
        "<b>chrY</b>: the large non-recombining, repetitive region is mostly unmappable, so those bins are excluded from this plot."
    };
    notes.push_str(&format!("<div class=\"cn-note\">ⓘ {chry}</div>"));

    // ── run metadata + reconstructed command ──
    let n_seg = segments.len();
    let n_bins = bins.len();
    let assay = sstr("assay");
    let reference = sstr("reference");
    let method = {
        let m = sstr("method_used");
        if m.is_empty() {
            sstr("method")
        } else {
            m
        }
    };
    let bin_size = sget("bin_size").and_then(|v| v.as_u64());
    let mut meta = String::new();
    let mut push_row = |l: &str, v: &str| {
        meta.push_str(&format!(
            "<tr><td class=\"ml\">{l}</td><td class=\"mv\">{v}</td></tr>"
        ))
    };
    if !assay.is_empty() {
        push_row("Assay", &assay);
    }
    if !reference.is_empty() {
        push_row("Reference", &reference);
    }
    if let Some(bs) = bin_size {
        push_row("Bin size", &fmt_bp(bs));
    }
    if !method.is_empty() {
        let mut note = String::new();
        if sget("gc_skipped_due_to_weak_bias").and_then(|v| v.as_bool()) == Some(true) {
            note = format!(
                " <span class=\"badge\">GC skipped (r²={:.4})</span>",
                sget("gc_bias_r2").and_then(|v| v.as_f64()).unwrap_or(0.0)
            );
        } else if let Some(r2) = sget("gc_bias_r2").and_then(|v| v.as_f64()) {
            note = format!(" <span class=\"badge\">r²={r2:.4}</span>");
        }
        push_row("GC correction", &format!("{method}{note}"));
    }
    if let Some(rt) = sget("runtime_total_s").and_then(|v| v.as_f64()) {
        push_row("Runtime", &format!("{rt:.1} s"));
    }
    // Which mask, if any. "Masked" is only meaningful next to the panel that defined
    // it, so a masked report that does not name its mask cannot be interpreted — and
    // the md5 is there so a reader can identify the panel rather than trust a filename.
    let mask_file = sstr("mask_file");
    if !mask_file.is_empty() {
        let md5 = {
            let m = sstr("mask_md5");
            if m.is_empty() {
                String::new()
            } else {
                format!(" <span class=\"badge\">{}</span>", &m[..m.len().min(8)])
            }
        };
        let frac = sget("masked_frac")
            .and_then(|v| v.as_f64())
            .map(|f| format!(" — {:.2}% of bins", f * 100.0))
            .unwrap_or_default();
        push_row(
            "Mask",
            &format!("{}{}{}", html_escape(&mask_file), md5, frac),
        );
    }
    push_row("Segments", &format!("{n_seg}"));
    if n_bins > 0 {
        push_row("Bins", &format!("{n_bins}"));
    }
    // Which build wrote this report. Without it a report from another machine cannot
    // be tied to a version, which is exactly what you need when results disagree.
    push_row("cnunify version", env!("CARGO_PKG_VERSION"));

    let mut cmd_html = String::new();
    if summary.is_some() {
        let input_path = sstr("input_path");
        let input_type = {
            let t = sstr("input_type");
            if t.is_empty() {
                "bam".into()
            } else {
                t
            }
        };
        let flag = match input_type.as_str() {
            "cool" => "--cool",
            "hic" => "--hic",
            _ => "--bam",
        };
        let mut parts = vec!["cnunify run".to_string()];
        if !input_path.is_empty() {
            parts.push(format!("  {flag} {input_path}"));
        }
        let fasta = sstr("fasta");
        if !fasta.is_empty() {
            parts.push(format!("  --fasta {fasta}"));
        }
        if !assay.is_empty() {
            parts.push(format!("  --assay {assay}"));
        }
        if let Some(bs) = bin_size {
            parts.push(format!("  --bin-size {bs}"));
        }
        // --min-mapq changes the result materially (it decides which reads are
        // counted at all), so a command that omits it does not reproduce the run.
        if let Some(mq) = sget("min_mapq").and_then(|v| v.as_u64()) {
            if mq > 0 {
                parts.push(format!("  --min-mapq {mq}"));
            }
        }
        if !method.is_empty() && method != "auto" && method != "none" {
            parts.push(format!("  --gc-method {method}"));
        }
        if n_bins > 0 {
            parts.push("  --output-bins".into());
        }
        let out = sstr("output_profile");
        if !out.is_empty() {
            parts.push(format!("  --output {out}"));
        }
        let cmd = parts.join(" \\\n");
        cmd_html = format!("<div class=\"card\"><div class=\"card-title\">Run command</div><pre class=\"cmd-block\">{}</pre></div>", html_escape(&cmd));
    }

    let bins_stat = if n_bins > 0 {
        format!("<div class=\"sc\"><div class=\"sc-label\">Bins</div><div class=\"sc-value\">{n_bins}</div></div>")
    } else {
        String::new()
    };
    let meta_card = if meta.is_empty() {
        String::new()
    } else {
        format!("<div class=\"card\"><div class=\"card-title\">Run metadata</div><table class=\"meta-table\">{meta}</table></div>")
    };

    let html = format!(
        "{head}{style}{head_end}\n<div class=\"hdr\"><div class=\"hdr-logo\"><span>CNA</span>Trace</div>\
<div><div class=\"hdr-title\">{name}</div><div class=\"hdr-sub\">Copy-number profile report</div></div></div>\n\
<div class=\"wrap\">\n\
  <div class=\"stats\"><div class=\"sc\"><div class=\"sc-label\">CBS Segments</div><div class=\"sc-value\">{nseg}</div></div>{bins_stat}</div>\n\
  <div class=\"card\"><div class=\"card-title\">Genome-wide CN profile</div>\
<div class=\"plot-wrap\"><canvas id=\"cn\"></canvas><div id=\"tt\" class=\"tt\"></div></div>\
<div class=\"cn-legend plot-leg\">\
<div class=\"cn-li\"><span class=\"ln\" style=\"background:#9ca3af\"></span>CN=2 Normal</div>\
<div class=\"cn-li\"><span class=\"ln\" style=\"background:#f87171\"></span>CN=3–4 Gain</div>\
<div class=\"cn-li\"><span class=\"ln\" style=\"background:#93c5fd\"></span>CN=1 Deletion</div>\
<div class=\"cn-li\"><span class=\"ln\" style=\"background:#1d4ed8\"></span>CN=0 Hom. del</div>\
<div class=\"cn-li\"><span class=\"ln\" style=\"background:#b91c1c\"></span>CN≥5 Amp</div></div></div>\n\
  <div class=\"card\"><div class=\"card-title\">Genome coverage by CN state — % of total reference (chr1–chrY, no assembly contigs)</div>\
<div class=\"cn-bar\">{bar}</div><div class=\"cn-legend\">{leg}</div>{notes}</div>\n\
  {cmd_html}\n  {meta_card}\n\
</div>\n<div class=\"footer\">Generated by cnunify — CNATrace</div>\n\
<script>const DATA={data};</script>\n<script>{js}</script>\n</body></html>",
        head = HEAD, style = STYLE, head_end = HEAD_END,
        name = html_escape(&sample_name), nseg = n_seg, bins_stat = bins_stat,
        bar = bar, leg = leg, notes = notes, cmd_html = cmd_html, meta_card = meta_card,
        data = data_str, js = RENDER_JS,
    );

    fs::write(&out_path, html).with_context(|| format!("writing {}", out_path.display()))?;
    Ok(out_path)
}

fn html_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

const HEAD: &str = "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"UTF-8\">\
<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>CNATrace report</title>";

const STYLE: &str = "<style>\
*,*::before,*::after{box-sizing:border-box;margin:0;padding:0}\
body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;background:#f5f6fa;color:#212529;font-size:14px}\
.hdr{background:#343a40;color:#fff;padding:14px 32px;display:flex;align-items:center;gap:16px}\
.hdr-logo{font-size:18px;font-weight:700;letter-spacing:.5px;color:#adb5bd}.hdr-logo span{color:#fff}\
.hdr-title{font-size:15px;font-weight:600}.hdr-sub{font-size:12px;color:#adb5bd;margin-top:2px}\
.wrap{max-width:1400px;margin:0 auto;padding:24px 32px}\
.stats{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:20px}\
.sc{background:#fff;border:1px solid #dee2e6;border-radius:6px;padding:12px 18px;min-width:120px}\
.sc-label{font-size:11px;color:#6c757d;text-transform:uppercase;letter-spacing:.5px}\
.sc-value{font-size:22px;font-weight:700;margin-top:2px}\
.card{background:#fff;border:1px solid #dee2e6;border-radius:6px;padding:16px;margin-bottom:20px}\
.card-title{font-size:13px;font-weight:600;color:#495057;margin-bottom:10px}\
.plot-wrap{position:relative;width:100%}\
canvas#cn{width:100%;height:380px;display:block}\
.tt{position:absolute;pointer-events:none;background:#212529;color:#fff;font-size:12px;padding:6px 9px;border-radius:5px;opacity:0;transition:opacity .08s;white-space:nowrap;z-index:5;transform:translate(-50%,-120%)}\
.meta-table{border-collapse:collapse;width:100%;font-size:13px}\
.meta-table td{padding:6px 12px;border-bottom:1px solid #f0f0f0}\
.ml{color:#6c757d;white-space:nowrap;width:160px}.mv{color:#212529;font-weight:500}\
.badge{background:#e9ecef;color:#495057;font-size:11px;padding:1px 6px;border-radius:3px}\
.cn-bar{display:flex;height:28px;border-radius:4px;overflow:hidden;width:100%;margin-top:6px}\
.cn-seg{display:flex;align-items:center;justify-content:center;font-size:11px;font-weight:600;min-width:0;overflow:hidden;white-space:nowrap}\
.cn-legend{display:flex;gap:16px;flex-wrap:wrap;margin-top:10px;font-size:12px;color:#495057}\
.cn-li{display:flex;align-items:center;gap:5px}\
.cn-swatch{width:12px;height:12px;border-radius:2px;flex-shrink:0}\
.plot-leg{margin-top:10px;padding-top:8px;border-top:1px solid #f0f0f0}\
.ln{display:inline-block;width:18px;height:4px;border-radius:2px}\
.cn-note{margin-top:8px;font-size:11.5px;color:#6c757d;line-height:1.5;border-left:3px solid #dee2e6;padding-left:8px}\
.cmd-block{background:#f8f9fa;font-family:ui-monospace,Menlo,Consolas,monospace;font-size:12.5px;line-height:1.7;padding:14px 18px;border-radius:6px;border:1px solid #dee2e6;overflow-x:auto;white-space:pre}\
.footer{font-size:11px;color:#adb5bd;text-align:center;padding:20px 0}\
</style>";

const HEAD_END: &str = "</head><body>";

const RENDER_JS: &str = r#"
(function(){
  const COL=['#1d4ed8','#93c5fd','#9ca3af','#f87171','#b91c1c']; // by seg key
  const cv=document.getElementById('cn'), tt=document.getElementById('tt');
  const ctx=cv.getContext('2d');
  const M={l:56,r:16,t:14,b:34};
  let W=0,H=0;
  function sx(gx,w){return M.l+(gx/DATA.genomeLen)*(w-M.l-M.r);}
  function sy(v,h){return M.t+(DATA.yMax-v)/(DATA.yMax-DATA.yMin)*(h-M.t-M.b);}
  function draw(){
    const dpr=window.devicePixelRatio||1;
    W=cv.clientWidth; H=cv.clientHeight;
    cv.width=W*dpr; cv.height=H*dpr; ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.clearRect(0,0,W,H);
    // chrom bands + labels
    ctx.font='10px system-ui,sans-serif'; ctx.textAlign='center';
    DATA.chroms.forEach((c,i)=>{
      const x0=sx(c.x0,W), x1=sx(c.x1,W);
      if(i%2===1){ctx.fillStyle='rgba(0,0,0,0.04)';ctx.fillRect(x0,M.t,x1-x0,H-M.t-M.b);}
      ctx.fillStyle='#868e96'; ctx.fillText(c.name,(x0+x1)/2,H-M.b+14);
    });
    // y grid + labels
    ctx.textAlign='right'; ctx.strokeStyle='#f0f0f0'; ctx.fillStyle='#868e96'; ctx.lineWidth=1;
    for(let v=Math.ceil(DATA.yMin);v<=Math.floor(DATA.yMax);v++){
      const y=sy(v,H);
      ctx.beginPath();ctx.moveTo(M.l,y);ctx.lineTo(W-M.r,y);ctx.stroke();
      ctx.fillText(v,M.l-6,y+3);
    }
    // zero line
    const yz=sy(0,H); ctx.strokeStyle='#adb5bd'; ctx.setLineDash([3,3]);
    ctx.beginPath();ctx.moveTo(M.l,yz);ctx.lineTo(W-M.r,yz);ctx.stroke(); ctx.setLineDash([]);
    // bins
    ctx.fillStyle='rgba(156,163,175,0.45)';
    for(const b of DATA.bins){const x=sx(b[0],W),y=sy(b[1],H);ctx.beginPath();ctx.arc(x,y,1.2,0,6.283);ctx.fill();}
    // segments
    ctx.lineWidth=3.2; ctx.lineCap='round';
    for(const s of DATA.segs){ctx.strokeStyle=COL[s.k];const y=sy(s.y,H);
      ctx.beginPath();ctx.moveTo(sx(s.x0,W),y);ctx.lineTo(sx(s.x1,W),y);ctx.stroke();}
    // y axis title
    ctx.save();ctx.translate(14,(H)/2);ctx.rotate(-Math.PI/2);ctx.textAlign='center';
    ctx.fillStyle='#495057';ctx.font='11px system-ui,sans-serif';ctx.fillText('log₂ ratio',0,0);ctx.restore();
  }
  function invx(px){return (px-M.l)/(W-M.l-M.r)*DATA.genomeLen;}
  cv.addEventListener('mousemove',e=>{
    const r=cv.getBoundingClientRect(), mx=e.clientX-r.left, gx=invx(mx);
    let hit=null;
    for(const s of DATA.segs){if(gx>=s.x0&&gx<=s.x1){hit=s;break;}}
    if(hit){tt.style.opacity=1;tt.style.left=mx+'px';tt.style.top=sy(hit.y,H)+'px';
      tt.innerHTML=hit.lab+' &middot; CN='+hit.cn+' &middot; log₂='+hit.y.toFixed(3);}
    else{tt.style.opacity=0;}
  });
  cv.addEventListener('mouseleave',()=>tt.style.opacity=0);
  draw(); let t; window.addEventListener('resize',()=>{clearTimeout(t);t=setTimeout(draw,120);});
})();
"#;

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn generate_writes_self_contained_html() {
        let dir = std::env::temp_dir().join(format!("cnrep_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let prof = dir.join("S.cn_profile.tsv");
        let mut f = std::fs::File::create(&prof).unwrap();
        writeln!(f, "chrom\tstart\tend\tlog2_ratio\tcn_state").unwrap();
        writeln!(f, "chr5\t0\t40000000\t2.3\t5").unwrap();
        writeln!(f, "chr5\t40000000\t151834684\t0.0\t2").unwrap();
        writeln!(f, "chr15\t85000000\t104043685\t1.4\t4").unwrap();
        drop(f);

        // mm10 coordinates (chr5 ends at 151,834,684), and no run_summary.json
        // alongside — so the assembly has to be stated rather than guessed.
        let out = generate(prof.to_str().unwrap(), None, Some("mm10")).unwrap();
        let html = std::fs::read_to_string(&out).unwrap();
        assert!(html.starts_with("<!DOCTYPE html>"));
        assert!(html.ends_with("</html>"));
        assert!(html.contains("Genome-wide CN profile"));
        assert!(html.contains("const DATA="));
        assert!(html.contains("Amplification"));
        // self-contained + Python-free: no external fetch, no plotly
        assert!(!html.contains("http://"), "no external http");
        assert!(!html.contains("https://"), "no external https");
        assert!(
            !html.to_lowercase().contains("plotly"),
            "no plotly dependency"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The canvas engine had the same assembly bugs as the Plotly one, found later:
    /// it knew only two tables, so hg19 was drawn on hg38 lengths (a fully diploid
    /// hg19 profile read CN=2 = 100.24%), and it ignored recorded chromosome
    /// lengths entirely, so no other genome could render at all.
    #[test]
    fn selection_matches_the_plotly_engine() {
        let fly = vec![
            ("chr2L".to_string(), 23_513_712u64),
            ("chr2R".to_string(), 25_286_936),
            ("chr3L".to_string(), 28_110_227),
            ("chr3R".to_string(), 32_079_331),
            ("chr4".to_string(), 1_348_131),
            ("chrX".to_string(), 23_542_271),
            ("chrY".to_string(), 3_667_352),
            ("chrM".to_string(), 19_524),
            ("211000022278279".to_string(), 12_714),
        ];
        let got: Vec<String> = crate::genome::plot_chromosomes(&fly)
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        assert_eq!(
            got,
            ["chr2L", "chr2R", "chr3L", "chr3R", "chr4", "chrX", "chrY"]
        );

        // Roman numerals, and the chrX ambiguity: 10 in yeast, sex chromosome in worm.
        let yeast: Vec<(String, u64)> = [
            ("chrI", 230_218u64),
            ("chrII", 813_184),
            ("chrIX", 439_888),
            ("chrX", 745_751),
            ("chrXI", 666_816),
            ("chrXVI", 948_066),
        ]
        .iter()
        .map(|(n, l)| (n.to_string(), *l))
        .collect();
        let order: Vec<String> = crate::genome::plot_chromosomes(&yeast)
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        assert_eq!(order, ["chrI", "chrII", "chrIX", "chrX", "chrXI", "chrXVI"]);
        let refs: Vec<&str> = order.iter().map(|s| s.as_str()).collect();
        assert_eq!(
            crate::genome::primary_sex_chromosome(&refs),
            None,
            "yeast chrX is chromosome 10"
        );

        let worm: Vec<(String, u64)> = [
            ("chrI", 15_072_434u64),
            ("chrV", 20_924_180),
            ("chrX", 17_718_942),
        ]
        .iter()
        .map(|(n, l)| (n.to_string(), *l))
        .collect();
        let order: Vec<String> = crate::genome::plot_chromosomes(&worm)
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        assert_eq!(order.last().unwrap(), "chrX");
        let refs: Vec<&str> = order.iter().map(|s| s.as_str()).collect();
        assert_eq!(
            crate::genome::primary_sex_chromosome(&refs).as_deref(),
            Some("chrX")
        );

        // Birds are ZW.
        let bird: Vec<(String, u64)> = [
            ("chr1", 197_608_386u64),
            ("chrZ", 82_529_921),
            ("chrW", 6_813_114),
        ]
        .iter()
        .map(|(n, l)| (n.to_string(), *l))
        .collect();
        let order: Vec<String> = crate::genome::plot_chromosomes(&bird)
            .into_iter()
            .map(|(n, _)| n)
            .collect();
        let refs: Vec<&str> = order.iter().map(|s| s.as_str()).collect();
        assert_eq!(
            crate::genome::primary_sex_chromosome(&refs).as_deref(),
            Some("chrZ")
        );
    }

    #[test]
    fn every_sex_chromosome_is_bucketed_not_just_the_primary() {
        // chrY is hemizygous just as chrX is; counting it as an autosomal deletion
        // mis-scored 8.1% of a male human profile.
        let human = ["chr1", "chr2", "chrX", "chrY"];
        assert_eq!(crate::genome::sex_chromosomes(&human), vec!["chrX", "chrY"]);
        let bird = ["chr1", "chrZ", "chrW"];
        assert_eq!(crate::genome::sex_chromosomes(&bird), vec!["chrZ", "chrW"]);
        // Yeast has neither — chrX there is chromosome 10.
        let yeast = ["chrI", "chrX", "chrXI", "chrXVI"];
        assert!(crate::genome::sex_chromosomes(&yeast).is_empty());
    }

    #[test]
    fn hg19_is_not_drawn_on_hg38_lengths() {
        let hg19_chr1 = crate::genome::HG19
            .iter()
            .find(|(c, _)| *c == "chr1")
            .unwrap()
            .1;
        let hg38_chr1 = crate::genome::HUMAN
            .iter()
            .find(|(c, _)| *c == "chr1")
            .unwrap()
            .1;
        assert_eq!(hg19_chr1, 249_250_621);
        assert_ne!(hg19_chr1, hg38_chr1);
        let mm9_chr1 = crate::genome::MM9
            .iter()
            .find(|(c, _)| *c == "chr1")
            .unwrap()
            .1;
        let mm10_chr1 = crate::genome::MOUSE
            .iter()
            .find(|(c, _)| *c == "chr1")
            .unwrap()
            .1;
        assert_ne!(mm9_chr1, mm10_chr1);
    }

    #[test]
    fn rust_engine_refuses_to_guess_the_genome() {
        // Regression: with no reference hint this engine fell through to HUMAN and
        // drew mouse data on human chromosomes — 48.26% CN=2 instead of 54.68% on a
        // real mm10 WGS sample, with nothing on screen to say so. The Plotly engine
        // was fixed in v0.7.0; this path was missed.
        let dir = tempfile::tempdir().unwrap();
        let prof = dir.path().join("S.cn_profile.tsv");
        let mut f = std::fs::File::create(&prof).unwrap();
        writeln!(f, "chrom\tstart\tend\tlog2_ratio\tcn_state").unwrap();
        writeln!(f, "chr5\t0\t40000000\t2.3\t5").unwrap();
        drop(f);

        let err = generate(prof.to_str().unwrap(), None, None).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("cannot determine the genome"), "got: {msg}");
        assert!(
            msg.contains("--genome"),
            "the error must say how to fix it: {msg}"
        );

        // An explicit value works, and an unsupported one is refused rather than
        // coerced onto the nearest table.
        assert!(generate(prof.to_str().unwrap(), None, Some("mm10")).is_ok());
        assert!(generate(prof.to_str().unwrap(), None, Some("rn6"))
            .unwrap_err()
            .to_string()
            .contains("rn6"));
    }
}
