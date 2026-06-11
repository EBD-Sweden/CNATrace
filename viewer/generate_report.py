#!/usr/bin/env python3
"""
Generate a self-contained MultiQC-style HTML report for a CNATrace run.

Usage:
    python generate_report.py <cn_profile.tsv> [output.html]

If cn_bins.tsv exists alongside the profile, bin-level scatter is included.
If run_summary.json exists alongside the profile, metadata is shown.
"""

import sys, csv, json
from pathlib import Path
import plotly.graph_objects as go
import plotly.io as pio

CHROM_ORDER = [
    'chr1','chr2','chr3','chr4','chr5','chr6','chr7','chr8','chr9','chr10',
    'chr11','chr12','chr13','chr14','chr15','chr16','chr17','chr18','chr19',
    'chr20','chr21','chr22','chrX','chrY',
]

CHROM_SIZES = {
    'chr1':248956422,'chr2':242193529,'chr3':198295559,'chr4':190214555,
    'chr5':181538259,'chr6':170805979,'chr7':159345973,'chr8':145138636,
    'chr9':138394717,'chr10':133797422,'chr11':135086622,'chr12':133275309,
    'chr13':114364328,'chr14':107043718,'chr15':101991189,'chr16':90338345,
    'chr17':83257441,'chr18':80373285,'chr19':58617616,'chr20':64444167,
    'chr21':46709983,'chr22':50818468,'chrX':156040895,'chrY':57227415,
}

MOUSE_CHROM_ORDER = [
    'chr1','chr2','chr3','chr4','chr5','chr6','chr7','chr8','chr9','chr10',
    'chr11','chr12','chr13','chr14','chr15','chr16','chr17','chr18','chr19',
    'chrX','chrY',
]

MOUSE_CHROM_SIZES = {
    'chr1':195471971,'chr2':182113224,'chr3':160039680,'chr4':156508116,
    'chr5':151834684,'chr6':149736546,'chr7':145441459,'chr8':129401213,
    'chr9':124595110,'chr10':130694993,'chr11':122082543,'chr12':120129022,
    'chr13':120421639,'chr14':124902244,'chr15':104043685,'chr16':98207768,
    'chr17':94987271,'chr18':90702639,'chr19':61431566,
    'chrX':171031299,'chrY':91744698,
}


def load_tsv(path, fields):
    rows = []
    with open(path, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            try:
                rows.append({k: conv(row[k]) for k, conv in fields.items()})
            except (KeyError, ValueError):
                continue
    return rows


def fmt_bp(bp):
    if bp >= 1e6:
        return f"{bp/1e6:.1f} Mb"
    if bp >= 1e3:
        return f"{bp/1e3:.0f} kb"
    return f"{bp} bp"


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)

    profile_path = Path(sys.argv[1]).resolve()
    if len(sys.argv) > 2:
        output_path = Path(sys.argv[2]).resolve()
    else:
        stem = profile_path.name.replace('.cn_profile.tsv', '').replace('.tsv', '')
        output_path = profile_path.parent / f"{stem}.report.html"

    segments = load_tsv(profile_path, {
        'chrom': str, 'start': int, 'end': int,
        'log2_ratio': float, 'cn_state': int,
    })

    bins_path = profile_path.parent / profile_path.name.replace('.cn_profile.tsv', '.cn_bins.tsv')
    bins = []
    if bins_path.exists():
        bins = load_tsv(bins_path, {
            'chrom': str, 'start': int, 'end': int, 'log2_ratio': float,
        })

    summary = {}
    summary_path = profile_path.parent / 'run_summary.json'
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text())
        except Exception:
            pass

    sample_name = summary.get('sample_id') or profile_path.stem.replace('.cn_profile', '')

    # detect species from reference field or chrom set
    ref = summary.get('reference', '') or summary.get('fasta', '')
    is_mouse = 'mm10' in ref or 'mm9' in ref or 'GRCm' in ref
    chrom_order = MOUSE_CHROM_ORDER if is_mouse else CHROM_ORDER
    chrom_sizes  = MOUSE_CHROM_SIZES  if is_mouse else CHROM_SIZES

    dels  = sum(1 for s in segments if s['cn_state'] < 2)
    gains = sum(1 for s in segments if s['cn_state'] > 2)
    amps  = sum(1 for s in segments if s['cn_state'] >= 5)

    # length-weighted CN distribution
    # — standard chromosomes only (no GL/JH contigs), same set as the genome plot
    # — exclude log2 < -3.5 (mappability floor / assembly gaps)
    # — split chrX CN<2 into its own bucket (sex-chr hemizygosity, not somatic deletion)
    _std_chroms = set(chrom_order)
    # buckets: 0=auto hom-del, 1=auto del, 2=chrX del, 3=normal, 4=gain, 5=amp
    _bp = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0, 5: 0}
    for s in segments:
        c = s['chrom'] if s['chrom'].startswith('chr') else 'chr' + s['chrom']
        if c not in _std_chroms:
            continue
        if s['log2_ratio'] < -3.5:
            continue
        cn = s['cn_state']
        length = s['end'] - s['start']
        if c == 'chrX' and cn < 2:
            _bp[2] += length
        elif cn == 0:   _bp[0] += length
        elif cn == 1:   _bp[1] += length
        elif cn == 2:   _bp[3] += length
        elif cn <= 4:   _bp[4] += length
        else:           _bp[5] += length

    _ref_total_bp = sum(chrom_sizes.get(c, 0) for c in chrom_order)
    _callable_bp  = sum(_bp.values())
    _uncalled_bp  = max(0, _ref_total_bp - _callable_bp)
    _ref_base     = _ref_total_bp or 1
    cn_dist = {k: v / _ref_base * 100 for k, v in _bp.items()}
    cn_dist[6] = _uncalled_bp / _ref_base * 100

    chrx_loss_pct = cn_dist.get(2, 0)

    html = build_html(
        sample_name=sample_name,
        segments=segments,
        bins=bins,
        dels=dels, gains=gains, amps=amps,
        cn_dist=cn_dist,
        chrx_loss_pct=chrx_loss_pct,
        is_mouse=is_mouse,
        summary=summary,
        chrom_order=chrom_order,
        chrom_sizes=chrom_sizes,
    )
    output_path.write_text(html, encoding='utf-8')
    print(f"Report → {output_path}")


def build_genome_plot(segments, bins, chrom_order, chrom_sizes):
    """Return a self-contained Plotly HTML div for the genome-wide CN profile."""
    def norm(c):
        return c if c.startswith('chr') else 'chr' + c

    seg_chroms = {norm(s['chrom']) for s in segments}
    used_chroms = [c for c in chrom_order if c in seg_chroms]

    offsets = {}
    cumlen = 0
    for c in used_chroms:
        offsets[c] = cumlen
        cumlen += chrom_sizes.get(c, 0)

    # y range: use both bins and segments, clip floor at -5
    all_log2 = [b['log2_ratio'] for b in (bins if bins else []) + segments
                if b['log2_ratio'] > -5.0 and b['log2_ratio'] < 20]
    y_max = max(2.0, (max(all_log2) + 0.5) if all_log2 else 2.5)
    y_min = max(-5.0, (min(all_log2) - 0.3) if all_log2 else -2.0)

    traces = []

    if bins:
        bx, by, btext = [], [], []
        for b in bins:
            c = norm(b['chrom'])
            if c not in offsets or b['log2_ratio'] < -5.0:
                continue
            mid = offsets[c] + (b['start'] + b['end']) // 2
            bx.append(mid)
            by.append(b['log2_ratio'])
            btext.append(f"{c}:{b['start']:,}–{b['end']:,}<br>log2={b['log2_ratio']:.3f}")
        traces.append(go.Scattergl(
            x=bx, y=by,
            mode='markers',
            marker=dict(size=2, color='rgba(156,163,175,0.45)', line=dict(width=0)),
            hovertemplate='%{text}<extra>Bin</extra>',
            text=btext,
            name='Bins',
            showlegend=True,
        ))

    # Segments colored to match the CN distribution bar panel exactly.
    CN_STYLE = {
        2:      ('#9ca3af', 'CN=2 (normal)'),
        1:      ('#93c5fd', 'CN=1 (del.)'),
        0:      ('#1d4ed8', 'CN=0 (hom. del.)'),
        'gain': ('#f87171', 'CN=3–4 (gain)'),
        'amp':  ('#b91c1c', 'CN≥5 (amp.)'),
    }
    def cn_key(cn):
        if cn <= 0: return 0
        if cn == 1: return 1
        if cn == 2: return 2
        if cn <= 4: return 'gain'
        return 'amp'

    from collections import defaultdict
    seg_groups = defaultdict(list)
    for s in segments:
        seg_groups[cn_key(s['cn_state'])].append(s)

    first_seg = True
    for key in [2, 1, 0, 'gain', 'amp']:
        group = seg_groups.get(key, [])
        if not group:
            continue
        color, cn_label = CN_STYLE[key]
        sx, sy, stext = [], [], []
        for s in group:
            c = norm(s['chrom'])
            if c not in offsets:
                continue
            x0 = offsets[c] + s['start']
            x1 = offsets[c] + s['end']
            lbl = f"{c}:{s['start']:,}–{s['end']:,}<br>CN={s['cn_state']}<br>log2={s['log2_ratio']:.3f}"
            sx += [x0, x1, None]
            sy += [s['log2_ratio'], s['log2_ratio'], None]
            stext += [lbl, lbl, None]
        traces.append(go.Scattergl(
            x=sx, y=sy,
            mode='lines',
            line=dict(color=color, width=4),
            hovertemplate='%{text}<extra>' + cn_label + '</extra>',
            text=stext,
            name='Segments',
            legendgroup='segments',
            connectgaps=False,
            showlegend=first_seg,
        ))
        first_seg = False

    shapes = []
    tickvals, ticktext_list = [], []
    for i, c in enumerate(used_chroms):
        x0 = offsets[c]
        x1 = x0 + chrom_sizes.get(c, 0)
        if i % 2 == 1:
            shapes.append(dict(
                type='rect', x0=x0, x1=x1, y0=y_min, y1=y_max,
                fillcolor='rgba(0,0,0,0.04)', line=dict(width=0), layer='below',
            ))
        tickvals.append((x0 + x1) // 2)
        ticktext_list.append(c.replace('chr', ''))

    shapes.append(dict(
        type='line', x0=0, x1=cumlen, y0=0, y1=0,
        line=dict(color='#9ca3af', width=1, dash='dot'), layer='below',
    ))

    fig = go.Figure(data=traces)
    fig.update_layout(
        height=380,
        xaxis=dict(
            tickmode='array', tickvals=tickvals, ticktext=ticktext_list,
            showgrid=False, zeroline=False, title=None,
            range=[0, cumlen], tickfont=dict(size=10),
        ),
        yaxis=dict(
            title='log₂ ratio', zeroline=False,
            gridcolor='#f0f0f0', range=[y_min, y_max],
            tickfont=dict(size=11),
        ),
        shapes=shapes,
        hovermode='closest',
        legend=dict(
            orientation='h',
            yanchor='bottom', y=1.01,
            xanchor='right', x=1,
            font=dict(size=11),
        ),
        margin=dict(l=60, r=20, t=20, b=60),
        plot_bgcolor='white',
        paper_bgcolor='white',
    )

    return pio.to_html(
        fig,
        include_plotlyjs=True,
        full_html=False,
        config={
            'responsive': True,
            'displaylogo': False,
            'toImageButtonOptions': {'format': 'png', 'scale': 3, 'filename': 'cn_profile'},
            'modeBarButtonsToRemove': ['select2d', 'lasso2d'],
        },
        div_id='genome-plotly',
    )


def build_html(sample_name, segments, bins, dels, gains, amps, cn_dist,
               chrx_loss_pct, is_mouse, summary, chrom_order, chrom_sizes):

    genome_plot_html = build_genome_plot(segments, bins, chrom_order, chrom_sizes)
    n_seg      = len(segments)
    n_bins     = len(bins)
    bin_size   = summary.get('bin_size', '')
    assay      = summary.get('assay', '')
    method     = summary.get('method_used') or summary.get('method', '')
    reference  = summary.get('reference') or ''
    gc_r2      = summary.get('gc_bias_r2', '')
    gc_skip    = summary.get('gc_skipped_due_to_weak_bias', None)
    runtime    = summary.get('runtime_total_s', '')

    # CN distribution bar
    # buckets: 0=auto hom-del, 1=auto del, 2=chrX hemizygosity, 3=normal, 4=gain, 5=amp, 6=uncalled
    _bar_defs = [
        (0, '#1d4ed8', 'Hom. deletion, autosomal (CN=0)'),
        (1, '#93c5fd', 'Deletion, autosomal (CN=1)'),
        (2, '#a78bfa', 'chrX hemizygosity (CN<2, sex chr.)'),
        (3, '#9ca3af', 'Normal (CN=2)'),
        (4, '#f87171', 'Gain (CN=3–4)'),
        (5, '#b91c1c', 'Amplification (CN≥5)'),
        (6, '#e5e7eb', 'Uncalled / unmappable'),
    ]
    _segs_html = ''
    _leg_html  = ''
    for _bucket, _col, _lbl in _bar_defs:
        _pct = cn_dist.get(_bucket, 0)
        if _pct < 0.05:
            continue
        _label_str = f'{_pct:.1f}%' if _pct > 3 else ''
        _txt_color = '#6b7280' if _bucket == 6 else '#fff'
        _segs_html += (f'<div class="cn-seg" style="width:{_pct:.3f}%;background:{_col};color:{_txt_color}" '
                       f'title="{_lbl}: {_pct:.2f}%">{_label_str}</div>')
        _leg_html  += (f'<div class="cn-li"><div class="cn-swatch" style="background:{_col}"></div>'
                       f'{_lbl} — {_pct:.1f}%</div>')

    # sex chromosome / chrY footnotes
    _notes = []
    if chrx_loss_pct > 5:
        _notes.append(
            f'<b>chrX (purple)</b>: {chrx_loss_pct:.1f}% of the callable genome shows reduced copy number '
            f'due to sex-chromosome hemizygosity (one X copy in male-derived cells). '
            f'This is not a somatic deletion.'
        )
    _chry_label = 'mm10 chrY' if is_mouse else 'chrY'
    _chry_reason = (
        'Mouse chrY is >95% ampliconic repeats and heterochromatin '
        '(Ssty/Sly/Rbmy gene families) — no unique alignments possible, '
        'so all bins hit the log₂ = −5 floor and are excluded from this plot.'
        if is_mouse else
        'Human chrY has a large non-recombining region with many repetitive '
        'sequences; most bins are unmappable and excluded from this plot.'
    )
    _notes.append(f'<b>{_chry_label}</b>: {_chry_reason}')
    _footnote_html = ''.join(
        f'<div class="cn-note">ⓘ {n}</div>' for n in _notes
    )

    dist_html = f'''<div class="card">
    <div class="card-title" style="margin-bottom:8px">Genome coverage by CN state — % of total reference (chr1–chrY, no assembly contigs)</div>
    <div class="cn-bar-wrap">
      <div class="cn-bar">{_segs_html}</div>
    </div>
    <div class="cn-legend">{_leg_html}</div>
    {_footnote_html}
  </div>'''

    meta_rows = ''
    cmd_html  = ''
    if summary:
        def row(label, val):
            return f'<tr><td class="ml">{label}</td><td class="mv">{val}</td></tr>'
        if assay:      meta_rows += row('Assay', assay)
        if reference:  meta_rows += row('Reference', reference)
        if bin_size:   meta_rows += row('Bin size', fmt_bp(bin_size))
        if method:
            gc_note = ''
            if gc_skip is True:
                gc_note = f' <span class="badge">GC skipped (r²={float(gc_r2):.4f} &lt; 0.3)</span>'
            elif gc_r2 != '':
                gc_note = f' <span class="badge">r²={float(gc_r2):.4f}</span>'
            meta_rows += row('GC correction', method + gc_note)
        if runtime:    meta_rows += row('Runtime', f'{float(runtime):.1f} s')
        meta_rows += row('Segments', f'{n_seg:,}')
        if n_bins:     meta_rows += row('Bins', f'{n_bins:,}')

        # reconstruct command from summary fields
        cmd_parts = ['cnunify run']
        input_path = summary.get('input_path', '')
        fasta_path = summary.get('fasta', '')
        input_type = summary.get('input_type', 'bam')
        flag = '--bam' if input_type == 'bam' else '--counts'
        if input_path:  cmd_parts.append(f'  {flag} {input_path}')
        if fasta_path and input_type == 'bam':
            cmd_parts.append(f'  --fasta {fasta_path}')
        if assay:       cmd_parts.append(f'  --assay {assay}')
        if bin_size:    cmd_parts.append(f'  --bin-size {bin_size}')
        mq = summary.get('min_mapq')
        if mq is not None: cmd_parts.append(f'  --min-mapq {mq}')
        if method and method not in ('auto', ''):
            cmd_parts.append(f'  --gc-method {method}')
        if n_bins:      cmd_parts.append(f'  --output-bins')
        out = summary.get('output_profile', '')
        if out:         cmd_parts.append(f'  --output {out}')
        cmd_str = ' \\\n'.join(cmd_parts)
        cmd_html = f'''<div class="card">
    <div class="card-title">Run command</div>
    <pre class="cmd-block">{cmd_str}</pre>
  </div>'''

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>CNATrace — {sample_name}</title>
<style>
*,*::before,*::after{{box-sizing:border-box;margin:0;padding:0}}
body{{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;background:#f5f6fa;color:#212529;font-size:14px}}
a{{color:#0d6efd}}
.hdr{{background:#343a40;color:#fff;padding:14px 32px;display:flex;align-items:center;gap:16px}}
.hdr-logo{{font-size:18px;font-weight:700;letter-spacing:.5px;color:#adb5bd}}
.hdr-logo span{{color:#fff}}
.hdr-title{{font-size:15px;font-weight:600}}
.hdr-sub{{font-size:12px;color:#adb5bd;margin-top:2px}}
.wrap{{max-width:1400px;margin:0 auto;padding:24px 32px}}
.stats{{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:20px}}
.sc{{background:#fff;border:1px solid #dee2e6;border-radius:6px;padding:12px 18px;min-width:120px}}
.sc-label{{font-size:11px;color:#6c757d;text-transform:uppercase;letter-spacing:.5px}}
.sc-value{{font-size:22px;font-weight:700;margin-top:2px;color:#212529}}
.sc-value.red{{color:#dc3545}}.sc-value.blue{{color:#0d6efd}}.sc-value.gold{{color:#fd7e14}}
.sc-sub{{font-size:10px;color:#adb5bd;margin-top:1px}}
.card{{background:#fff;border:1px solid #dee2e6;border-radius:6px;padding:16px;margin-bottom:20px}}
.card-title{{font-size:13px;font-weight:600;color:#495057;margin-bottom:10px}}
.meta-table{{border-collapse:collapse;width:100%;font-size:13px}}
.meta-table td{{padding:6px 12px;border-bottom:1px solid #f0f0f0}}
.ml{{color:#6c757d;white-space:nowrap;width:160px}}
.mv{{color:#212529;font-weight:500}}
.badge{{background:#e9ecef;color:#495057;font-size:11px;padding:1px 6px;border-radius:3px;font-weight:normal}}
.cn-bar-wrap{{margin:10px 0 4px}}
.cn-bar{{display:flex;height:28px;border-radius:4px;overflow:hidden;width:100%}}
.cn-seg{{display:flex;align-items:center;justify-content:center;font-size:11px;font-weight:600;color:#fff;min-width:0;overflow:hidden;white-space:nowrap;transition:opacity .15s}}
.cn-seg:hover{{opacity:.82;cursor:default}}
.cn-legend{{display:flex;gap:16px;flex-wrap:wrap;margin-top:10px;font-size:12px;color:#495057}}
.cn-li{{display:flex;align-items:center;gap:5px}}
.cn-swatch{{width:12px;height:12px;border-radius:2px;flex-shrink:0}}
.cn-note{{margin-top:8px;font-size:11.5px;color:#6c757d;line-height:1.5;border-left:3px solid #dee2e6;padding-left:8px}}
.cmd-block{{background:#f8f9fa;color:#212529;font-family:monospace;font-size:12.5px;line-height:1.7;padding:14px 18px;border-radius:6px;border:1px solid #dee2e6;overflow-x:auto;white-space:pre;margin:0}}
.footer{{font-size:11px;color:#adb5bd;text-align:center;padding:20px 0}}
</style>
</head>
<body>
<div class="hdr">
  <div>
    <div class="hdr-logo"><span>CNA</span>Trace</div>
  </div>
  <div>
    <div class="hdr-title">{sample_name}</div>
    <div class="hdr-sub">Copy-number profile report</div>
  </div>
</div>
<div class="wrap">
  <div class="stats">
    <div class="sc"><div class="sc-label">CBS Segments</div><div class="sc-value">{n_seg:,}</div></div>
    {"" if not n_bins else f'<div class="sc"><div class="sc-label">Bins</div><div class="sc-value">{n_bins:,}</div></div>'}
  </div>

  <div class="card">
    <div class="card-title">Genome-wide CN profile</div>
    {genome_plot_html}
    <div class="cn-legend" style="margin-top:10px;padding-top:8px;border-top:1px solid #f0f0f0">
      <div class="cn-li"><div class="cn-swatch" style="background:#9ca3af;border-radius:2px;height:4px;width:18px"></div>CN=2 Normal</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#f87171;border-radius:2px;height:4px;width:18px"></div>CN=3–4 Gain</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#93c5fd;border-radius:2px;height:4px;width:18px"></div>CN=1 Deletion</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#1d4ed8;border-radius:2px;height:4px;width:18px"></div>CN=0 Hom. deletion</div>
      <div class="cn-li"><div class="cn-swatch" style="background:#b91c1c;border-radius:2px;height:4px;width:18px"></div>CN≥5 Amplification</div>
    </div>
  </div>

  {dist_html}

  {cmd_html}

  {"" if not meta_rows else f'''<div class="card">
    <div class="card-title">Run metadata</div>
    <table class="meta-table">{meta_rows}</table>
  </div>'''}
</div>
<div class="footer">Generated by cnunify &mdash; <a href="https://github.com/EBD-Sweden/CNATrace">CNATrace</a></div>
</body>
</html>"""


if __name__ == '__main__':
    main()
