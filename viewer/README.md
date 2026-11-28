# The report renderer

`generate_report.py` draws the interactive HTML report. It is compiled into the
`cnatrace` binary together with the pinned Plotly wheels in `wheels/`, and
`cnatrace report` runs it; nothing here has to be installed to use the tool.

```bash
cnatrace report --profile results/sample/sample.cn_profile.tsv
```

To run the renderer from a checkout without the binary:

```bash
./viewer/run_report.sh results/sample/sample.cn_profile.tsv [output.html]
```

`run_report.sh` needs `python3` >= 3.9. It unpacks the wheels in `wheels/` into
`viewer/lib/` on first use, without a virtual environment and without network access.

Plotly is pinned to 6.6.0 (`requirements.txt`), which bundles plotly.js 3.4.0. A
different version draws the figure differently, so the pin is part of the report.

The report reads `sample.cn_bins.tsv` and `sample.run_summary.json` from the profile's
directory when they are there. What it shows is described in the
[main README](../README.md#the-html-report).

Points on the flat line at log2 = -5 are bins without usable reads (assembly gaps,
repeats emptied by `--min-mapq`, absent chromosomes). They are not deletions.
