#!/bin/sh
# CNATrace — Plotly HTML report (the renderer behind the validated reports on seth).
#
#   ./run_report.sh <SAMPLE.cn_profile.tsv> [output.html]
#
# Needs python3 >= 3.9 and nothing else preinstalled. Plotly is pinned in
# requirements.txt and installed into viewer/lib/ on first run — a plain directory,
# no venv, no root, nothing touched system-wide.
#
# Offline workstation? Drop the wheels next to this script and it will use them
# instead of the network:
#   python3 -m pip download -r requirements.txt -d wheels   # on a connected box
set -eu

here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
LIB="$here/lib"
WANT=6.6.0

py=""
for c in python3 python; do
  if command -v "$c" >/dev/null 2>&1 &&
     "$c" -c 'import sys; sys.exit(0 if sys.version_info[:2] >= (3,9) else 1)' 2>/dev/null; then
    py="$c"; break
  fi
done
[ -n "$py" ] || { echo "error: need python3 >= 3.9 on PATH." >&2; exit 1; }

have_plotly() { # is the pinned plotly importable already?
  PYTHONPATH="$LIB${PYTHONPATH:+:$PYTHONPATH}" "$py" - "$WANT" <<'PY' 2>/dev/null
import sys
try:
    import plotly
except Exception:
    sys.exit(1)
sys.exit(0 if plotly.__version__ == sys.argv[1] else 1)
PY
}

if ! have_plotly; then
  mkdir -p "$LIB"
  if [ -d "$here/wheels" ] && ls "$here/wheels"/*.whl >/dev/null 2>&1; then
    # Offline: pure-python wheels are just zips, so the stdlib can unpack them.
    echo "  Installing bundled Plotly (offline) into viewer/lib/ …"
    "$py" - "$here/wheels" "$LIB" <<'PY'
import sys, zipfile, pathlib
src, dst = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
for whl in sorted(src.glob("*.whl")):
    with zipfile.ZipFile(whl) as z:
        z.extractall(dst)
    print(f"    + {whl.name}")
PY
  else
    echo "  Installing plotly==$WANT into viewer/lib/ (first run) …"
    "$py" -m pip install --quiet --no-cache-dir --target "$LIB" -r "$here/requirements.txt" \
      || { echo "error: pip install failed. No network? See the offline note at the top of this script." >&2; exit 1; }
  fi
  have_plotly || { echo "error: plotly $WANT still not importable from $LIB." >&2; exit 1; }
fi

[ $# -ge 1 ] || { echo "usage: $0 <SAMPLE.cn_profile.tsv> [output.html]" >&2; exit 2; }

PYTHONPATH="$LIB${PYTHONPATH:+:$PYTHONPATH}" export PYTHONPATH
exec "$py" "$here/generate_report.py" "$@"
