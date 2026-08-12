#!/bin/zsh
# Build the informal paper and render it to PDF.
#
#   ./src/render_paper.sh
#
# Writes docs/09-informal-paper.html (self-contained, no external assets) and
# docs/09-informal-paper.pdf. Every number and figure comes from the CSVs in
# data/processed/, so the pipeline must have been run first.
set -e

ROOT=${0:A:h:h}
DOCS="$ROOT/docs"
WORK=$(mktemp -d)
PY="$ROOT/.venv/bin/python"
CHROME="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"

trap 'rm -rf "$WORK"' EXIT

"$PY" "$ROOT/src/build_paper.py"

# The HTML is written as a fragment so it can be embedded elsewhere; wrap it in
# a full document for printing, and expand the collapsed data tables so they
# appear in the PDF.
HTML="$DOCS/09-informal-paper.html" OUTFILE="$WORK/print.html" "$PY" - <<'PY'
import os
from pathlib import Path
body = Path(os.environ["HTML"]).read_text(encoding="utf-8")
head, rest = body.split('<div class="wrap">', 1)
full = ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        + head + '</head><body><div class="wrap">' + rest + '</body></html>')
Path(os.environ["OUTFILE"]).write_text(full.replace("<details>", "<details open>"),
                                       encoding="utf-8")
PY

if [[ ! -x "$CHROME" ]]; then
  print -u2 "Chrome not found at $CHROME — HTML written, PDF skipped."
  exit 0
fi

rm -f "$DOCS/09-informal-paper.pdf"
"$CHROME" --headless=new --disable-gpu --no-sandbox --no-pdf-header-footer \
  --user-data-dir="$WORK/chrome" --virtual-time-budget=6000 \
  --print-to-pdf="$DOCS/09-informal-paper.pdf" "file://$WORK/print.html" \
  >/dev/null 2>&1 &
CPID=$!
# Chrome does not always exit on its own after writing the file.
for i in $(seq 1 40); do
  sleep 1
  [[ -s "$DOCS/09-informal-paper.pdf" ]] && sleep 2 && break
done
kill $CPID 2>/dev/null || true
wait $CPID 2>/dev/null || true
sleep 1   # let Chrome finish releasing its profile before the trap removes it

print "wrote docs/09-informal-paper.html and docs/09-informal-paper.pdf"
