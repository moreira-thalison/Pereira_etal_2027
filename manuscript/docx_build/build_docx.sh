#!/usr/bin/env bash
# Build manuscript/fig1_proteome_Fmd_vs_Wt.docx from the LaTeX source.
#   tex2docx_prep.py   LaTeX -> pandoc-friendly LaTeX (plain-text math, PNG panels,
#                      blue-span sentinels around \todo / \suggest)
#   pandoc             -> .docx with reference.docx styles (Times, A4, captions)
#   merge_runs.py      (optional, docx skill) merges adjacent identical runs
#   colorize_todos.py  open items -> blue runs
# Usage (from anywhere):  bash manuscript/docx_build/build_docx.sh
# Optional: DOCX_SKILL_SCRIPTS=<docx skill scripts dir> enables merge_runs + validate.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
MS="$(dirname "$HERE")"; ROOT="$(dirname "$MS")"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT

python3 "$HERE/tex2docx_prep.py" "$MS/fig1_proteome_Fmd_vs_Wt.tex" "$TMP/prep.tex" "$ROOT"
pandoc "$TMP/prep.tex" -f latex -t docx --reference-doc="$HERE/reference.docx" -o "$TMP/draft.docx"
SK="${DOCX_SKILL_SCRIPTS:-}"
if [[ -n "$SK" && -f "$SK/merge_runs.py" ]]; then
  python3 "$SK/merge_runs.py" "$TMP/draft.docx" -o "$TMP/merged.docx" >/dev/null
else
  cp "$TMP/draft.docx" "$TMP/merged.docx"
fi
mkdir "$TMP/un" && (cd "$TMP/un" && unzip -q ../merged.docx)
python3 "$HERE/colorize_todos.py" "$TMP/un/word/document.xml"
python3 - "$TMP/un/[Content_Types].xml" <<'EOF'
import sys
p = sys.argv[1]; x = open(p).read()
if 'Extension="png"' not in x:
    x = x.replace('<Default ', '<Default Extension="png" ContentType="image/png"/><Default ', 1)
open(p, "w").write(x)
EOF
(cd "$TMP/un" && zip -qXr ../final.docx .)
if [[ -n "$SK" && -f "$SK/office/validate.py" ]]; then python3 "$SK/office/validate.py" "$TMP/final.docx" | tail -1; fi
cp "$TMP/final.docx" "$MS/fig1_proteome_Fmd_vs_Wt.docx"
echo "-> $MS/fig1_proteome_Fmd_vs_Wt.docx"
