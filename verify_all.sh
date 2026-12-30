#!/usr/bin/env bash
# verify_all.sh: one-command deterministic verification of the Python suite,
# CITATION.cff metadata, and temporary-directory LaTeX manuscript build.
set -euo pipefail

usage() {
  cat <<'EOF'
Usage: ./verify_all.sh [--python-only | --help]

Runs the zero-dependency verification pipeline:
  1. Deterministic Python 3 standard-library suite (scripts/verify_list_chi_gap.py)
     executed under `python3 -B -W error` (no external packages required).
  2. YAML validation of CITATION.cff (if ruby or PyYAML is installed).
  3. Temporary-directory LaTeX compilation of paper/paper.tex with zero-warning
     verification (if tectonic or pdflatex is installed).

Options:
  --python-only   Run the Python suite, YAML check, and temp-dir LaTeX build
                  (default; kept for consistent CLI usage).
  --help, -h      Show this help message.
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --python-only) ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
  esac
  shift
done

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${PYTHON:-python3}"

command -v "$PYTHON" >/dev/null || { echo "$PYTHON not found. Python 3 is required." >&2; exit 1; }

echo "=== Deterministic Python suite (zero dependencies), YAML check, and temp-dir LaTeX build"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
START_TS=$SECONDS
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT

if "$PYTHON" -B -W error "$DIR/scripts/verify_list_chi_gap.py" >"$OUT/verify.out" 2>"$OUT/verify.err"; then
  echo "  PASS: scripts/verify_list_chi_gap.py"
  sed 's/^/    /' "$OUT/verify.out"
else
  echo "  FAIL: scripts/verify_list_chi_gap.py" >&2
  cat "$OUT/verify.out" "$OUT/verify.err" >&2
  exit 1
fi

SKIPPED=0
if command -v ruby >/dev/null 2>&1; then
  ruby -ryaml -e 'YAML.safe_load(File.read(ARGV[0]))' "$DIR/CITATION.cff"
  echo "  PASS: CITATION.cff parsed cleanly (ruby YAML)"
elif "$PYTHON" -B -c 'import yaml' 2>/dev/null; then
  "$PYTHON" -B -c 'import sys, yaml; yaml.safe_load(open(sys.argv[1]))' "$DIR/CITATION.cff"
  echo "  PASS: CITATION.cff parsed cleanly (PyYAML)"
else
  echo "  SKIP: neither ruby nor PyYAML found for CITATION.cff validation"
  SKIPPED=1
fi

mkdir -p "$OUT/tex"
cp "$DIR/paper/paper.tex" "$OUT/tex/paper.tex"
if command -v tectonic >/dev/null 2>&1; then
  (
    cd "$OUT/tex"
    tectonic -X compile paper.tex --keep-logs >"$OUT/tex.out" 2>"$OUT/tex.err"
    test -s paper.pdf
    if grep -iE "warning|overfull|underfull|undefined|error" paper.log | grep -v "infwarerr" >/dev/null 2>&1; then
      echo "  FAIL: paper/paper.tex produced LaTeX warnings or bad boxes" >&2
      grep -iE "warning|overfull|underfull|undefined|error" paper.log | grep -v "infwarerr" >&2
      exit 1
    fi
  )
  echo "  PASS: paper/paper.tex temp-dir build (tectonic, 0 warnings)"
elif command -v pdflatex >/dev/null 2>&1; then
  (
    cd "$OUT/tex"
    pdflatex -interaction=nonstopmode -halt-on-error paper.tex >/dev/null
    pdflatex -interaction=nonstopmode -halt-on-error paper.tex >/dev/null
    test -s paper.pdf
  )
  echo "  PASS: paper/paper.tex temp-dir build (pdflatex)"
else
  echo "  SKIP: neither tectonic nor pdflatex found; skipped temp-dir LaTeX build"
  SKIPPED=1
fi

ELAPSED=$((SECONDS - START_TS))
echo
echo "Result"
if [[ "$SKIPPED" -eq 0 ]]; then
  echo "  PASS (Python suite + CITATION.cff YAML + LaTeX, ${ELAPSED}s)"
  echo "EVERYTHING PASSED."
else
  echo "  PARTIAL (Python suite passed; optional check skipped, ${ELAPSED}s)"
fi
