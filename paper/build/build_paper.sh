#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PAPER_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
REPO_ROOT="$(cd "${PAPER_DIR}/.." && pwd)"
AUX_DIR="${SCRIPT_DIR}/latex_aux"
DELIV_DIR="${PAPER_DIR}/deliverables"

REGEN_ASSETS=0
KEEP_AUX=0
for arg in "$@"; do
  case "$arg" in
    --regen-assets) REGEN_ASSETS=1 ;;
    --keep-aux) KEEP_AUX=1 ;;
    *)
      echo "Unknown option: $arg (supported: --regen-assets, --keep-aux)" >&2
      exit 1
      ;;
  esac
done

if [[ "$REGEN_ASSETS" -eq 1 ]]; then
  echo "[1/4] Regenerating tables and figures..."
  python3 "${PAPER_DIR}/tables/generate_tables.py"
  python3 "${PAPER_DIR}/figures/generate_figures.py"
else
  echo "[1/4] Using existing generated tables and figures (pass --regen-assets to rebuild)."
fi

mkdir -p "${AUX_DIR}" "${DELIV_DIR}"

echo "[2/4] Compiling LaTeX manuscript (pdflatex + bibtex)..."
(
  cd "${PAPER_DIR}/manuscript"
  rm -f main.aux main.bbl main.blg main.log main.out main.pdf
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex >/dev/null
  bibtex main
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex >/dev/null
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error main.tex >/dev/null
  mv -f main.aux main.bbl main.blg main.log main.out main.pdf "${AUX_DIR}/"
)

cp "${AUX_DIR}/main.pdf" "${DELIV_DIR}/Manuscript_V0.1.pdf"
cp "${AUX_DIR}/main.log" "${SCRIPT_DIR}/compile_v0.1.log"
cp "${AUX_DIR}/main.blg" "${SCRIPT_DIR}/bibtex_v0.1.log"

if grep -E "LaTeX Warning: (Citation|Reference) .* undefined|There were undefined" "${SCRIPT_DIR}/compile_v0.1.log"; then
  echo "[ERROR] Undefined citations or cross-references detected in compile_v0.1.log!" >&2
  exit 1
fi

echo "[3/4] Building and auditing native-editable Word manuscript (.docx)..."
python3 "${SCRIPT_DIR}/build_docx.py"

if [[ "$KEEP_AUX" -eq 0 ]]; then
  rm -rf "${AUX_DIR}"
fi

echo "[4/4] Build complete:"
ls -lh "${DELIV_DIR}/Manuscript_V0.1.pdf" "${DELIV_DIR}/Manuscript_V0.1.docx"
