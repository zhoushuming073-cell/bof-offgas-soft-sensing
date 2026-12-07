# Reproducible Build & Compilation Manifest (`Manuscript V0.1`)

- **Edition:** `Manuscript V0.1 — Research-in-Progress Edition`
- **Target Branch:** `paper-production`
- **Source Research Commits:**
  - `research/stage25-bounded-channel-drift`: `3da38a43db97c7ca4c3eaaba1dcf65aff4798a4f` (ancestor of `paper-production`)
  - `main`: `f6f524c5c6e6fdef321a24e16ea078cc8a5f5063` (cross-branch audited)
  - Read-only competition archive (`B-APMCM`): `f616de9282ca580b4ab53f272dbfa165c38e37e9`
- **Build Date (UTC):** `2026-12-07`

## 1. Toolchain & Environment

| Component | Version / Package | Role |
| --- | --- | --- |
| Operating System | Ubuntu 24.04 LTS (`x86_64`) | Build environment |
| LaTeX Engine | `pdfTeX 3.141592653-2.6-1.40.25` (TeX Live 2023/Debian) | Vector PDF compilation (`main.tex` -> `Manuscript_V0.1.pdf`) |
| BibTeX | `BibTeX 0.99d` (`abbrvnat.bst`, `natbib`) | Reference formatting (`47` verified BibTeX entries) |
| Document Converter | `pandoc 3.1.3` (`--citeproc`, TeX -> native OOXML/OMML) | Editable Word `.docx` conversion |
| Python Runtime | `Python 3.12` (`numpy`, `scipy`, `pandas`, `matplotlib`, `python-docx`) | Reproducible figures, tables, Monte Carlo Stage 4 check, and `.docx` styling/audit |

## 2. One-Command Build Instructions

From the repository root (`/home/antigravity/zhoushuming073-cell/bof-offgas-soft-sensing`):

```bash
# Compile Manuscript_V0.1.pdf and Manuscript_V0.1.docx from existing generated figures/tables:
bash paper/build/build_paper.sh

# Full end-to-end rebuild including regenerating all 6 tables and all 6 figures (runs 50,000-trajectory Stage 4 Monte Carlo):
bash paper/build/build_paper.sh --regen-assets
```

Or via `make` inside `paper/build/`:

```bash
cd paper/build && make all
```

## 3. Verified Compilation & OOXML Editability Audit

- **PDF Deliverable (`paper/deliverables/Manuscript_V0.1.pdf`):**
  - Compiled cleanly across 3 `pdflatex` passes + 1 `bibtex` pass (`exit code 0`).
  - `0` LaTeX errors, `0` BibTeX warnings, `0` undefined citations, `0` undefined cross-references.
  - Full logs archived in `paper/build/compile_v0.1.log` and `paper/build/bibtex_v0.1.log`.
- **Word Deliverable (`paper/deliverables/Manuscript_V0.1.docx`):**
  - Machine-audited by `paper/build/build_docx.py` (`paper/build/docx_audit.json`):
    - Editable body paragraphs (`<w:p>`): `668`
    - Native editable Word data tables (`<w:tbl>`): `6`
    - Native Word OMML math spans (`<m:oMath>`): `1,815` (`35` display `<m:oMathPara>` blocks)
    - Embedded 300-DPI figure assets (`word/media/*.png`): `6`
    - Unresolved cross-references: `0` (`[]`)
    - Whole-page PDF image substitutes: `0` (strictly prohibited and verified absent)
