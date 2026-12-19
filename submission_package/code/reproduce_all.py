"""Single-command deterministic reproduction of all theorems, tables, and figures.

Usage:
    python3 -B reproduce_all.py [--raw DIR] [--build-pdfs]
"""

from argparse import ArgumentParser
from pathlib import Path
import json
import os
import subprocess
import sys

import exact_arbiter
import generate_exhibits
import range_phase
import risk_bounds
import short_window


def _compile_tex(tex_dir: Path, tex_name: str, final_name: str | None = None):
    import shutil

    env = dict(
        os.environ,
        SOURCE_DATE_EPOCH="1797436800",
        FORCE_SOURCE_DATE="1",
    )
    cmd_tex = ["pdflatex", "-no-shell-escape", "-interaction=nonstopmode", "-halt-on-error", tex_name]
    subprocess.run(cmd_tex, cwd=tex_dir, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    stem = Path(tex_name).stem
    if (tex_dir / f"{stem}.aux").exists() and "\\bibdata{" in (tex_dir / f"{stem}.aux").read_text(encoding="utf8", errors="replace"):
        bib = subprocess.run(["bibtex", stem], cwd=tex_dir, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if "Warning--" in bib.stdout:
            raise RuntimeError(f"BibTeX warnings in {stem}:\n{bib.stdout}")
    subprocess.run(cmd_tex, cwd=tex_dir, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    subprocess.run(cmd_tex, cwd=tex_dir, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    last = subprocess.run(cmd_tex, cwd=tex_dir, env=env, check=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    bad = [
        ln for ln in last.stdout.splitlines()
        if any(tok in ln for tok in ("Overfull \\hbox", "Overfull \\vbox", "Underfull \\vbox", "Warning:", "Undefined"))
    ]
    if bad:
        raise RuntimeError(f"LaTeX warnings in {tex_name}:\n" + "\n".join(bad))
    if final_name is not None and final_name != f"{stem}.pdf":
        shutil.copyfile(tex_dir / f"{stem}.pdf", tex_dir / final_name)
        (tex_dir / f"{stem}.pdf").unlink(missing_ok=True)
    for ext in (".aux", ".bbl", ".blg", ".log", ".out", ".toc", ".fls", ".fdb_latexmk"):
        (tex_dir / f"{stem}{ext}").unlink(missing_ok=True)


def main():
    if not __debug__:
        raise SystemExit("Please run Python without -O so assertions remain active.")
    here = Path(__file__).resolve().parent
    pkg = here.parent
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=None, help="Optional directory containing the 8 raw public files")
    ap.add_argument("--build-pdfs", action="store_true", help="Also compile manuscript and supplement PDFs via pdflatex")
    args = ap.parse_args()

    print("[1/5] Exact algebraic adjudication across archived panels and BOF replay...", flush=True)
    res_exact = exact_arbiter.verify_archived_panels(here / "data")

    print("[2/5] Common-order DP, Theorem 3 pricing, zero-limit envelopes, and 2+2 quotas...", flush=True)
    res_bounds = risk_bounds.run_self_tests()

    print("[3/5] Short-window polynomial reduction and projective-boundary counterexamples...", flush=True)
    res_window = short_window.run_self_tests()

    print("[4/5] Bounded residual-range phase diagram, rational witnesses, and counterexamples...", flush=True)
    res_range = range_phase.run_self_tests()

    print("[5/5] Regenerating all 6 vector figures (PDF + EPS) and exact LaTeX tables...", flush=True)
    (pkg / "figures").mkdir(parents=True, exist_ok=True)
    generate_exhibits.make_fig01_mechanism(pkg / "figures")
    generate_exhibits.make_fig02_relaxation_price(here / "data", pkg / "figures")
    generate_exhibits.make_fig03_limits_and_range(pkg / "figures")
    generate_exhibits.make_fig04_design_quotas(here / "data", pkg / "figures")
    generate_exhibits.make_fig05_empirical_tails(here / "data", pkg / "figures")
    generate_exhibits.make_fig06_activation_support(here / "data", res_exact["opportunities"], pkg / "figures")
    generate_exhibits.generate_latex_tables(
        here / "data",
        pkg / "manuscript" / "tables_generated.tex",
        pkg / "supplement" / "supp_tables_generated.tex",
    )

    if args.raw is not None:
        import verify_raw_refits
        print("[Optional] Reconstructing frozen moments from raw public files...", flush=True)
        res_raw = verify_raw_refits.refit_public_archives(here / "data", args.raw)
        assert not res_raw["missing_files"], f"Missing raw files: {res_raw['missing_files']}"
        print("Raw refit check PASS:", json.dumps(res_raw["refits"], indent=2), flush=True)

    if args.build_pdfs:
        print("[Build] Compiling manuscript, title page, supplement, and cover letter PDFs...", flush=True)
        _compile_tex(pkg / "manuscript", "manuscript.tex", "manuscript_blinded.pdf")
        _compile_tex(pkg / "manuscript", "title_page.tex")
        _compile_tex(pkg / "supplement", "supplement.tex", "supplement_blinded.pdf")
        _compile_tex(pkg / "editorial", "cover_letter.tex")

    print("ALL VERIFICATION AND REPRODUCTION CHECKS PASSED.", flush=True)


if __name__ == "__main__":
    main()
