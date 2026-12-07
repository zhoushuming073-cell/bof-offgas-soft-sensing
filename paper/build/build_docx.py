#!/usr/bin/env python3
"""Build and verify a genuinely editable Word (.docx) edition of Manuscript V0.1.

Pipeline:
1. Inline LaTeX \\input{...} files from paper/manuscript/main.tex.
2. Read exact theorem/section/equation/figure/table numbers from the compiled
   LaTeX main.aux file so cross-references match Manuscript_V0.1.pdf 1-to-1.
3. Explicitly format theorem-like environment headings (Theorem, Proposition,
   Lemma, Corollary, Definition, Assumption, Remark, Proof) while keeping all
   inline and display math intact for Pandoc's native TeX -> OMML converter.
4. Substitute 300-DPI PNG figure assets for vector PDF paths in \\includegraphics.
5. Run Pandoc (--from=latex --to=docx --citeproc) to produce native Word paragraphs,
   native OMML equations (<m:oMath>), native Word tables (<w:tbl>), and embedded figures.
6. Apply academic page, header/footer, typography, and booktabs-style table borders
   via python-docx, then verify OOXML structure and write paper/build/docx_audit.json.
"""

from __future__ import annotations

import json
import re
import subprocess
import tempfile
import zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Mm, Pt, RGBColor


REPO_ROOT = Path(__file__).resolve().parents[2]
PAPER_DIR = REPO_ROOT / "paper"
MANUSCRIPT_DIR = PAPER_DIR / "manuscript"
BUILD_DIR = PAPER_DIR / "build"
DELIV_DIR = PAPER_DIR / "deliverables"


def inline_inputs(tex_text: str, base_dir: Path) -> str:
    """Recursively expand \\input{...} directives."""
    pattern = re.compile(r"^\s*\\input\{([^}]+)\}\s*$", re.MULTILINE)

    def repl(match: re.Match[str]) -> str:
        rel = match.group(1).strip()
        target = (base_dir / rel).resolve()
        if not target.exists() and not rel.endswith(".tex"):
            target = (base_dir / f"{rel}.tex").resolve()
        if not target.exists():
            raise FileNotFoundError(f"Cannot inline missing LaTeX input: {target}")
        content = target.read_text(encoding="utf-8")
        return inline_inputs(content, target.parent)

    return pattern.sub(repl, tex_text)


def parse_aux_labels(aux_path: Path) -> dict[str, str]:
    """Extract label -> rendered number from pdflatex main.aux."""
    labels: dict[str, str] = {}
    if not aux_path.exists():
        raise FileNotFoundError(f"Missing compiled LaTeX aux file: {aux_path}")

    text = aux_path.read_text(encoding="utf-8", errors="replace")
    # Matches \newlabel{key}{{number}{page}...}
    for line in text.splitlines():
        if not line.startswith(r"\newlabel{"):
            continue
        # Walk balanced braces to parse key and first value group
        idx = len(r"\newlabel{")
        depth = 1
        key_chars: list[str] = []
        while idx < len(line) and depth > 0:
            ch = line[idx]
            if ch == "{":
                depth += 1
                key_chars.append(ch)
            elif ch == "}":
                depth -= 1
                if depth > 0:
                    key_chars.append(ch)
            else:
                key_chars.append(ch)
            idx += 1
        key = "".join(key_chars)
        if idx >= len(line) or line[idx] != "{":
            continue
        # Inside outer value group: first inner {...} holds the printed label number
        idx += 1
        if idx >= len(line) or line[idx] != "{":
            continue
        idx += 1
        depth = 1
        val_chars: list[str] = []
        while idx < len(line) and depth > 0:
            ch = line[idx]
            if ch == "{":
                depth += 1
                val_chars.append(ch)
            elif ch == "}":
                depth -= 1
                if depth > 0:
                    val_chars.append(ch)
            else:
                val_chars.append(ch)
            idx += 1
        val = "".join(val_chars).strip()
        # Strip simple wrapper macros if present
        val = re.sub(r"\\hbox\s*\{([^}]*)\}", r"\1", val)
        if key and val:
            labels[key] = val
    return labels


def format_theorem_environments(tex: str) -> str:
    """Convert custom amsthm environments into numbered blocks preserving inner math & labels."""
    env_titles = {
        "theorem": ("Theorem", True),
        "proposition": ("Proposition", True),
        "lemma": ("Lemma", True),
        "corollary": ("Corollary", True),
        "definition": ("Definition", False),
        "assumption": ("Assumption", False),
        "remark": ("Remark", False),
    }
    counters = {k: 0 for k in env_titles}

    env_names = "|".join(env_titles.keys())
    pattern = re.compile(
        rf"\\begin\{{({env_names})\}}(?:\[([^\]]*)\])?(.*?)\\end\{{\1\}}",
        re.DOTALL,
    )

    def repl(match: re.Match[str]) -> str:
        env = match.group(1)
        opt_title = (match.group(2) or "").strip()
        body = match.group(3).strip()
        # Extract any \label{...} inside body so anchor remains clean
        body = re.sub(r"\\label\{[^}]+\}\s*", "", body)
        counters[env] += 1
        num = counters[env]
        display_name, italic_body = env_titles[env]
        header = f"\\textbf{{{display_name} {num}"
        if opt_title:
            header += f" ({opt_title})"
        header += ".}"
        if italic_body:
            # Do not wrap multi-paragraph or list/display-math blocks in \emph{}, which breaks Pandoc;
            # keep crisp upright/math block separated by spacing
            return f"\n\n\\noindent {header} {body}\n\n"
        return f"\n\n\\noindent {header} {body}\n\n"

    tex = pattern.sub(repl, tex)

    # Also format \begin{proof}[Optional] ... \end{proof}
    proof_pat = re.compile(r"\\begin\{proof\}(?:\[([^\]]*)\])?(.*?)\\end\{proof\}", re.DOTALL)

    def proof_repl(match: re.Match[str]) -> str:
        opt = (match.group(1) or "Proof").strip()
        body = match.group(2).strip()
        if not opt.endswith("."):
            opt += "."
        return f"\n\n\\noindent\\textit{{{opt}}} {body} $\\square$\n\n"

    return proof_pat.sub(proof_repl, tex)


def preprocess_tex_for_pandoc(tex: str, labels: dict[str, str]) -> str:
    """Prepare inlined LaTeX source for high-fidelity Pandoc DOCX conversion."""
    # Swap vector PDF figures to 300-DPI PNG siblings for native Word embedding
    tex = re.sub(
        r"(\\includegraphics(?:\[[^\]]*\])?\{[^}]+)\.pdf(\})",
        r"\1.png\2",
        tex,
    )
    # Unwrap \resizebox{\textwidth}{!}{% ... } around tabular environments
    tex = re.sub(
        r"\\resizebox\{\\textwidth\}\{!\}\{%?\s*(\\begin\{tabular\}.*?\\end\{tabular\})%?\s*\}",
        r"\1",
        tex,
        flags=re.DOTALL,
    )
    # Convert \path{...} (which allows unescaped underscores) into escaped \texttt{...}
    def path_repl(m: re.Match[str]) -> str:
        inner = m.group(1).replace("_", r"\_")
        return rf"\texttt{{{inner}}}"

    tex = re.sub(r"\\path\{([^}]+)\}", path_repl, tex)

    # Normalize directional delimiter sizes (\Bigl -> \Big, \bigl -> \big, etc.) for Pandoc texmath -> OMML
    tex = re.sub(r"\\(Bigg|Big|bigg|big)[lr]\b", r"\\\1", tex)

    # Normalize table* -> table for Pandoc
    tex = tex.replace(r"\begin{table*}", r"\begin{table}").replace(r"\end{table*}", r"\end{table}")
    tex = tex.replace(r"\begin{figure*}", r"\begin{figure}").replace(r"\end{figure*}", r"\end{figure}")

    # Format theorem & proof blocks with exact sequential numbering
    tex = format_theorem_environments(tex)

    # Resolve \eqref{key} and \ref{key} from compiled main.aux
    def eqref_repl(m: re.Match[str]) -> str:
        key = m.group(1).strip()
        val = labels.get(key, f"??:{key}")
        return f"({val})"

    def ref_repl(m: re.Match[str]) -> str:
        key = m.group(1).strip()
        return labels.get(key, f"??:{key}")

    tex = re.sub(r"\\eqref\{([^}]+)\}", eqref_repl, tex)
    tex = re.sub(r"\\ref\{([^}]+)\}", ref_repl, tex)

    # Clean table spacing directive \addlinespace[...] that Pandoc may ignore or leak
    tex = re.sub(r"\\addlinespace(?:\[[^\]]*\])?", "", tex)
    return tex


def add_page_number_field(paragraph) -> None:
    """Insert a native Word PAGE field into a footer paragraph."""
    run = paragraph.add_run()
    run.font.name = "Times New Roman"
    run.font.size = Pt(9)
    fld_begin = OxmlElement("w:fldChar")
    fld_begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = " PAGE "
    fld_sep = OxmlElement("w:fldChar")
    fld_sep.set(qn("w:fldCharType"), "separate")
    fld_end = OxmlElement("w:fldChar")
    fld_end.set(qn("w:fldCharType"), "end")
    run._r.append(fld_begin)
    run._r.append(instr)
    run._r.append(fld_sep)
    run._r.append(fld_end)


def style_table_booktabs(table) -> None:
    """Apply clean academic booktabs-like horizontal rules and compact cell typography."""
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True

    tbl_pr = table._tbl.tblPr
    borders = parse_xml(
        f"""
        <w:tblBorders {nsdecls("w")}>
          <w:top w:val="single" w:sz="12" w:space="0" w:color="1F2933"/>
          <w:bottom w:val="single" w:sz="12" w:space="0" w:color="1F2933"/>
          <w:insideH w:val="single" w:sz="4" w:space="0" w:color="D0D7DE"/>
          <w:left w:val="none"/>
          <w:right w:val="none"/>
          <w:insideV w:val="none"/>
        </w:tblBorders>
        """
    )
    for old in tbl_pr.findall(qn("w:tblBorders")):
        tbl_pr.remove(old)
    tbl_pr.append(borders)

    for r_idx, row in enumerate(table.rows):
        for cell in row.cells:
            tc_pr = cell._tc.get_or_add_tcPr()
            # Compact cell padding
            mar = parse_xml(
                f"""
                <w:tcMar {nsdecls("w")}>
                  <w:top w:w="55" w:type="dxa"/>
                  <w:bottom w:w="55" w:type="dxa"/>
                  <w:left w:w="75" w:type="dxa"/>
                  <w:right w:w="75" w:type="dxa"/>
                </w:tcMar>
                """
            )
            for old in tc_pr.findall(qn("w:tcMar")):
                tc_pr.remove(old)
            tc_pr.append(mar)

            if r_idx == 0:
                shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="F2F5F8"/>')
                for old in tc_pr.findall(qn("w:shd")):
                    tc_pr.remove(old)
                tc_pr.append(shd)
                cell_borders = parse_xml(
                    f"""
                    <w:tcBorders {nsdecls("w")}>
                      <w:top w:val="single" w:sz="12" w:space="0" w:color="1F2933"/>
                      <w:bottom w:val="single" w:sz="8" w:space="0" w:color="1F2933"/>
                    </w:tcBorders>
                    """
                )
                for old in tc_pr.findall(qn("w:tcBorders")):
                    tc_pr.remove(old)
                tc_pr.append(cell_borders)

            for p in cell.paragraphs:
                p.paragraph_format.space_before = Pt(1)
                p.paragraph_format.space_after = Pt(1)
                p.paragraph_format.line_spacing = 1.05
                for run in p.runs:
                    run.font.name = "Times New Roman"
                    run.font.size = Pt(8.5)
                    if r_idx == 0:
                        run.font.bold = True


def postprocess_docx(docx_path: Path) -> None:
    """Apply journal typography, headers/footers, figure widths, and table borders."""
    doc = Document(str(docx_path))

    for section in doc.sections:
        section.page_width = Mm(210)
        section.page_height = Mm(297)
        section.top_margin = Inches(0.85)
        section.bottom_margin = Inches(0.85)
        section.left_margin = Inches(0.85)
        section.right_margin = Inches(0.85)

        header = section.header
        hp = header.paragraphs[0] if header.paragraphs else header.add_paragraph()
        hp.text = ""
        hp.alignment = WD_ALIGN_PARAGRAPH.LEFT
        hr1 = hp.add_run(
            "Manuscript V0.1 — Research-in-Progress Edition   |   "
            "Certifying Incremental Value in Delayed Off-Gas Soft Sensing"
        )
        hr1.font.name = "Times New Roman"
        hr1.font.size = Pt(8.5)
        hr1.font.italic = True
        hr1.font.color.rgb = RGBColor(0x4A, 0x55, 0x68)

        footer = section.footer
        fp = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
        fp.text = ""
        fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        add_page_number_field(fp)

    # Base Normal style
    if "Normal" in doc.styles:
        normal = doc.styles["Normal"]
        normal.font.name = "Times New Roman"
        normal.font.size = Pt(10.5)
        normal.font.color.rgb = RGBColor(0x18, 0x1C, 0x20)

    heading_sizes = {
        "Title": (15.5, True, RGBColor(0x10, 0x2A, 0x43)),
        "Subtitle": (10.5, False, RGBColor(0x33, 0x4E, 0x68)),
        "Author": (10.5, False, RGBColor(0x1F, 0x29, 0x33)),
        "Date": (9.5, True, RGBColor(0x48, 0x65, 0x81)),
        "Heading 1": (13.0, True, RGBColor(0x10, 0x2A, 0x43)),
        "Heading 2": (11.5, True, RGBColor(0x10, 0x2A, 0x43)),
        "Heading 3": (10.5, True, RGBColor(0x1F, 0x29, 0x33)),
    }
    for s_name, (pt_sz, is_bold, col) in heading_sizes.items():
        if s_name in doc.styles:
            st = doc.styles[s_name]
            st.font.name = "Times New Roman"
            st.font.size = Pt(pt_sz)
            st.font.bold = is_bold
            st.font.color.rgb = col

    # Scale inline shapes cleanly within printable page width (6.55 in max)
    max_width_emu = int(Inches(6.55))
    for shape in doc.inline_shapes:
        if shape.width and shape.width > max_width_emu:
            ratio = max_width_emu / float(shape.width)
            shape.width = max_width_emu
            shape.height = int(shape.height * ratio)

    # Format paragraphs and center figure drawings
    for p in doc.paragraphs:
        st_name = p.style.name if p.style else ""
        has_drawing = bool(p._p.findall(".//" + qn("w:drawing")))
        if has_drawing:
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_before = Pt(6)
            p.paragraph_format.space_after = Pt(4)
        elif st_name.startswith("Heading"):
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.keep_with_next = True
        elif st_name in ("Captioned Figure", "Image Caption", "Table Caption", "Caption"):
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            for r in p.runs:
                r.font.name = "Times New Roman"
                r.font.size = Pt(9.5)
        else:
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.space_after = Pt(4)

    for tbl in doc.tables:
        if len(tbl.rows) >= 2 and len(tbl.columns) >= 3:
            style_table_booktabs(tbl)

    doc.save(str(docx_path))


def verify_docx_ooxml(docx_path: Path) -> dict[str, object]:
    """Audit internal OOXML structure to verify genuine editability (no page-image hacks)."""
    ns = {
        "w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
        "m": "http://schemas.openxmlformats.org/officeDocument/2006/math",
    }
    with zipfile.ZipFile(docx_path, "r") as zf:
        names = zf.namelist()
        media_files = sorted(n for n in names if n.startswith("word/media/"))
        doc_xml = zf.read("word/document.xml")

    root = ET.fromstring(doc_xml)
    paragraphs = root.findall(".//w:p", ns)
    tables = root.findall(".//w:tbl", ns)
    data_tables = [t for t in tables if len(t.findall("./w:tr", ns)) >= 2]
    eq_layout_tables = [t for t in tables if len(t.findall("./w:tr", ns)) == 1]
    omath = root.findall(".//m:oMath", ns)
    omath_para = root.findall(".//m:oMathPara", ns)
    drawings = root.findall(".//w:drawing", ns)
    full_text = "".join(root.itertext())
    unresolved_refs = sorted(set(re.findall(r"\?\?:[A-Za-z0-9_:-]+", full_text)))

    report = {
        "docx_path": str(docx_path.relative_to(REPO_ROOT)),
        "file_size_bytes": docx_path.stat().st_size,
        "editable_paragraphs": len(paragraphs),
        "native_data_tables": len(data_tables),
        "numbered_equation_layout_tables": len(eq_layout_tables),
        "native_omml_math_spans": len(omath),
        "native_omml_display_equations": len(omath_para),
        "embedded_figure_drawings": len(drawings),
        "media_files": media_files,
        "unresolved_cross_references": unresolved_refs,
    }

    assert len(paragraphs) >= 120, f"Too few editable paragraphs: {len(paragraphs)}"
    assert len(data_tables) == 6, f"Expected 6 native Word data tables, found {len(data_tables)}"
    assert len(omath) >= 150, f"Expected native OMML equations, found only {len(omath)}"
    assert len(media_files) == 6, f"Expected 6 embedded figures, found {len(media_files)}: {media_files}"
    assert not unresolved_refs, f"Unresolved LaTeX cross-references in DOCX: {unresolved_refs}"
    return report


def main() -> None:
    aux_path = BUILD_DIR / "latex_aux" / "main.aux"
    main_tex_path = MANUSCRIPT_DIR / "main.tex"
    bib_path = PAPER_DIR / "references" / "references.bib"
    out_docx = DELIV_DIR / "Manuscript_V0.1.docx"
    DELIV_DIR.mkdir(parents=True, exist_ok=True)

    raw_tex = main_tex_path.read_text(encoding="utf-8")
    inlined_tex = inline_inputs(raw_tex, MANUSCRIPT_DIR)
    labels = parse_aux_labels(aux_path)
    prepped_tex = preprocess_tex_for_pandoc(inlined_tex, labels)

    with tempfile.NamedTemporaryFile(
        mode="w",
        suffix=".tex",
        dir=str(MANUSCRIPT_DIR),
        encoding="utf-8",
        delete=True,
    ) as tmp:
        tmp.write(prepped_tex)
        tmp.flush()

        resource_path = ":".join(
            [
                str(MANUSCRIPT_DIR),
                str(PAPER_DIR / "figures"),
                str(PAPER_DIR / "tables"),
                str(PAPER_DIR / "math"),
                str(PAPER_DIR / "references"),
            ]
        )
        cmd = [
            "pandoc",
            tmp.name,
            "--from=latex+raw_tex",
            "--to=docx",
            "--standalone",
            "--citeproc",
            f"--bibliography={bib_path}",
            f"--resource-path={resource_path}",
            f"--output={out_docx}",
        ]
        subprocess.run(cmd, cwd=str(MANUSCRIPT_DIR), check=True)

    postprocess_docx(out_docx)
    audit = verify_docx_ooxml(out_docx)
    audit_path = BUILD_DIR / "docx_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
