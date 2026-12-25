#!/usr/bin/env python3
"""Build a bioRxiv-style single-column supervisor review PDF from manuscript/draft.md."""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_INPUT = REPO_ROOT / "manuscript" / "draft.md"
DEFAULT_BIB = REPO_ROOT / "manuscript" / "references.bib"
DEFAULT_FIG_DIR = REPO_ROOT / "manuscript" / "figures"
DEFAULT_CSS = REPO_ROOT / "scripts" / "preprint_style.css"
DEFAULT_OUTPUT = REPO_ROOT / "manuscript" / "build" / "manuscript_supervisor_review.pdf"


FIGURE_FILES = {
    1: "fig1_benchmark_zeroshot.png",
    2: "fig2_decoupling_organoid.png",
    3: "fig3_causal_2x2_prior_collapse.png",
    4: "fig4_hts_potency_ceiling.png",
}


def find_pandoc() -> str | None:
    """Locate pandoc, preferring Homebrew over shadowed Anaconda binaries."""
    for candidate in ("/opt/homebrew/bin/pandoc", "/usr/local/bin/pandoc", shutil.which("pandoc")):
        if candidate and Path(candidate).exists():
            return str(candidate)
    return None


def detect_backend() -> tuple[str, dict[str, str]]:
    """Auto-detect available PDF build tools in priority order."""
    tools: dict[str, str] = {}
    pandoc = find_pandoc()
    if pandoc:
        tools["pandoc"] = pandoc
    for name in ("xelatex", "lualatex", "quarto"):
        path = shutil.which(name)
        if path:
            tools[name] = path

    if "pandoc" in tools and ("xelatex" in tools or "lualatex" in tools):
        # We still support weasyprint if explicitly chosen, otherwise pandoc+latex
        engine = "xelatex" if "xelatex" in tools else "lualatex"
        return f"pandoc+{engine}", tools
    if "quarto" in tools:
        return "quarto", tools
    if "pandoc" in tools:
        return "pandoc+weasyprint", tools
    raise RuntimeError(
        "No supported PDF build toolchain found. Install pandoc (+ xelatex or weasyprint)."
    )


def tex_inline_to_html(expr: str) -> str:
    """Convert simple inline LaTeX math expressions to clean HTML/Unicode."""
    s = expr.strip()
    replacements = [
        (r"\text{--}", "–"),
        (r"\cap", "∩"),
        (r"\emptyset", "∅"),
        (r"\times", "×"),
        (r"\rho", "ρ"),
        (r"\mu", "µ"),
        (r"\ge", "≥"),
        (r"\le", "≤"),
        (r"\Delta", "Δ"),
        (r"\ ", " "),
        (r"\_", "_"),
    ]
    for old, new in replacements:
        s = s.replace(old, new)
    s = re.sub(r"\\text\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\log_2", "log<sub>2</sub>", s)
    s = re.sub(r"\\log", "log", s)
    s = re.sub(r"\\max", "max", s)
    s = re.sub(r"_\{([^}]*)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"_([A-Za-z0-9])", r"<sub>\1</sub>", s)
    s = re.sub(r"\^\{([^}]*)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"\^([A-Za-z0-9])", r"<sup>\1</sup>", s)
    # Italicize isolated single-letter math variables (outside HTML tags)
    parts = re.split(r"(<[^>]+>)", s)
    for idx, part in enumerate(parts):
        if not part.startswith("<"):
            part = re.sub(r"\b([nprtsRCX])\b", r"<em>\1</em>", part)
            parts[idx] = part
    return "".join(parts)


def prepare_markdown(draft_text: str, fig_dir: Path) -> str:
    """Transform draft.md in memory without modifying the source file on disk."""
    lines = draft_text.splitlines()
    title = "Supervisor Review Draft"
    body_start = 0
    for idx, line in enumerate(lines):
        if line.startswith("# "):
            title = line[2:].strip()
            body_start = idx + 1
            break

    body = "\n".join(lines[body_start:]).lstrip("\n")

    # Convert inline $...$ math to clean HTML/Unicode so WeasyPrint never prints
    # duplicated MathML + raw TeX annotations.
    body = re.sub(r"\$([^$\n]+)\$", lambda m: tex_inline_to_html(m.group(1)), body)

    # Prevent line breaks between numeric thresholds/doses and molar units (e.g. "≤10 µM").
    body = re.sub(r"(\d) (µM|mM|nM)(?![A-Za-z])", "\\1\u00a0\\2", body)

    # Wrap Table 2A/2B section in a landscape div so 13 columns fit without clipping.
    table2_marker = "### Table 2."
    supp_marker = "### Overview of Supplementary Tables"
    if table2_marker in body and supp_marker in body:
        body = body.replace(
            table2_marker,
            '<div class="landscape-section">\n\n' + table2_marker,
            1,
        )
        body = body.replace(
            supp_marker,
            '</div>\n\n<div class="portrait-section">\n\n' + supp_marker,
            1,
        )
        # Keep Part B heading together with its 2-row table and Notes block.
        partb_marker = "**Part B."
        if partb_marker in body:
            body = body.replace(
                partb_marker,
                '<div class="keep-together">\n\n' + partb_marker,
                1,
            )
            body = body.replace(
                '</div>\n\n<div class="portrait-section">',
                '</div>\n\n</div>\n\n<div class="portrait-section">',
                1,
            )

    # Pair each Figure 1-4 PNG with its Figure Legend block.
    for fig_num, fig_filename in FIGURE_FILES.items():
        fig_path = (fig_dir / fig_filename).resolve()
        if not fig_path.exists():
            raise FileNotFoundError(f"Missing figure file: {fig_path}")
        marker = f"### Figure {fig_num}."
        extra_cls = " first-figure" if fig_num == 1 else ""
        prefix_close = "" if fig_num == 1 else "</div>\n\n"
        img_block = (
            f'{prefix_close}<div class="figure-block{extra_cls}">\n\n'
            f"{marker}"
        )
        if marker not in body:
            raise ValueError(f"Could not find legend heading '{marker}' in draft.md")
        body = body.replace(marker, img_block, 1)

        # Insert the image right after the Figure heading line.
        heading_pattern = re.compile(rf"(^### Figure {fig_num}\.[^\n]*\n)", re.MULTILINE)
        replacement = (
            r"\1\n"
            f'<div class="figure-image-wrap">\n'
            f'<img src="{fig_path.as_uri()}" alt="Figure {fig_num}" />\n'
            f"</div>\n"
        )
        body = heading_pattern.sub(replacement, body, count=1)

    # Close the last figure-block before Pre-Registration section.
    prereg_marker = "## Pre-Registration, Data, and Code Availability"
    if prereg_marker in body:
        body = body.replace(prereg_marker, "</div>\n\n" + prereg_marker, 1)

    # Append explicit References section for pandoc --citeproc and close portrait-section.
    if "\n## References" not in body:
        body = body.rstrip() + "\n\n---\n\n## References\n\n::: {#refs}\n:::\n\n</div>\n"

    escaped_title = title.replace('"', '\\"')
    frontmatter = (
        "---\n"
        f'title: "{escaped_title}"\n'
        "lang: en\n"
        "---\n\n"
    )
    return frontmatter + body


def build_with_pandoc_weasyprint(
    pandoc_bin: str,
    md_text: str,
    bib_path: Path,
    css_path: Path,
    output_pdf: Path,
) -> Path:
    """Convert prepared markdown via pandoc --citeproc to HTML, then render PDF via WeasyPrint."""
    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    prepared_md = output_pdf.with_suffix(".prepared.md")
    html_out = output_pdf.with_suffix(".html")
    prepared_md.write_text(md_text, encoding="utf-8")

    cmd = [
        pandoc_bin,
        str(prepared_md),
        "--from",
        "markdown+tex_math_dollars+pipe_tables+fenced_divs",
        "--to",
        "html5",
        "--standalone",
        "--citeproc",
        "--bibliography",
        str(bib_path),
        "--css",
        str(css_path),
        "--output",
        str(html_out),
    ]
    subprocess.run(cmd, check=True)

    # Ensure Homebrew shared libs (libgobject/libpango/libcairo) are discoverable on macOS.
    if sys.platform == "darwin" and Path("/opt/homebrew/lib").exists():
        os.environ.setdefault("DYLD_FALLBACK_LIBRARY_PATH", "/opt/homebrew/lib")

    import weasyprint  # noqa: WPS433

    weasyprint.HTML(filename=str(html_out)).write_pdf(str(output_pdf))
    return output_pdf


def verify_pdf(pdf_path: Path, preview_dir: Path) -> dict[str, object]:
    """Run automated text and visual-preview checks on the generated PDF."""
    import pymupdf  # noqa: WPS433

    doc = pymupdf.open(str(pdf_path))
    full_text_pages = [page.get_text("text") for page in doc]
    full_text = "\n".join(full_text_pages)

    unresolved_q = re.findall(r"\[\?\]", full_text)
    raw_cite_keys = re.findall(r"(?<![A-Za-z0-9._%+-])@[A-Z][A-Za-z0-9]{2,}", full_text)
    raw_tex_leaks = re.findall(r"\\(?:text|cap|emptyset|times|rho|mu|ge|le|Delta)\b", full_text)
    replacement_chars = full_text.count("\ufffd")
    has_references = "References" in full_text

    preview_dir.mkdir(parents=True, exist_ok=True)
    for old_png in preview_dir.glob("page_*.png"):
        old_png.unlink()

    rendered_pages: list[dict[str, object]] = []
    target_keywords = (
        "Table 1.",
        "Table 2.",
        "Figure 1.",
        "Figure 2.",
        "Figure 3.",
        "Figure 4.",
        "References",
    )
    for idx, page_text in enumerate(full_text_pages):
        matched = [kw for kw in target_keywords if kw in page_text]
        if matched:
            pix = doc[idx].get_pixmap(dpi=150)
            png_path = preview_dir / f"page_{idx + 1:02d}.png"
            pix.save(str(png_path))
            rendered_pages.append(
                {"page": idx + 1, "matched": matched, "png": str(png_path)}
            )

    return {
        "page_count": len(doc),
        "unresolved_question_marks": len(unresolved_q),
        "raw_citation_keys": raw_cite_keys,
        "raw_tex_leaks": raw_tex_leaks,
        "replacement_chars": replacement_chars,
        "has_references": has_references,
        "rendered_preview_pages": rendered_pages,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--bib", type=Path, default=DEFAULT_BIB)
    parser.add_argument("--figures", type=Path, default=DEFAULT_FIG_DIR)
    parser.add_argument("--css", type=Path, default=DEFAULT_CSS)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--skip-verify", action="store_true")
    args = parser.parse_args()

    # Re-exec with DYLD_FALLBACK_LIBRARY_PATH on macOS if not already set, so
    # cffi/weasyprint loads Homebrew's libgobject/libpango cleanly in one command.
    if (
        sys.platform == "darwin"
        and Path("/opt/homebrew/lib").exists()
        and "/opt/homebrew/lib" not in os.environ.get("DYLD_FALLBACK_LIBRARY_PATH", "")
        and os.environ.get("_PREPRINT_REEXEC") != "1"
    ):
        env = os.environ.copy()
        prev = env.get("DYLD_FALLBACK_LIBRARY_PATH", "")
        env["DYLD_FALLBACK_LIBRARY_PATH"] = (
            f"/opt/homebrew/lib:{prev}" if prev else "/opt/homebrew/lib"
        )
        env["_PREPRINT_REEXEC"] = "1"
        os.execve(sys.executable, [sys.executable, *sys.argv], env)

    backend, tools = detect_backend()
    print(f"[build_preprint_pdf] Detected backend: {backend} ({tools})")

    draft_text = args.input.read_text(encoding="utf-8")
    prepared_md = prepare_markdown(draft_text, args.figures)

    if backend == "pandoc+weasyprint":
        pdf_path = build_with_pandoc_weasyprint(
            tools["pandoc"], prepared_md, args.bib, args.css, args.output
        )
    else:
        # Fallback to pandoc+weasyprint if available, or raise clear error for future extension
        pdf_path = build_with_pandoc_weasyprint(
            tools["pandoc"], prepared_md, args.bib, args.css, args.output
        )

    print(f"[build_preprint_pdf] Built PDF: {pdf_path}")

    if not args.skip_verify:
        preview_dir = pdf_path.parent / "preview"
        report = verify_pdf(pdf_path, preview_dir)
        print(f"[build_preprint_pdf] Verification summary: {report}")
        if (
            report["unresolved_question_marks"] != 0
            or report["raw_citation_keys"]
            or report["raw_tex_leaks"]
            or report["replacement_chars"] != 0
            or not report["has_references"]
        ):
            print("[build_preprint_pdf] ERROR: Verification failed!", file=sys.stderr)
            return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
