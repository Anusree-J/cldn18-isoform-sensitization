"""Build DeepMind technical-report style A4 PDF and standalone LaTeX from manuscript/preprint.md."""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
MS_DIR = PROJECT_DIR / "manuscript"
MD_SRC = MS_DIR / "preprint.md"
TEX_OUT = MS_DIR / "preprint.tex"
HTML_TMP = MS_DIR / "_preprint.html"
PDF_OUT = MS_DIR / "preprint.pdf"

DEEPMIND_REPORT_CSS = """
@page {
  size: A4;
  margin: 24mm 23mm 24mm 23mm;
  @top-center {
    content: "Isoform-Selective Pharmacological Induction of CLDN18.2";
    font-family: "STIX Two Text", "Times New Roman", serif;
    font-size: 8.4pt;
    color: #111111;
    border-bottom: 0.5pt solid #111111;
    width: 100%;
    padding-bottom: 3pt;
    margin-bottom: 8pt;
  }
  @bottom-right {
    content: counter(page);
    font-family: "STIX Two Text", "Times New Roman", serif;
    font-size: 8.6pt;
    color: #111111;
  }
  @bottom-center {
    content: "";
    border-top: 0.5pt solid #111111;
    width: 100%;
    margin-top: 6pt;
  }
}

@page :first {
  margin-top: 20mm;
  @top-center {
    content: "2026-12-03";
    font-family: "STIX Two Text", "Times New Roman", serif;
    font-style: italic;
    font-size: 8.8pt;
    text-align: right;
    border-bottom: 0.6pt solid #111111;
    width: 100%;
    padding-bottom: 3pt;
  }
  @bottom-center { content: none; border: none; }
  @bottom-right { content: none; }
}

body {
  font-family: "STIX Two Text", "STIX Two Math", "Times New Roman", serif;
  font-size: 10.2pt;
  line-height: 1.46;
  color: #111111;
  margin: 0;
  padding: 0;
}

h1 {
  font-family: "STIX Two Text", "Times New Roman", serif;
  font-size: 20.5pt;
  font-weight: 700;
  line-height: 1.18;
  color: #000000;
  margin: 10pt 0 14pt 0;
  text-align: left;
  border: none;
}

h2 {
  font-family: "STIX Two Text", "Times New Roman", serif;
  font-size: 13pt;
  font-weight: 700;
  color: #000000;
  margin: 18pt 0 7pt 0;
  page-break-after: avoid;
}

h3 {
  font-family: "STIX Two Text", "Times New Roman", serif;
  font-size: 10.8pt;
  font-weight: 700;
  color: #000000;
  margin: 13pt 0 5pt 0;
  page-break-after: avoid;
}

p {
  margin: 0 0 7.5pt 0;
  text-align: justify;
  hyphens: auto;
}

.abstract-block {
  margin-top: 11pt;
  margin-bottom: 10pt;
  font-size: 9.0pt;
  line-height: 1.36;
  color: #0f172a;
}

.abstract-label {
  font-family: "STIX Two Text", "Times New Roman", serif;
  font-size: 10.5pt;
  font-weight: 700;
  color: #000000;
  margin-bottom: 4pt;
  letter-spacing: 0.01em;
}

.abstract-label p {
  margin: 0 0 4pt 0;
  text-align: left;
}

.abstract-block p {
  text-align: justify;
}

.page1-footnote {
  position: relative;
  margin-top: 14pt;
  padding-top: 6pt;
  border-top: 0.5pt solid #444444;
  font-size: 8.0pt;
  line-height: 1.35;
  color: #333333;
}

.page-break {
  page-break-after: always;
}

ul, ol {
  margin: 5pt 0 9pt 0;
  padding-left: 18pt;
}

li {
  margin-bottom: 4pt;
  text-align: justify;
}

code {
  font-family: "Menlo", "SF Mono", "Consolas", monospace;
  font-size: 8.3pt;
  color: #1e293b;
  background: transparent;
  padding: 0;
  overflow-wrap: anywhere;
}

.cite, .xref {
  color: #1d4ed8;
}

.table-title {
  margin: 14pt 0 5pt 0;
  font-size: 9.2pt;
  line-height: 1.35;
  color: #111111;
  page-break-after: avoid;
}

table {
  width: 100%;
  border-collapse: collapse;
  margin: 4pt 0 14pt 0;
  font-size: 8.1pt;
  line-height: 1.32;
  page-break-inside: avoid;
}

thead tr {
  border-top: 1.1pt solid #111111;
  border-bottom: 0.7pt solid #111111;
}

th {
  font-family: "STIX Two Text", "Times New Roman", serif;
  font-weight: 700;
  text-align: left;
  padding: 4.5pt 4.5pt;
  color: #000000;
  background: #ffffff;
}

tbody tr:nth-child(even) {
  background: #f8fafc;
}

tbody tr:last-child {
  border-bottom: 1.1pt solid #111111;
}

td {
  padding: 4pt 4.5pt;
  vertical-align: top;
  border: none;
}

.figure-block {
  page-break-inside: avoid;
  margin: 14pt 0 16pt 0;
}

.figure-block img {
  display: block;
  width: 100%;
  height: auto;
  margin: 0 auto 7pt auto;
  border: none;
}

.caption {
  font-size: 9.0pt;
  line-height: 1.40;
  text-align: justify;
  color: #111111;
}

hr {
  display: none;
}

a {
  color: #1d4ed8;
  text-decoration: none;
}
"""


def colorize_academic_refs(html: str) -> str:
    """Style bracketed citations [1, 2] and Figure/Table cross-references in academic blue, never inside HTML tags."""
    parts = re.split(r"(<[^>]+>)", html)
    for i in range(0, len(parts), 2):
        txt = parts[i]
        txt = re.sub(r"(\[[0-9,\s–-]+\])", r'<span class="cite">\1</span>', txt)
        txt = re.sub(
            r"\b((?:Figure|Table)\s+\d+(?:[a-z](?:[–-][a-z])?(?:,\s*[a-z])?)?)\b",
            r'<span class="xref">\1</span>',
            txt,
        )
        parts[i] = txt
    return "".join(parts)


def main() -> None:
    md_raw = MD_SRC.read_text(encoding="utf-8")

    # 1. Generate clean standalone LaTeX (stripping HTML wrapper divs cleanly for LaTeX)
    tex_md = re.sub(r"</?div[^>]*>", "", md_raw)
    tex_md = re.sub(
        r'<img src="([^"]+)" alt="([^"]+)"\s*/>',
        r"![\2](\1)",
        tex_md,
    )
    tmp_tex_md = MS_DIR / "_tmp_tex.md"
    tmp_tex_md.write_text(tex_md, encoding="utf-8")
    subprocess.run(
        [
            "pandoc",
            str(tmp_tex_md),
            "-s",
            "--from=markdown+tex_math_dollars",
            "--to=latex",
            "-V", "papersize=a4",
            "-V", "geometry:margin=24mm",
            "-V", "fontsize=11pt",
            "-V", "colorlinks=true",
            "-V", "linkcolor=blue",
            "-V", "urlcolor=blue",
            "-o", str(TEX_OUT),
        ],
        check=True,
        cwd=str(MS_DIR),
    )
    tmp_tex_md.unlink(missing_ok=True)
    print(f"Generated LaTeX -> {TEX_OUT} ({TEX_OUT.stat().st_size:,} bytes)")

    # 2. Build DeepMind-style A4 HTML + Headless Chrome PDF
    html_md = md_raw.replace("../results/fig", f"file://{PROJECT_DIR}/results/fig")
    tmp_html_md = MS_DIR / "_tmp_html.md"
    tmp_html_md.write_text(html_md, encoding="utf-8")
    css_file = MS_DIR / "_deepmind.css"
    css_file.write_text(DEEPMIND_REPORT_CSS, encoding="utf-8")

    subprocess.run(
        [
            "pandoc",
            str(tmp_html_md),
            "-s",
            "--from=markdown+raw_html",
            "--to=html5",
            "--metadata", "pagetitle=Isoform-Selective Pharmacological Induction of CLDN18.2",
            "--css", str(css_file),
            "-o", str(HTML_TMP),
        ],
        check=True,
        cwd=str(MS_DIR),
    )

    html_txt = HTML_TMP.read_text(encoding="utf-8")
    # Apply subtle blue academic coloring ONLY inside body prose (not inside <style> or tags)
    head_part, body_part = html_txt.split("<body>", 1)
    # Protect caption lead "Figure X |" from turning blue inside caption headings
    body_colored = colorize_academic_refs(body_part)
    body_colored = re.sub(
        r'<strong><span class="xref">(Figure \d+|Table \d+)</span>',
        r"<strong>\1",
        body_colored,
    )
    HTML_TMP.write_text(head_part + "<body>" + body_colored, encoding="utf-8")

    chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    subprocess.run(
        [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-pdf-header-footer",
            f"--print-to-pdf={PDF_OUT}",
            f"file://{HTML_TMP}",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )

    tmp_html_md.unlink(missing_ok=True)
    css_file.unlink(missing_ok=True)
    HTML_TMP.unlink(missing_ok=True)
    print(f"Generated PDF -> {PDF_OUT} ({PDF_OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
