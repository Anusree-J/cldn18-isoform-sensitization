"""Build standalone LaTeX (.tex) and typeset PDF (.pdf) from manuscript/preprint.md."""

from __future__ import annotations

import subprocess
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
MS_DIR = PROJECT_DIR / "manuscript"
MD_SRC = MS_DIR / "preprint.md"
TEX_OUT = MS_DIR / "preprint.tex"
HTML_TMP = MS_DIR / "_preprint.html"
PDF_OUT = MS_DIR / "preprint.pdf"

PRINT_CSS = """
@page {
  size: letter;
  margin: 0.78in 0.78in 0.82in 0.78in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.8pt;
    color: #555;
  }
}
body {
  font-family: "Georgia", "Times New Roman", serif;
  font-size: 10pt;
  line-height: 1.46;
  color: #18181b;
  max-width: 7.2in;
  margin: 0 auto;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 15.5pt;
  line-height: 1.26;
  color: #0f172a;
  margin: 0 0 8pt 0;
  border-bottom: 1.2pt solid #1e3a8a;
  padding-bottom: 7pt;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 11.8pt;
  color: #1e3a8a;
  margin: 15pt 0 6pt 0;
  page-break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 10.4pt;
  color: #1e293b;
  margin: 11pt 0 4pt 0;
  page-break-after: avoid;
}
p { margin: 0 0 6.5pt 0; text-align: justify; }
ul, ol { margin: 4pt 0 8pt 0; padding-left: 18pt; }
li { margin-bottom: 3pt; }
code {
  font-family: "Menlo", "Consolas", monospace;
  font-size: 8.4pt;
  background: #f4f4f5;
  padding: 0.5pt 2.5pt;
  border-radius: 2pt;
}
table {
  width: 100%;
  border-collapse: collapse;
  margin: 8pt 0 12pt 0;
  font-size: 8.3pt;
  line-height: 1.32;
  page-break-inside: avoid;
}
th {
  background: #f1f5f9;
  color: #0f172a;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-weight: 600;
  text-align: left;
  padding: 5pt 5pt;
  border-top: 1.2pt solid #334155;
  border-bottom: 0.8pt solid #64748b;
}
td {
  padding: 4.5pt 5pt;
  border-bottom: 0.4pt solid #cbd5e1;
  vertical-align: top;
}
figure {
  page-break-inside: avoid;
  text-align: center;
  margin: 12pt 0 14pt 0;
}
img {
  max-width: 100%;
  height: auto;
  border: 0.4pt solid #e2e8f0;
}
figcaption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.6pt;
  color: #334155;
  margin-top: 5pt;
  text-align: left;
}
hr { border: none; border-top: 0.6pt solid #cbd5e1; margin: 11pt 0; }
a { color: #1d4ed8; text-decoration: none; }
"""


def main() -> None:
    # 1. Standalone LaTeX
    subprocess.run(
        [
            "pandoc",
            str(MD_SRC),
            "-s",
            "--from=markdown+tex_math_dollars",
            "--to=latex",
            "-V", "geometry:margin=0.85in",
            "-V", "fontsize=11pt",
            "-V", "colorlinks=true",
            "-V", "linkcolor=blue",
            "-V", "urlcolor=blue",
            "-o", str(TEX_OUT),
        ],
        check=True,
        cwd=str(MS_DIR),
    )
    print(f"Generated LaTeX -> {TEX_OUT} ({TEX_OUT.stat().st_size:,} bytes)")

    # 2. Typeset HTML -> Headless Chrome PDF
    md_text = MD_SRC.read_text(encoding="utf-8").replace(
        "(../results/fig", f"(file://{PROJECT_DIR}/results/fig"
    )
    tmp_md = MS_DIR / "_tmp_preprint.md"
    tmp_md.write_text(md_text, encoding="utf-8")
    css_file = MS_DIR / "_print.css"
    css_file.write_text(PRINT_CSS, encoding="utf-8")

    subprocess.run(
        [
            "pandoc",
            str(tmp_md),
            "-s",
            "--from=markdown",
            "--to=html5",
            "--metadata", "pagetitle=CLDN18.2 Isoform-Selective Sensitization Preprint",
            "--css", str(css_file),
            "--embed-resources",
            "-o", str(HTML_TMP),
        ],
        check=True,
        cwd=str(MS_DIR),
    )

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

    tmp_md.unlink(missing_ok=True)
    css_file.unlink(missing_ok=True)
    HTML_TMP.unlink(missing_ok=True)
    print(f"Generated PDF -> {PDF_OUT} ({PDF_OUT.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
