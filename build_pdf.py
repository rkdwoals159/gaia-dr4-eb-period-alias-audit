"""Convert README.ko.md to a print PDF using HTML styling (embedded high-DPI PNGs)
and headless Chrome or MS Edge (macOS / Windows / Linux)."""

import base64
import html
import re
import shutil
import subprocess
from pathlib import Path

BASE = Path(__file__).parent
MD_PATH = BASE / "README.ko.md"
HTML_PATH = BASE / "_report_print.html"
PDF_PATH = BASE / "REPORT_GAIA_DR4_ALIAS_AUDIT_KO.pdf"


def clean_math_body(s: str) -> str:
    # Unwrap font commands first so nested subscripts such as P_{\mathrm{EB}} resolve.
    s = re.sub(r"\\(?:mathrm|text)\{([^{}]*)\}", r"\1", s)
    s = s.replace("<", "&lt;").replace(">", "&gt;")
    s = s.replace(r"\lvert", "|").replace(r"\rvert", "|")
    s = s.replace(r"\{", "&#123;").replace(r"\}", "&#125;")
    for cmd, ent in ((r"\max", "max"), (r"\ge", "&ge;"), (r"\le", "&le;"), (r"\to", "&rarr;"),
                     (r"\phi", "&phi;"), (r"\chi", "&chi;")):
        s = re.sub(re.escape(cmd) + r"(?![A-Za-z])", ent, s)
    s = s.replace(r"\%", "%").replace(r"\pi", "&pi;")
    s = s.replace(r"\pm", "&plusmn;").replace(r"\approx", "&approx;").replace(r"\sim", "~")
    s = s.replace(r"\Rightarrow", "&rArr;").replace(r"\implies", "&rArr;").replace(r"\times", "&times;")
    s = s.replace(r"\Delta", "&Delta;").replace(r"\varpi", "&varpi;").replace(r"\sigma", "&sigma;")
    s = s.replace(r"\Theta", "&Theta;").replace(r"\omega", "&omega;").replace(r"\delta", "&delta;")
    s = s.replace(r"\cos", "cos").replace(r"\log", "log").replace(r"\in", "&isin;")
    s = s.replace(r"\odot", "&#9737;").replace(r"\circ", "&deg;")
    s = s.replace(r"\,", " ").replace(r"\ ", " ")
    s = re.sub(r"\\text\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\rm\s*", "", s)
    s = re.sub(r"\\sqrt\{([^}]+)\}", r"&radic;(\1)", s)
    s = re.sub(r"_\{([^}]+)\}", r"<sub>\1</sub>", s)
    s = re.sub(r"\^\{([^}]+)\}", r"<sup>\1</sup>", s)
    s = re.sub(r"_(&#?[A-Za-z0-9]+;|[A-Za-z0-9])", r"<sub>\1</sub>", s)
    s = re.sub(r"\^(&deg;|[A-Za-z0-9])", r"<sup>\1</sup>", s)
    # Fix degree sign inside sup -> bare degree sign
    s = s.replace("<sup>&deg;</sup>", "&deg;")
    s = s.replace("{", "").replace("}", "")
    return s


def inline_format(text: str) -> str:
    # Display equation $$...$$
    if text.startswith("$$") and text.endswith("$$"):
        return f'<div class="eq">{clean_math_body(text[2:-2].strip())}</div>'

    # Inline math $...$
    text = re.sub(r"\$([^$\n]+)\$", lambda m: f'<span class="math">{clean_math_body(m.group(1))}</span>', text)
    # Code spans
    text = re.sub(r"`([^`]+)`", lambda m: f"<code>{html.escape(m.group(1))}</code>", text)
    # Links [label](url) -> keep clean bold text
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"<strong>\1</strong>", text)
    # Bold & Italic
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", text)
    return text


def md_to_html(md_text: str) -> str:
    lines = md_text.splitlines()
    out = []
    in_ul = False
    in_ol = False
    in_code = False
    in_table = False
    table_rows = []
    in_bq = False

    def close_lists():
        nonlocal in_ul, in_ol
        if in_ul:
            out.append("</ul>")
            in_ul = False
        if in_ol:
            out.append("</ol>")
            in_ol = False

    def flush_table():
        nonlocal in_table, table_rows
        if not in_table:
            return
        out.append("<table>")
        for idx, row in enumerate(table_rows):
            if idx == 1 and all(re.match(r"^:?-{1,}:?$", c.strip()) for c in row):
                continue
            tag = "th" if idx == 0 else "td"
            out.append("<tr>" + "".join(f"<{tag}>{inline_format(c.strip())}</{tag}>" for c in row) + "</tr>")
        out.append("</table>")
        in_table = False
        table_rows = []

    for ln in lines:
        s = ln.rstrip()

        if s.startswith("```"):
            close_lists()
            flush_table()
            if not in_code:
                out.append("<pre><code>")
                in_code = True
            else:
                out.append("</code></pre>")
                in_code = False
            continue
        if in_code:
            out.append(html.escape(ln))
            continue

        if s.startswith("|") and s.endswith("|"):
            close_lists()
            cells = [c for c in s.strip("|").split("|")]
            in_table = True
            table_rows.append(cells)
            continue
        else:
            flush_table()

        if s.startswith(">"):
            close_lists()
            content = s.lstrip(">").strip()
            if not in_bq:
                out.append("<blockquote>")
                in_bq = True
            out.append(f"<p>{inline_format(content)}</p>")
            continue
        elif in_bq:
            out.append("</blockquote>")
            in_bq = False

        if not s.strip():
            close_lists()
            continue

        # GitHub-only chrome (language switch, shields.io badges) has no place in print
        if s.startswith(("<p ", "</p>", "[![")) or s.strip().startswith("<a href"):
            continue

        if s.strip() == "---":
            close_lists()
            out.append("<hr/>")
            continue

        # Image ![alt](path)
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", s.strip())
        if m_img:
            close_lists()
            alt, rel = m_img.group(1), m_img.group(2)
            img_path = (BASE / rel).resolve()
            if img_path.exists():
                b64 = base64.b64encode(img_path.read_bytes()).decode("ascii")
                out.append(f'<div class="fig"><img src="data:image/png;base64,{b64}" alt="{html.escape(alt)}"/></div>')
            continue

        # Display equation $$...$$
        if s.strip().startswith("$$") and s.strip().endswith("$$"):
            close_lists()
            out.append(inline_format(s.strip()))
            continue

        # Headings
        m_h = re.match(r"^(#{1,3})\s+(.*)$", s)
        if m_h:
            close_lists()
            lvl = len(m_h.group(1))
            out.append(f"<h{lvl}>{inline_format(m_h.group(2))}</h{lvl}>")
            continue

        # Lists (preserve explicit numbering for ordered items so nested bullets don't reset counter!)
        m_ol = re.match(r"^\s*(\d+)\.\s+(.*)$", s)
        m_ul = re.match(r"^\s*[-*]\s+(.*)$", s)
        if m_ol:
            if in_ul:
                out.append("</ul>")
                in_ul = False
            num, body_ol = m_ol.group(1), m_ol.group(2)
            out.append(f'<p class="ol-item"><strong>{num}.</strong> {inline_format(body_ol)}</p>')
            continue
        if m_ul:
            if not in_ul:
                out.append("<ul>")
                in_ul = True
            out.append(f"<li>{inline_format(m_ul.group(1))}</li>")
            continue

        close_lists()
        out.append(f"<p>{inline_format(s)}</p>")

    close_lists()
    flush_table()
    if in_bq:
        out.append("</blockquote>")
    return "\n".join(out)


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = md_to_html(md_text)
    full_html = f"""<!DOCTYPE html>
<html lang="ko">
<head>
<meta charset="utf-8"/>
<title>ESA Gaia DR4 식쌍성 SB2 주기 별칭 독립 점검 및 TESS 검증</title>
<style>
  @page {{
    size: A4;
    margin: 11mm 15mm 11mm 15mm;
  }}
  body {{
    font-family: 'Pretendard', 'Apple SD Gothic Neo', 'Malgun Gothic', sans-serif;
    font-size: 9.4pt;
    line-height: 1.5;
    color: #1a1a1a;
    max-width: 100%;
  }}
  h1 {{
    font-size: 15.5pt;
    color: #0b2545;
    border-bottom: 2px solid #0b2545;
    padding-bottom: 6px;
    margin-top: 0;
    margin-bottom: 10px;
  }}
  h2 {{
    font-size: 12pt;
    color: #0b2545;
    border-left: 4px solid #1f77b4;
    padding-left: 8px;
    margin-top: 18px;
    margin-bottom: 8px;
    page-break-after: avoid;
  }}
  h3 {{
    font-size: 10.4pt;
    color: #1e3a5f;
    margin-top: 12px;
    margin-bottom: 5px;
    page-break-after: avoid;
  }}
  p {{ margin: 5px 0 7px 0; }}
  p.ol-item {{ margin: 6px 0 4px 0; padding-left: 6px; }}
  ul, ol {{ margin: 3px 0 7px 0; padding-left: 22px; }}
  li {{ margin-bottom: 2px; }}
  table {{
    width: 100%;
    border-collapse: collapse;
    margin: 8px 0 12px 0;
    font-size: 8.4pt;
    page-break-inside: avoid;
  }}
  th, td {{
    border: 1px solid #cbd5e1;
    padding: 5px 7px;
    text-align: left;
    vertical-align: top;
  }}
  th, td {{ word-break: keep-all; overflow-wrap: anywhere; }}
  th {{
    background: #eef3f9;
    color: #0b2545;
    font-weight: 700;
  }}
  tr:nth-child(even) td {{ background: #fafcff; }}
  code {{
    font-family: 'Consolas', 'D2Coding', monospace;
    font-size: 8.5pt;
    background: #f1f5f9;
    padding: 1px 4px;
    border-radius: 3px;
    color: #0f172a;
  }}
  pre {{
    background: #f8fafc;
    border: 1px solid #cbd5e1;
    border-radius: 4px;
    padding: 8px 10px;
    font-size: 8.3pt;
    overflow-x: auto;
    page-break-inside: avoid;
  }}
  pre code {{ background: transparent; padding: 0; }}
  blockquote {{
    background: #f0f6fc;
    border-left: 4px solid #1f77b4;
    margin: 10px 0;
    padding: 7px 12px;
    font-size: 9pt;
    page-break-inside: avoid;
  }}
  .eq {{
    text-align: center;
    font-family: 'Cambria Math', 'Times New Roman', serif;
    font-size: 10.5pt;
    margin: 8px 0;
    padding: 6px;
    background: #f8fafc;
    border-radius: 4px;
  }}
  .math {{
    font-family: 'Cambria Math', 'Times New Roman', serif;
  }}
  .fig {{
    text-align: center;
    margin: 10px 0 4px 0;
    page-break-inside: avoid;
  }}
  .fig img {{
    max-width: 80%;
    height: auto;
    border: 1px solid #e2e8f0;
    border-radius: 4px;
  }}
  hr {{
    border: none;
    border-top: 1px solid #e2e8f0;
    margin: 12px 0;
  }}
</style>
</head>
<body>
{body}
</body>
</html>"""

    HTML_PATH.write_text(full_html, encoding="utf-8")
    print(f"Wrote print HTML -> {HTML_PATH}")

    # Find a Chromium-based browser
    edge_candidates = [
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        *filter(None, map(shutil.which, ("google-chrome", "chromium", "msedge"))),
    ]
    browser = next((p for p in edge_candidates if Path(p).exists()), None)
    if not browser:
        raise FileNotFoundError("Neither MS Edge nor Chrome found for headless PDF export.")

    cmd = [
        browser,
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH.resolve()}",
        HTML_PATH.resolve().as_uri(),
    ]
    print(f"Rendering PDF via {browser}...")
    subprocess.run(cmd, check=True, timeout=60)
    print(f"PDF generated: {PDF_PATH} ({PDF_PATH.stat().st_size / 1024:.1f} KB)")
    # Clean up temporary HTML
    HTML_PATH.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
