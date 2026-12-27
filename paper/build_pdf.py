#!/usr/bin/env python3
"""Build paper3.pdf from paper3.md (Markdown -> HTML -> headless Chrome), matching the Paper 2 layout."""
import os, re, subprocess, sys
import markdown

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "paper3.md")).read()
body = markdown.markdown(src, extensions=["tables", "sane_lists"])
# bold caption line directly after each figure image
body = re.sub(r"(</p>\s*)<p><strong>(Figure \d\.)</strong>", r"\1<p class=\"caption\"><strong>\2</strong>", body)

css = """
@page { size: Letter; margin: 0.85in 0.85in 0.9in 0.85in; }
html { -webkit-print-color-adjust: exact; print-color-adjust: exact; }
body { font-family: 'Tinos', 'Times New Roman', serif; font-size: 10.6pt; line-height: 1.42; color: #1b1b1b; }
h1 { font-size: 19pt; line-height: 1.2; margin: 0 0 10px 0; color: #111; }
h2 { font-size: 15pt; color: #1f4e79; margin: 20px 0 8px 0; page-break-after: avoid; }
h3 { font-size: 12pt; color: #1f4e79; margin: 14px 0 6px 0; page-break-after: avoid; }
p { margin: 0 0 8px 0; text-align: justify; hyphens: auto; }
hr { border: 0; border-top: 1.2px solid #1f4e79; margin: 10px 0; }
code { font-family: 'DejaVu Sans Mono', monospace; font-size: 9pt; background: #f1f3f5; padding: 0 2px; }
a { color: #1f4e79; text-decoration: none; }
h2#abstract + p, .abstract { background: #f3f6f9; }
img { display: block; max-width: 100%; margin: 12px auto 4px auto; page-break-inside: avoid; }
p.caption { font-size: 9.3pt; line-height: 1.35; margin-bottom: 12px; }
table { border-collapse: collapse; width: 100%; margin: 6px 0 12px 0; font-size: 8.4pt; page-break-inside: avoid; }
th { background: #e8eef4; border-bottom: 1.2px solid #1f4e79; border-top: 1.2px solid #1f4e79; padding: 3px 4px; text-align: center; }
td { border-bottom: 0.6px solid #c9d3dc; padding: 3px 4px; text-align: center; }
td:first-child, th:first-child { text-align: left; }
sub { font-size: 75%; }
"""
# shade abstract
m = re.search(r'(<h2>Abstract</h2>\s*)(.*?)(\s*<hr />)', body, flags=re.S)
if m:
    body = body[:m.start()] + m.group(1) + '<div class="abstract">' + m.group(2) + '</div>' + m.group(3) + body[m.end():]
css += "p:has(+ table) { page-break-after: avoid; break-after: avoid; }\ntable td:first-child, table th:first-child { width: 24%; }\n"
css += ".abstract { background: #f3f6f9; border-left: 3px solid #9db8d2; padding: 8px 12px; }\n.abstract p { margin: 0; }\n"
# references smaller
m = re.search(r'<h2>6\. References</h2>', body)
if m:
    body = body[:m.end()] + '<div class="refs">' + body[m.end():] + '</div>'
css += ".refs ol { padding-left: 22px; } .refs li { font-size: 9.6pt; margin-bottom: 3px; }\n"
html = f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>Testing African Ghost-Population Introgression Against Weakly Structured Stems and Deep Mergers</title><style>{css}</style></head><body>{body}</body></html>"
open(os.path.join(HERE, "paper3.html"), "w").write(html)
out = os.path.join(HERE, "paper3.pdf")
subprocess.run(["google-chrome", "--headless=new", "--disable-gpu", "--no-sandbox", "--no-pdf-header-footer",
                f"--print-to-pdf={out}", "file://" + os.path.join(HERE, "paper3.html")], check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("built", out)
