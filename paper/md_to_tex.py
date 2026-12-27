#!/usr/bin/env python3
"""Convert paper3.md to a compilable paper3.tex (pdflatex). The delivered PDF was built from the
Markdown via HTML + headless Chrome, the same pipeline Paper 2 used (no .tex existed for Paper 2)."""
import os, re
HERE = os.path.dirname(os.path.abspath(__file__))
lines = open(os.path.join(HERE, "paper3.md")).read().split("\n")

def esc(s):
    s = s.replace("\\", "\\textbackslash{}")
    for a, b in [("&", "\\&"), ("%", "\\%"), ("#", "\\#"), ("_", "\\_")]:
        s = s.replace(a, b)
    s = s.replace("^", "\\textasciicircum{}").replace("~", "\\textasciitilde{}")
    return s

def inline(s):
    holds = []
    def hold(x):
        holds.append(x); return f"@@{len(holds)-1}@@"
    s = re.sub(r"\$[^$]+\$", lambda m: hold(m.group(0)), s)
    s = re.sub(r"<sub>(.*?)</sub>", lambda m: hold("$_{" + m.group(1) + "}$"), s)
    s = re.sub(r"<sup>(.*?)</sup>", lambda m: hold("$^{" + m.group(1) + "}$"), s)
    s = re.sub(r"`([^`]+)`", lambda m: hold("\\texttt{" + esc(m.group(1)) + "}"), s)
    s = re.sub(r"\[([^\]]+)\]\((https?://[^)]+)\)", lambda m: hold("\\href{" + m.group(2).replace("_", "\\_") + "}{" + esc(m.group(1)) + "}"), s)
    s = esc(s)
    s = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", s)
    s = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"\\emph{\1}", s)
    s = s.replace("\\\\", "")  # markdown hard line breaks
    for i, h in enumerate(holds):
        s = s.replace(f"@@{i}@@", h)
    return s

out = [r"\documentclass[11pt,letterpaper]{article}", r"\usepackage[margin=0.85in]{geometry}", r"\usepackage{mathptmx}",
       r"\usepackage{graphicx}", r"\usepackage{booktabs}", r"\usepackage{array}", r"\usepackage{amssymb}", r"\usepackage[hidelinks]{hyperref}",
       r"\usepackage{xcolor}", r"\definecolor{secblue}{HTML}{1F4E79}", r"\usepackage{sectsty}", r"\sectionfont{\color{secblue}}\subsectionfont{\color{secblue}}",
       r"\usepackage{caption}", r"\captionsetup{font=small,labelformat=empty}", r"\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}", r"\begin{document}"]
i = 0
in_refs = False
while i < len(lines):
    L = lines[i].rstrip()
    if L.startswith("# "):
        out.append("{\\LARGE\\textbf{" + inline(L[2:]) + "}\\par}")
    elif L.startswith("## "):
        t = L[3:]
        if t == "Abstract":
            out.append("\\section*{Abstract}")
        elif re.match(r"\d+\. ", t):
            out.append("\\section{" + inline(re.sub(r"^\d+\. ", "", t)) + "}")
            in_refs = t.endswith("References")
            if in_refs: out.append("\\begin{enumerate}\setlength{\\itemsep}{2pt}")
        else:
            out.append("\\section{" + inline(t) + "}")
    elif L.startswith("### "):
        out.append("\\subsection{" + inline(re.sub(r"^\d+\.\d+ ", "", L[4:])) + "}")
    elif L.strip() == "---":
        pass
    elif L.startswith("!["):
        m = re.match(r"!\[.*?\]\((.*?)\)", L)
        out.append("\\begin{figure}[htbp]\\centering\\includegraphics[width=\\textwidth]{" + m.group(1) + "}")
        # next non-empty line is caption
        j = i + 1
        while j < len(lines) and not lines[j].strip(): j += 1
        if j < len(lines) and lines[j].startswith("**Figure"):
            out.append("\\caption{" + inline(lines[j].strip()) + "}")
            i = j
        out.append("\\end{figure}")
    elif L.startswith("|"):
        rows = []
        while i < len(lines) and lines[i].startswith("|"):
            rows.append(lines[i]); i += 1
        i -= 1
        cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
        ncol = len(cells[0])
        spec = ">{\\raggedright\\arraybackslash}p{" + f"{0.20 if ncol > 6 else 0.34:.2f}" + "\\textwidth}" + "c" * (ncol - 1)
        out.append("\\begin{center}\\small\\renewcommand{\\arraystretch}{1.15}\\begin{tabular}{" + spec + "}\\toprule")
        out.append(" & ".join(inline(c) for c in cells[0]) + " \\\\ \\midrule")
        for r in cells[2:]:
            out.append(" & ".join(inline(c) for c in r) + " \\\\")
        out.append("\\bottomrule\\end{tabular}\\end{center}")
    elif L.startswith("- "):
        items = []
        while i < len(lines) and lines[i].startswith("- "):
            items.append(lines[i][2:]); i += 1
        i -= 1
        out.append("\\begin{itemize}")
        out += ["\\item " + inline(x) for x in items]
        out.append("\\end{itemize}")
    elif in_refs and re.match(r"\d+\. ", L):
        out.append("\\item " + inline(re.sub(r"^\d+\. ", "", L)))
    elif L.startswith("**Table"):
        out.append("\\noindent " + inline(L) + "\\par")
    elif L.strip():
        out.append(inline(L.rstrip()) + "\n")
    i += 1
if in_refs: out.append("\\end{enumerate}")
out.append("\\end{document}")
open(os.path.join(HERE, "paper3.tex"), "w").write("\n".join(out) + "\n")
print("wrote tex")
