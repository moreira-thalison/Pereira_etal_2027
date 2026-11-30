r"""Preprocess the manuscript .tex into a pandoc-friendly .tex for an editable .docx.

- inline math -> plain text (Unicode, \textsubscript/\textsuperscript), so numbers
  are ordinary editable text in Word rather than equation objects
- siunitx \num -> grouped / scientific notation
- %% TODO comments -> visible [TODO: ...] placeholders
- PDF panels -> PNG panels (absolute paths), \ref -> figure numbers
- \paragraph{X} -> run-in bold heading (as in the PDF)
- \todo{X} / \suggest{X} (and legacy "%% TODO:" comments) -> text wrapped in the
  sentinels BLUE_ON / BLUE_OFF; colorize_todos.py turns those runs blue in the .docx
"""
import re, sys
from pathlib import Path

src, dst, root = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
BLUE_ON, BLUE_OFF = "\u27e6", "\u27e7"   # mathematical white square brackets, removed by colorize_todos.py

def unwrap(text, cmd, fmt):
    """Replace \\cmd{...} (balanced braces) by fmt(inner)."""
    out, i, tag = [], 0, "\\" + cmd + "{"
    while True:
        j = text.find(tag, i)
        if j < 0:
            return "".join(out) + text[i:]
        k, depth = j + len(tag), 1
        while depth:
            depth += {"{": 1, "}": -1}.get(text[k], 0); k += 1
        out += [text[i:j], fmt(text[j + len(tag):k - 1])]
        i = k
tex = src.read_text()

# keep only the body; title is rebuilt below
body = tex.split(r"\begin{document}", 1)[1].split(r"\end{document}", 1)[0]
body = body.replace(r"\maketitle", "").replace(r"\vspace{-3em}", "")

# drop fully commented-out blocks (e.g. the retired PPI paragraph) except TODOs
lines, out, todo = body.splitlines(), [], []
for ln in lines:
    s = ln.strip()
    m = re.search(r"%%\s*(TODO:.*)$", ln)
    if m and s.startswith("%") and not s.startswith("%%"):
        m = None                            # TODO inside a commented-out block: drop
    if m:                                   # start of a TODO
        if todo:
            out.append(r"\TODO{" + " ".join(todo) + "}")
        todo = [m.group(1).strip()]
        pre = ln[:m.start()]
        if pre.strip():
            out.append(pre)
        continue
    if todo and s.startswith("%%"):          # continuation of a TODO
        todo.append(s.lstrip("%").strip())
        continue
    if todo:
        out.append(r"\TODO{" + " ".join(todo) + "}")
        todo = []
    if s.startswith("%"):
        continue
    out.append(re.sub(r"(?<!\\)%.*$", "", ln))
body = "\n".join(out)
body = unwrap(body, "todo", lambda x: r"\textbf{" + BLUE_ON + "[TODO: " + " ".join(x.split()) + "]" + BLUE_OFF + "}")
body = unwrap(body, "suggest", lambda x: BLUE_ON + x + BLUE_OFF)

# figure numbers follow the order of the figure environments; those after
# \section*{Supplementary ...} are S1, S2, ... Each caption gets its "Figure N." prefix.
supp_at = body.find(r"\section*{Supplementary")
refs, count = {}, {"main": 0, "supp": 0}
def number_figure(m):
    kind = "supp" if 0 <= supp_at < m.start() else "main"
    count[kind] += 1
    num = ("S" if kind == "supp" else "") + str(count[kind])
    lab = re.search(r"\\label\{([^}]*)\}", m.group(0))
    if lab:
        refs[lab.group(1)] = num
    return m.group(0).replace(r"\caption{", r"\caption{\textbf{Figure %s.} " % num, 1)
body = re.sub(r"\\begin\{figure\}.*?\\end\{figure\}", number_figure, body, flags=re.S)
body = re.sub(r"\\ref\{(fig:\w+)\}", lambda m: refs[m.group(1)], body)
# LaTeX-only layout commands of the supplementary section
body = re.sub(r"\\setcounter\{figure\}\{0\}|\\renewcommand\{\\thefigure\}\{S\\arabic\{figure\}\}|\\clearpage", "", body)
def img(m):                                  # figures/<name>.pdf -> figures/<name>.png
    name = Path(m.group(1).strip())
    png = root / "figures" / name.with_suffix(".png")
    if not png.exists():
        sys.exit(f"tex2docx_prep: no PNG for {name}: {png}")
    w = "1.0" if name.stem in ("fig3_integration", "figS1_ev_nta") else "0.85"   # landscape figures use the full width
    return r"\includegraphics[width=%s\textwidth]{%s}" % (w, png)
body = re.sub(r"\\includegraphics\[[^\]]*\]%?\s*\{([^}]*)\}", img, body)

# siunitx \num
def num(m):
    v = m.group(1)
    if "e" in v:
        mant, exp = v.split("e")
        exp = exp.replace("-", "−")
        return mant + r" × 10\textsuperscript{" + exp + "}"
    return f"{int(v):,}" if v.isdigit() and len(v) >= 4 else v
body = re.sub(r"\\num\{([^}]*)\}", num, body)

# macros used outside math
PADJ = r"\textit{p}\textsubscript{adj}"
LFC = r"log\textsubscript{2}FC"
body = body.replace(r"\pb{}", r"\textit{Paracoccidioides brasiliensis}")
body = body.replace(r"\lfc{}", r"log\textsubscript{2} fold change")
body = body.replace(r"\LFC{}", LFC)

# inline math -> text
def math(m):
    s = m.group(1)
    s = s.replace(r"\padj", PADJ)
    s = re.sub(r"\\LFC_\{\\mathrm\{(\w+)\}\}", lambda k: LFC + r"\textsubscript{" + k.group(1) + "}", s)
    s = s.replace(r"\LFC", LFC)
    s = s.replace(r"\log_{10}", r"log\textsubscript{10}")
    s = re.sub(r"\\mathrm\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\^\{([^}]*)\}", r"\\textsuperscript{\1}", s)
    for a, b in [(r"\ge", "≥"), (r"\times", "×"), (r"\pm", "±"), (r"\rho", "ρ"),
                 (r"\Delta", "Δ"), (r"\beta", "β"), (r"\alpha", "α"), (r"\gamma", "γ")]:
        s = s.replace(a, b)
    s = re.sub(r"\s*([=<×])\s*", r" \1 ", s)       # spaced relations / operators
    s = s.replace(" - ", " − ").replace("-", "−")   # true minus signs
    s = s.replace("×−", "× −")
    s = re.sub(r"(?<![A-Za-z\\{])([zrtpn])(?![A-Za-z}])", r"\\textit{\1}", s)  # italic variables
    s = s.replace(r"\textsubscript{10}\textit{p}", r"\textsubscript{10} \textit{p}")
    return s.strip()
body = re.sub(r"(?<!\\)\$([^$]+)\$", math, body)

# run-in paragraph headings, TODO placeholders
body = re.sub(r"\\paragraph\{((?:[^{}]|\{[^{}]*\})*)\}\s*", r"\\textbf{\1} ", body)
body = re.sub(r"\\TODO\{([^}]*)\}", lambda m: r"\textbf{" + BLUE_ON + "[" + m.group(1) + "]" + BLUE_OFF + "}", body)
body = re.sub(r"\\textdegree\s*", "°", body.replace(r"\centering", ""))   # LaTeX eats the space after \textdegree

title = (r"\title{Proteomic response of \textit{Paracoccidioides brasiliensis} Pb18 to "
         r"formamidase loss: cells, extracellular vesicles and their integration}"
         "\n" r"\subtitle{Working draft: Figures, Methods, Results}" "\n")
dst.write_text("\\documentclass{article}\n\\usepackage{graphicx}\n" + title +
               "\\begin{document}\n\\maketitle\n" + body + "\n\\end{document}\n")
leftover = sorted(set(re.findall(r"\\[A-Za-z]+", body)) - {
    r"\textbf", r"\textit", r"\emph", r"\textsubscript", r"\textsuperscript", r"\section",
    r"\subsection", r"\begin", r"\end", r"\includegraphics", r"\caption", r"\label",
    r"\textwidth", r"\textsf", r"\texttt", r"\_"})
print("commands left for pandoc:", leftover)
