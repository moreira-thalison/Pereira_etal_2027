r"""Colour the open items (TODOs and suggested text) blue in the .docx.

tex2docx_prep.py wraps every \todo{...} / \suggest{...} in the sentinels
U+27E6 ... U+27E7. After pandoc, this script walks word/document.xml run by run,
removes the sentinels and gives every run between them <w:color w:val="0000FF"/>,
splitting a run where a sentinel falls inside it. The span may cross runs (bold
inside a suggestion), but not paragraphs.

Usage:  python3 colorize_todos.py <unzipped-docx-dir>/word/document.xml
"""
import re
import sys
from pathlib import Path

ON, OFF = "⟦", "⟧"
BLUE = '<w:color w:val="0000FF" />'

path = Path(sys.argv[1])
xml = path.read_text(encoding="utf-8")

run_re = re.compile(r"<w:r>(?:(?!</w:r>).)*?</w:r>|<w:r [^>]*>(?:(?!</w:r>).)*?</w:r>", re.S)
text_re = re.compile(r"(<w:t(?: [^>]*)?>)(.*?)(</w:t>)", re.S)


def make_run(open_tag, rpr, text, blue):
    if blue:
        rpr = rpr.replace("<w:rPr>", "<w:rPr>" + BLUE, 1) if rpr else "<w:rPr>" + BLUE + "</w:rPr>"
    return f'{open_tag}{rpr}<w:t xml:space="preserve">{text}</w:t></w:r>'


inside = False
n_runs = 0


def fix_run(m):
    global inside, n_runs
    run = m.group(0)
    texts = text_re.findall(run)
    if len(texts) != 1:                       # no text (drawing, break) or unusual run: keep, but colour if inside
        if inside and texts:
            n_runs += 1
            return run.replace("<w:rPr>", "<w:rPr>" + BLUE, 1) if "<w:rPr>" in run else \
                run.replace(">", "><w:rPr>" + BLUE + "</w:rPr>", 1)
        return run
    open_tag = re.match(r"<w:r(?: [^>]*)?>", run).group(0)
    rpr_m = re.search(r"<w:rPr>.*?</w:rPr>", run, re.S)
    rpr = rpr_m.group(0) if rpr_m else ""
    text = texts[0][1]
    if ON not in text and OFF not in text:
        if inside:
            n_runs += 1
            return make_run(open_tag, rpr, text, True)
        return run
    out, buf = [], ""
    for ch in text:
        if ch in (ON, OFF):
            if buf:
                out.append(make_run(open_tag, rpr, buf, inside)); n_runs += inside
            buf, inside = "", (ch == ON)
        else:
            buf += ch
    if buf:
        out.append(make_run(open_tag, rpr, buf, inside)); n_runs += inside
    return "".join(out)


# process paragraph by paragraph so an unclosed span can never leak further
def fix_par(m):
    global inside
    inside = False
    return run_re.sub(fix_run, m.group(0))


xml = re.sub(r"<w:p[ >].*?</w:p>", fix_par, xml, flags=re.S)
left = xml.count(ON) + xml.count(OFF)
path.write_text(xml, encoding="utf-8")
print(f"colorize_todos: {n_runs} run(s) coloured blue; {left} sentinel(s) left")
if left:
    sys.exit(1)
