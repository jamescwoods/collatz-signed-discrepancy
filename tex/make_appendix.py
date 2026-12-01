#!/usr/bin/env python3
"""Generate appendix_body.tex and notes_index.tex from the proof notes in certificates/.

    python3 tex/make_appendix.py

Each proof note is a Markdown file of the audited archives (see PROVENANCE.tsv).  This script converts
the notes with pandoc, in the order of notes.py, and numbers them; the number of a note is its section
number in appendix.pdf and the number printed where paper.pdf cites it.  The generated files are part of
the repository, so pandoc is needed only to regenerate them.
"""
from pathlib import Path
import re
import sys

TEX = Path(__file__).resolve().parent
ROOT = TEX.parent
CERT = ROOT / "certificates"
sys.path.insert(0, str(TEX))
from notes import NOTES, NUMBER, ROUND_TITLES  # noqa: E402
import mdsafe  # noqa: E402

EMPHASIZED = []

ROLE = {"C": "cycle argument", "L": "logarithmic form, replaced by (1)", "E": "exploratory, not used"}

# Remarks of the independent audit, printed under the heading of a note.  {N:key} is a note number.
AUDIT_NOTES = {
    "7/cf7": "The use of Hercher's bound, described here as optional, is not part of the proofs of the paper: "
             "the periods $2^{14}\\le m<2^{20}$ are covered by the individual rows of {N:9/slab9} and "
             "{N:13/payoff}. The statements about the literature at the end of this note date from Round~7.",
    "8/den8": "Asymptotic statement with an unspecified threshold; no theorem of the paper uses it. "
              "{N:10/den10} and {N:11/payoff11} give effective statements.",
    "8/denheight8": "Asymptotic statement with an unspecified threshold; no theorem of the paper uses it. "
                    "{N:10/den10} and {N:11/payoff11} give effective statements.",
    "9/entropy9": "The two theorems stated at the head of this note are asymptotic, with an unspecified "
                  "threshold; the paper uses only the coding of two times, which is unconditional.",
    "9/energy9_basis": "Asymptotic statement with an unspecified threshold; no theorem of the paper uses it.",
    "9/aux9": "The polynomials attributed here to equation (7) of Bondareva, Luchin and Salikhov are listed in "
              "Section~2 of their paper, before that equation, which displays products of them.",
    "11/logthree11": "Where this note refers to equation (7) of Bondareva, Luchin and Salikhov for the list of "
                     "polynomials, the list is in Section~2 of their paper, before that equation.",
    "10/trade10": "The boundary charge quoted as $c_b<.323$ is $-\\log_2(1-2t)$ at $t=1/10$, that is "
                  "$\\log_2(5/4)=0.32192\\ldots$; the program prints $0.322022$ as its rounded-up value. The audit "
                  "rederived the inequality behind it and tested it by enumeration (\\texttt{AUDIT.md}).",
    "13/payoff": "The first two sections derive logarithmic forms, which the paper replaces by (1). The section "
                 "on the cycle consequence, including the finite range at width $1.44$, is the part used.",
    "14/proof": "The surplus of 369 bits at width $1.435618$ needs both the complete blocks and the exponent "
                "$4.054323765$: the audit's recomputation gives $-3{,}469$ bits with ordinary blocks and "
                "$-15{,}697$ bits with the exponent $4.05493$. The 143 bits at $1.52885$ need the complete "
                "blocks ($-20{,}766$ bits without).",
    "15/seven": "The tail of this note holds with $J=2^{24}$, as its text says. The default value $2^{22}$ in "
                "\\texttt{width\\_tail.py} is not sufficient, and \\texttt{check7.py} sets $2^{24}$. The "
                "logarithmic form quoted here is replaced by (1). The width $1.182$ is superseded by {N:16/cycles}.",
    "16/cycles": "The refinement of the section ``Two active terms'', called optional there, is needed for the "
                 "width $1.5591$: the audit's recomputation without it gives $-1{,}559$ bits at that width and "
                 "$19{,}258$ bits at $1.559$. The exponent $32.365536663$ is implied by (1).",
}

# Typesetting-only normalizations (the files in certificates/ are not changed).  Each pattern must occur
# exactly the stated number of times.
TYPESET = {
    # an inline formula written with a parenthesis in place of \( ... \)
    "round11/payoff11.md": [("Let (m=M/\\gcd(K,M)), ", "Let \\(m=M/\\gcd(K,M)\\), ", 1)],
    # a space after the opening dollar, which pandoc does not read as mathematics
    "round15/signed/proof.md": [("gives $ |m\\log_2 3-k|>1/(2Q)$", "gives $|m\\log_2 3-k|>1/(2Q)$", 1)],
}
# Notes in which displayed formulas are delimited by lines consisting of "[" and "]" alone (the backslashes
# of \[ and \] are missing in the audited files): file -> number of displays.
BRACKET_DISPLAYS = {"round9/auxrank9.md": 4, "round10/energy_lit.md": 4}


def numbered(text):
    def one(m):
        return f"Note~{NUMBER[m.group(1)]}"
    return re.sub(r"\{N:([^}]+)\}", one, text)


def convert(md_path):
    text = md_path.read_text(encoding="utf-8")
    for old, new, count in TYPESET.get(md_path.relative_to(CERT).as_posix(), []):
        if text.count(old) != count:
            sys.exit(f"typesetting pattern {old!r} occurs {text.count(old)} times in {md_path}")
        text = text.replace(old, new)
    lines = text.splitlines()
    rel = md_path.relative_to(CERT).as_posix()
    if rel in BRACKET_DISPLAYS:
        opened = sum(line == "[" for line in lines)
        closed = sum(line == "]" for line in lines)
        if opened != BRACKET_DISPLAYS[rel] or closed != opened:
            sys.exit(f"{rel}: {opened} opening and {closed} closing bracket lines")
        lines = ["\\[" if line == "[" else "\\]" if line == "]" else line for line in lines]
    # the first heading of a note is replaced by the title given in notes.py
    for i, line in enumerate(lines):
        if line.strip():
            if line.startswith("#"):
                lines = lines[:i] + lines[i + 1:]
            break
    src = "\n".join(lines) + "\n"
    # mdsafe keeps the reader from taking carets, underscores and asterisks of plain-text formulas as
    # markup, and checks the result against the source (see mdsafe.py)
    emphasized = mdsafe.suspects(src)
    try:
        tex = mdsafe.convert(src, emphasized)
    except mdsafe.NoteError as err:
        sys.exit(f"{rel}: {err}")
    EMPHASIZED.append((rel, emphasized))
    return tex


def esc(s):
    return s.replace("_", "\\_").replace("^", "\\textasciicircum{}")


def main():
    body = ["% Generated by make_appendix.py from the proof notes in certificates/. Do not edit by hand.\n"]
    index = []
    rnd = None
    for k, (key, r, rel, title, role, supports) in enumerate(NOTES, start=1):
        if r != rnd:
            rnd = r
            head = ROUND_TITLES[r]
            body.append(f"\n\\part*{{{head}}}\n\\addcontentsline{{toc}}{{part}}{{{head}}}\n")
        tex = convert(CERT / rel)
        body.append(f"\n\\notesection{{{esc(title)}}}{{certificates/{esc(rel)}}}{{{role}}}{{{esc(supports)}}}\n")
        if key in AUDIT_NOTES:
            body.append(f"\\auditnote{{{numbered(AUDIT_NOTES[key])}}}\n")
        body.append(tex)
        index.append(f"{k} & \\texttt{{{esc(rel)}}} & {role} & {esc(supports)}\\\\\n")
    (TEX / "appendix_body.tex").write_text("".join(body), encoding="utf-8")
    table = ("\\begin{longtable}{@{}rp{0.36\\textwidth}cp{0.47\\textwidth}@{}}\n\\toprule\n"
             "Note & File under \\texttt{certificates/} & Role & Where the paper uses it\\\\\n\\midrule\n\\endhead\n"
             + "".join(index) + "\\bottomrule\n\\end{longtable}\n")
    (TEX / "notes_index.tex").write_text(table, encoding="utf-8")
    report = ["Phrases set in italics in the appendix: those written between single asterisks in the notes.\n",
              "Every other asterisk and every underscore outside mathematics and code is printed literally.\n\n"]
    for rel, phrases in EMPHASIZED:
        if phrases:
            report.append(f"{rel}: " + "; ".join(phrases) + "\n")
    (TEX / "notes_emphasis.txt").write_text("".join(report), encoding="utf-8")
    print(f"{len(NOTES)} notes written; {len(AUDIT_NOTES)} audit remarks; "
          f"{sum(len(p) for _, p in EMPHASIZED)} emphasized phrases")


if __name__ == "__main__":
    main()
