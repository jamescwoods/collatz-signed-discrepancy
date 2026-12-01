"""Convert a proof note (Markdown with formulas in plain text) to LaTeX without letting the Markdown
reader reinterpret characters of the formulas.

The proof notes write many formulas in running text, for example  2^(2^437),  P'_i product_(j≠i)P_j  or
"at ν*. ... feasible at ν*".  A Markdown reader takes pairs of carets, underscores and asterisks in such
text as superscript and emphasis marks, removes them and changes the type, and it takes  x^[...]  as a
footnote and  [a](b)  as a link.  This module prevents that in three steps.

1.  The reader is pandoc's Markdown with the extensions for superscripts, subscripts, inline notes,
    footnotes, citations, strike-out, raw HTML and spans switched off, so carets and tildes are literal.
2.  Outside mathematics ($...$, $$...$$, \\(...\\), \\[...\\]), code and link addresses, every underscore is
    escaped, and every single asterisk is escaped unless it opens or closes an emphasized phrase listed for
    the file (or begins a list item).  A bracket pair followed by a parenthesis that is not a web address is
    kept from being read as a link.
3.  The result is parsed again and checked: the mathematics and the code are identical to those of the
    first parse, the emphasized phrases are exactly the listed ones, no construct of step 1 occurs, every
    link is a web address, and the letters, digits and non-ASCII symbols of the parsed document are, as a
    multiset, those of the source.

The audited files are not changed; this is typesetting only.  `convert` returns LaTeX; `check_only` runs
steps 1 to 3 and reports.
"""
from collections import Counter
import json
import re
import subprocess

READER = ("markdown+tex_math_single_backslash-auto_identifiers-implicit_figures"
          "-superscript-subscript-inline_notes-footnotes-citations-strikeout-raw_html"
          "-native_divs-native_spans-bracketed_spans")
FORBIDDEN = {"Superscript", "Subscript", "Note", "Strikeout", "Cite", "Span", "Div", "RawBlock", "RawInline",
             "Image", "SmallCaps", "Underline"}
SMART = set("–—…‘’“” ")


class NoteError(Exception):
    pass


def _pandoc(src, to, extra=()):
    r = subprocess.run(["pandoc", "-f", READER, "-t", to, *extra], input=src, capture_output=True, text=True)
    if r.returncode:
        raise NoteError("pandoc failed: " + r.stderr[:500])
    return r.stdout


def parse(src):
    return json.loads(_pandoc(src, "json"))


def stringify(node):
    out = []

    def walk(n):
        if isinstance(n, dict):
            t, c = n.get("t"), n.get("c")
            if t == "Str":
                out.append(c)
            elif t in ("Space", "SoftBreak", "LineBreak"):
                out.append(" ")
            elif t == "Math":
                out.append("$" + c[1] + "$")
            elif t == "Code":
                out.append("`" + c[1] + "`")
            elif t == "CodeBlock":
                out.append(c[1])
            elif t in ("RawInline", "RawBlock"):
                out.append(c[1])
            else:
                walk(c)
        elif isinstance(n, list):
            for y in n:
                walk(y)

    walk(node)
    return "".join(out)


def collect(doc):
    """Lists, in document order, of what the checks compare."""
    got = {"math": [], "code": [], "codeblock": [], "emph": [], "link": [], "forbidden": [], "text": []}

    def walk(n):
        if isinstance(n, dict):
            t, c = n.get("t"), n.get("c")
            if t == "Math":
                got["math"].append(c[1])
                got["text"].append(c[1])
                return
            if t == "Code":
                got["code"].append(c[1])
                got["text"].append(c[1])
                return
            if t == "CodeBlock":
                got["codeblock"].append(c[1])
                got["text"].append(c[1])
                got["text"].extend(c[0][1])          # the language named after the opening fence
                return
            if t == "Str":
                got["text"].append(c)
                return
            if t in FORBIDDEN:
                got["forbidden"].append((t, stringify(n)[:80]))
                got["text"].append(stringify(n))
                return
            if t == "OrderedList":
                got["text"].extend(str(c[0][0] + k) for k in range(len(c[1])))
            if t == "Emph":
                got["emph"].append(stringify(n))
            if t == "Link":
                got["link"].append(c[2][0])
                got["text"].append(c[2][0])
                walk(c[1])
                return
            walk(c)
        elif isinstance(n, list):
            for y in n:
                walk(y)

    walk(doc["blocks"])
    return got


def _flex(content):
    parts = [re.escape(p) for p in content.split()]
    return r"\s+".join(parts)


def protected_mask(src, got):
    """True for every character of src that lies in mathematics, code or a link address."""
    mask = bytearray(len(src))
    pos = 0
    for content in got["math"]:
        pat = re.compile(r"(\$\$?|\\\(|\\\[)\s*" + _flex(content) + r"\s*(\$\$?|\\\)|\\\])")
        m = pat.search(src, pos)
        if not m:
            raise NoteError(f"mathematics not found in the source: {content[:60]!r}")
        for i in range(m.start(), m.end()):
            mask[i] = 1
        pos = m.end()
    pos = 0
    for content in got["code"]:
        pat = re.compile(r"`+\s*" + _flex(content) + r"\s*`+") if content.strip() else None
        m = pat.search(src, pos) if pat else None
        if not m:
            raise NoteError(f"code not found in the source: {content[:60]!r}")
        for i in range(m.start(), m.end()):
            mask[i] = 1
        pos = m.end()
    # code blocks, line by line
    lines = src.split("\n")
    starts = [0]
    for line in lines:
        starts.append(starts[-1] + len(line) + 1)
    ptr = 0
    for block in got["codeblock"]:
        want = [w.strip() for w in block.split("\n")]
        found = None
        for i in range(ptr, len(lines) - len(want) + 1):
            if all(lines[i + j].strip() == want[j] for j in range(len(want))):
                found = i
                break
        if found is None:
            raise NoteError(f"code block not found in the source: {block[:60]!r}")
        for j in range(found, found + len(want)):
            for i in range(starts[j], min(starts[j + 1], len(src))):
                mask[i] = 1
        ptr = found + len(want)
    for m in re.finditer(r"<https?://[^>\s]*>|\]\((https?://|mailto:|#)[^)\s]*\)", src):
        for i in range(m.start(), m.end()):
            mask[i] = 1
    return mask


def protect(src, emphasized=()):
    """Step 2: escape underscores and stray asterisks outside mathematics, code and link addresses."""
    got = collect(parse(src))
    mask = protected_mask(src, got)
    keep = bytearray(len(src))                      # asterisks that delimit a listed emphasized phrase
    for phrase in set(emphasized):                  # phrases as written in the source
        pat = re.compile(r"(?<![\w*\\])\*" + re.escape(phrase) + r"\*(?![\w*])")
        hits = [m for m in pat.finditer(src) if not mask[m.start()]]
        if not hits:
            raise NoteError(f"emphasized phrase not found between asterisks: {phrase!r}")
        for m in hits:
            keep[m.start()] = keep[m.end() - 1] = 1
    out = []
    n = len(src)
    for i, ch in enumerate(src):
        if mask[i] or (i and src[i - 1] == "\\" and not (i > 1 and src[i - 2] == "\\")):
            out.append(ch)
        elif ch == "_":
            out.append("\\_")
        elif ch == "*":
            double = (i + 1 < n and src[i + 1] == "*") or (i and src[i - 1] == "*")
            line_start = src.rfind("\n", 0, i) + 1
            bullet = src[line_start:i].strip() == "" and i + 1 < n and src[i + 1] == " "
            out.append(ch if (double or bullet or keep[i]) else "\\*")
        elif ch == "]" and i + 1 < n and src[i + 1] == "(":
            out.append("\\]")                        # "[a](b)" in a formula is not a link
        else:
            out.append(ch)
    return "".join(out), got


def _letters(strings):
    c = Counter()
    for s in strings:
        for ch in s:
            if (ch.isalnum() or ord(ch) > 127) and ch not in SMART and not ch.isspace():
                c[ch] += 1
    return c


def check(src, safe, before, emphasized=()):
    """Step 3.  `before` is the collection of the first parse of src; returns that of the result."""
    after = collect(parse(safe))
    problems = []
    for kind in ("math", "code", "codeblock"):
        if before[kind] != after[kind]:
            problems.append(f"{kind} changed ({len(before[kind])} before, {len(after[kind])} after)")
    if after["forbidden"]:
        problems.append(f"forbidden constructs: {after['forbidden'][:5]}")
    def key(s):
        return "".join(ch for ch in s if ch.isalnum())

    if sorted(map(key, after["emph"])) != sorted(map(key, emphasized)):
        extra = sorted(set(map(key, after["emph"])) - set(map(key, emphasized)))
        missing = sorted(set(map(key, emphasized)) - set(map(key, after["emph"])))
        problems.append(f"emphasis differs from the list: unexpected {extra}, missing {missing}, "
                        f"count {len(after['emph'])} against {len(list(emphasized))}")
    for target in after["link"]:
        if not re.match(r"https?://|mailto:|#", target):
            problems.append(f"link that is not a web address: {target[:60]!r}")
    a, b = _letters([src]), _letters(after["text"])
    if a != b:
        diff = {ch: (a[ch], b[ch]) for ch in set(a) | set(b) if a[ch] != b[ch]}
        problems.append(f"characters differ between source and parsed text: {dict(list(diff.items())[:12])}")
    if problems:
        raise NoteError("; ".join(problems))
    return after


def convert(src, emphasized=(), shift=1):
    """LaTeX for one note (steps 1 to 3)."""
    safe, before = protect(src, emphasized)
    check(src, safe, before, emphasized)
    return _pandoc(safe, "latex", ["--wrap=preserve", "--no-highlight", f"--shift-heading-level-by={shift}"])


def emphasized_candidates(src):
    """Phrases the unprotected reader emphasizes; for choosing the list by hand."""
    return collect(parse(src))["emph"]


def suspects(src, emphasized=()):
    """Phrases of the source that are emphasized by design: a phrase on one line between single asterisks
    that begins with a letter and ends with a letter, a digit, a period, a parenthesis or a formula, with no word
    character or asterisk directly outside the asterisks.  (Phrases already in `emphasized` are omitted.)"""
    got = collect(parse(src))
    mask = protected_mask(src, got)
    found = []
    for m in re.finditer(r"(?<![\w*\\])\*([A-Za-z][^*\n]{0,90}?[A-Za-z0-9.)$])\*(?![\w*])", src):
        if not mask[m.start()] and m.group(1) not in emphasized:
            found.append(m.group(1))
    return found
