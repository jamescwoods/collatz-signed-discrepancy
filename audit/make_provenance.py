#!/usr/bin/env python3
"""Compare the certificate trees with the audited archives and write PROVENANCE.tsv.

    python3 audit/make_provenance.py DIR11 DIR12 DIR13 DIR14 DIR15 DIR16 DIR19

DIRnn is the extracted verification archive of Round nn (the directory that holds its SHA256SUMS; the
SHA-256 values of the archives are recorded in AUDIT.md).  The archive of Round 11 contains the directories
round7 to round11, which are the sources of certificates/round7 to certificates/round11.  DIR19 holds the
two files of Round 19 as supplied (a test program and its results); the other files of certificates/round19
were written for this release and are listed as new.  Every file under certificates/roundnn is compared
byte for byte with the file at the same relative path in its source.
The output lists, for each file, its SHA-256 and whether it is identical to the audited file or was edited
for this release; it also lists the archive files that were not carried over.  Standard library only.
"""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(dirs):
    d11, d12, d13, d14, d15, d16, d19 = map(Path, dirs)
    sources = [(f"round{n}", d11 / f"round{n}") for n in range(7, 12)]
    sources += [("round12", d12), ("round13", d13), ("round14", d14), ("round15", d15), ("round16", d16), ("round19", d19)]
    lines = ["# path\tstatus\tsha256\tsha256 of the audited file (if different)"]
    counts = {}
    dropped = []
    for tree, src in sources:
        base = ROOT / "certificates" / tree
        kept = set()
        for f in sorted(p for p in base.rglob("*") if p.is_file()):
            rel = f.relative_to(base)
            kept.add(rel.as_posix())
            g = src / rel
            if not g.is_file():
                status, other = "new", ""
            elif g.read_bytes() == f.read_bytes():
                status, other = "identical", ""
            else:
                status, other = "edited", sha(g)
            counts[(tree, status)] = counts.get((tree, status), 0) + 1
            lines.append(f"certificates/{tree}/{rel.as_posix()}\t{status}\t{sha(f)}\t{other}")
        for g in sorted(p for p in src.rglob("*") if p.is_file()):
            rel = g.relative_to(src).as_posix()
            if rel not in kept and "__pycache__" not in rel:
                dropped.append(f"{tree}/{rel}")
    for g in sorted(p for p in d11.iterdir() if p.is_file()):
        dropped.append(f"round11 archive, top level/{g.name}")
    lines.append("# archive files not carried over")
    lines += [f"# {d}" for d in dropped]
    (ROOT / "PROVENANCE.tsv").write_text("\n".join(lines) + "\n")
    for key in sorted(counts):
        print(key, counts[key])
    print("dropped:", len(dropped))


if __name__ == "__main__":
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    main(sys.argv[1:])
