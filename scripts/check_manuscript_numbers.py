"""Check a manuscript markdown source against the numbers ledger.

Usage: python scripts/check_manuscript_numbers.py SOURCE.md [--ledger data/processed/numbers_ledger.csv]
       [--sections REGEX]

1. Every ``{{key}}`` placeholder must name a ledger key.
2. In the checked sections (headings matching REGEX, default the abstract, introduction, results and conclusions,
   case-insensitive, up to the next heading of the same or higher level), every literal number must equal the printed value of some ledger row, up to its sign
   (a printed "−34" also admits "34", for text such as "lowers by 34 %"). Not counted as literal numbers:
   placeholders, cross-references (Fig., Table, Eq., Sect., Ref. and their plurals), citation brackets, ``[[note: ...]]``
   markers, powers of ten and sub/superscripts in math, Miller indices in square brackets such as [001], heading
   numbers, and image paths.
Prints a report; exit status 1 if there is any mismatch. ``resolve`` replaces placeholders by printed values; ``{{key|abs}}`` prints the value without its sign.
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

MINUS = "\u2212"
DEFAULT_SECTIONS = "abstract|introduction|results|conclusions"
PLACEHOLDER = re.compile(r"\{\{\s*([A-Za-z0-9_]+)\s*(\|\s*abs\s*)?\}\}")  # {{key}} or {{key|abs}} (magnitude)
NUMBER = re.compile(r"(?<![\w.])[\u2212\-]?\d+(?:\.\d+)?(?![\w])")
STRIP = [
    re.compile(r"\[\[note:.*?\]\]", re.S),                         # review notes
    re.compile(r"!\[[^\]]*\]\([^)]*\)"),                            # images
    re.compile(r"\[@[^\]]*\]"),                                      # citation keys
    re.compile(r"\[[\u2212\-]?\d{3}\]"),                                 # Miller indices [001], [1-10]
    re.compile(r"\[\d+(?:[,\u2013\-]\d+)*\]"),                       # numbered citations
    re.compile(r"\b(?:Figs?|Tables?|Eqs?|Sects?|Section|Refs?|Appendix)\.?\s*\(?[A-Z]?\d+[a-z]?\)?"
               r"(?:\s*(?:[,\u2013\-]|and)\s*\(?[A-Z]?\d+[a-z]?\)?)*"),  # cross-references
    re.compile(r"\\tag\{[^}]*\}"),
    re.compile(r"10\^\{?[\u2212\-]?\d+\}?|10[\u207b\u00b9\u00b2\u00b3\u2070-\u2079]+"),  # powers of ten
    re.compile(r"[_^]\{[^{}]*\}|[_^]\d"),                            # math sub/superscripts
]


def load_ledger(path):
    return pd.read_csv(path, comment="#", dtype={"printed": str, "key": str})


def _norm(text):
    return text.replace("-", MINUS)


def sections(text, pattern):
    """Yield (heading, body) for the sections whose heading matches ``pattern``."""
    lines = text.splitlines()
    rx = re.compile(pattern, re.I)
    i = 0
    while i < len(lines):
        m = re.match(r"^(#+)\s+(.*)", lines[i])
        if m and rx.search(m.group(2)):
            level, body = len(m.group(1)), []
            j = i + 1
            while j < len(lines):
                n = re.match(r"^(#+)\s+", lines[j])
                if n and len(n.group(1)) <= level:
                    break
                body.append(lines[j])
                j += 1
            yield m.group(2), "\n".join(body)
            i = j
        else:
            i += 1


def check(text, ledger, section_pattern=DEFAULT_SECTIONS):
    """List of problem strings (empty if consistent)."""
    keys = set(ledger.key)
    printed = {_norm(str(p)) for p in ledger.printed.dropna()}
    unsigned = {p.lstrip(MINUS) for p in printed}
    problems = []
    for m in PLACEHOLDER.finditer(text):
        if m.group(1) not in keys:
            line = text.count("\n", 0, m.start()) + 1
            problems.append(f"line {line}: unknown ledger key {{{{{m.group(1)}}}}}")
    for heading, body in sections(text, section_pattern):
        clean = PLACEHOLDER.sub(" ", body)
        body_lines = clean.splitlines()
        for k, line in enumerate(body_lines):
            if re.match(r"^\s*#", line):
                continue
            stripped = line
            for rx in STRIP:
                stripped = rx.sub(" ", stripped)
            for num in NUMBER.findall(stripped):
                n = _norm(num)
                if n not in printed and n.lstrip(MINUS) not in unsigned:
                    problems.append(f"[{heading}] literal number '{num}' not in ledger: {line.strip()[:90]}")
    return problems


def resolve(text, ledger):
    table = dict(zip(ledger.key, ledger.printed))

    def sub(m):
        key = m.group(1)
        if key not in table:
            raise KeyError(f"unknown ledger key {key}")
        value = str(table[key])
        return value.lstrip(MINUS + "-") if m.group(2) else value

    return PLACEHOLDER.sub(sub, text)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("source")
    parser.add_argument("--ledger", default=str(Path(__file__).resolve().parents[1] / "data" / "processed"
                                                / "numbers_ledger.csv"))
    parser.add_argument("--sections", default=DEFAULT_SECTIONS)
    args = parser.parse_args(argv)
    text = Path(args.source).read_text(encoding="utf-8")
    ledger = load_ledger(args.ledger)
    problems = check(text, ledger, args.sections)
    found = [m.group(1) for m in PLACEHOLDER.finditer(text)]
    print(f"{len(found)} placeholders, {len(set(found))} distinct keys; {len(problems)} mismatches")
    for p in problems:
        print("  " + p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
