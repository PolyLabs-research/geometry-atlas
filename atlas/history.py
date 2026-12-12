"""Tools for stop 60 (history and biography): names from the predictions' Borrowed sections, and birth years from the
local Wikipedia copy (page leads), read through scripts/zim.py."""
from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import zim  # noqa: E402

STOP = {"The", "A", "An", "On", "In", "Of", "For", "And", "From", "Pre", "Borrowed", "No", "None", "Monte", "Carlo", "With", "As", "By", "To", "At",
        "Its", "Their", "This", "These", "Some", "All", "Old", "New", "First", "Second", "Third", "Theorem", "Lemma", "Platonic", "Archimedean"}


def borrowed_section(text):
    m = re.search(r"^## Borrowed[^\n]*\n(.*?)(?=^## |\Z)", text, flags=re.S | re.M)
    return m.group(1) if m else ""


def names_in(section):
    out = []
    for tok in re.findall(r"[^\W\d_][\w'’\-]*", section):
        tok = re.sub(r"['’]s$", "", tok)
        for part in tok.split("-"):
            if not part or not part[0].isupper() or part.isupper() or part in STOP:
                continue
            if re.search(r"(ian|ean)$", part) or any(ch.isdigit() for ch in part) or len(part) < 3:
                continue
            out.append(part)
    return out


LISTY = re.compile(r"may refer to|is a surname|is a given name|is a family name|^Notable people with|^People with the surname", re.I)


def balanced_after(line, at):
    """The text of the first bracketed group starting at or after position at (nested brackets kept)."""
    i = line.find("(", at)
    if i < 0:
        return None
    depth = 0
    for j in range(i, len(line)):
        depth += line[j] == "("
        depth -= line[j] == ")"
        if depth == 0:
            return line[i + 1:j]
    return None


def year_in(text):
    """A birth year from a date text: the ISO date's year if there is one, else the first 3- or 4-digit number;
    negative when BC follows. (First run took the first number of any size and ignored BC on infobox lines.)"""
    m = re.search(r"\((-?\d{4})-\d{2}-\d{2}\)", text)
    if m:
        return int(m.group(1))
    m = re.search(r"\b(\d{3,4})\b(\s*(BC|BCE)\b)?", text)
    if not m:
        return None
    y = int(m.group(1))
    return -y if (m.group(3) or re.search(r"\bBC\b|\bBCE\b", text)) else y


def is_hatnote(ln):
    return ln.startswith('"') or ln.startswith("For other") or ln.startswith("Not to be confused") or "redirects here" in ln or ln.startswith("See also")


def lead_birth(lines, title):
    head = lines[:90]
    for i, ln in enumerate(head):
        if re.match(r"^Born\b", ln):
            y = year_in(" ".join(head[i:i + 3]))
            if y is not None and -800 <= y <= 2010:
                return y, "infobox", " ".join(head[i:i + 2])[:200]
            break
    if any(LISTY.search(ln) for ln in head[:15] if not is_hatnote(ln)):
        return None, "surname list or disambiguation", ""
    last = title.split()[-1].split("(")[0] if title else ""
    for ln in head:
        k = ln.find(last) if last else -1
        if k < 0 or not re.search(r" (was|is) (a|an|the) ", ln):
            continue
        inside = balanced_after(ln, k)
        if not inside or not re.search(r"[–-]|born", inside):
            continue
        segs = [g for g in inside.split(";") if re.search(r"\d{3}", g)]
        y = year_in(segs[-1]) if segs else None
        if y is not None and -800 <= y <= 2010:
            return y, "lead", ln[:200]
        break
    return None, "no birth year", ""


def lead_sentence(lines, title=""):
    """The lead sentence about the subject: the first line naming the title's last word and saying 'was a' or 'is a'
    (second run took the first line of any kind with 'was a' or 'is a', often a caption)."""
    last = title.split()[-1].split("(")[0] if title else ""
    for ln in lines[:300]:                       # third run: 300 lines, name notes skipped (Einstein's lead is past line 90)
        if ln.startswith("In this") or is_hatnote(ln):
            continue
        if (not last or last in ln) and re.search(r" (was|is) (a|an|the) ", ln):
            return ln
    return ""


SCI = re.compile(r"mathematician|physicist|astronomer|statistician|logician|engineer|philosopher|economist|scientist|polymath", re.I)


def resolve(archive, name):
    p = zim.find(archive, name)
    if p is None:
        return {"page": None, "birth": None, "how": "no page", "scientist": None, "lead": ""}
    title, lines = zim.text_of(archive, p)
    y, how, lead = lead_birth(lines, title)
    sci = bool(SCI.search(lead_sentence(lines, title))) if y is not None else None   # first run looked at the first 6 lines
    return {"page": title, "birth": y, "how": how, "scientist": sci, "lead": lead}
