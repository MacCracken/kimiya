"""Re-verify scripts/oracle/weights.tsv (ADR 0002 #41) against fresh downloads of its sources. Usage, from the repo root:

    python3 -I scripts/oracle/weight_sources.py . DIR

DIR holds the CIAAW's two pages under their URLs' basenames, atomic-weights.htm and abridged-atomic-weights.htm. The
downloads are data: this script only reads them, and needs nothing beyond the Python standard library (run it with -I,
from outside DIR).

1. Each page's sha256 is printed against the one the data file's header records (a web page may change; what is checked
   is its table).
2. Both tables have Z = 1 to 118 once each, with the same symbols; the same 34 elements have no weight in both, and they
   are the elements weights.tsv has no record for.
3. Every record's printed values are the two pages', digit group for digit group, and a `standard` record is a single
   value on the page, an `interval` record an interval.
4. The port's value is the standard value's digits, or for an interval the abridged value; every exception is printed (Cl
   and Ar, for the reason the data file gives), and is inside the interval.
Exit 1 on any failure.
"""
import hashlib, html, re, sys
from fractions import Fraction
from pathlib import Path

root, dl = Path(sys.argv[1]), Path(sys.argv[2])
data = (root / "scripts/oracle/weights.tsv").read_text(encoding="utf-8")
FAIL = [0]

def check(ok, msg):
    if not ok:
        FAIL[0] += 1
        print(f"FAIL: {msg}")

shas = {u.rsplit("/", 1)[1]: h for u, h in re.findall(r"^#   (https://\S+)\n#   sha256 ([0-9a-f]{64})$", data, re.M)}

def table(name):
    """The page's table: Z -> (symbol, the value cell's text, its digit groups separated by one space)."""
    raw = (dl / name).read_bytes()
    got = hashlib.sha256(raw).hexdigest()
    print(f"{name}: sha256 {got} ({'as recorded' if got == shas.get(name) else 'changed since retrieval'})")
    rows = {}
    for z, sym, cell in re.findall(r"<tr><td>(\d+)</td><td>(\w+)</td><td>.*?</td><td>(.*?)</td>", raw.decode("utf-8"), re.S):
        check(int(z) not in rows, f"{name}: Z = {z} twice")
        rows[int(z)] = (sym, " ".join(html.unescape(re.sub(r"<[^>]+>", "", cell)).split()))
    check(sorted(rows) == list(range(1, 119)), f"{name}: the table's Z are {sorted(rows)[:3]}.. ({len(rows)})")
    return rows

full, abridged = table("atomic-weights.htm"), table("abridged-atomic-weights.htm")
recs = [l.split("\t") for l in data.splitlines() if l and not l.startswith("#")]
check(all(len(r) == 6 and r[0] in ("standard", "interval") for r in recs), "a record is not a standard or interval of 6 fields")
none = [z for z in full if full[z][1] == "—"]
check(none == [z for z in abridged if abridged[z][1] == "—"], "the two pages leave out different elements")
check([int(r[1]) for r in recs] == [z for z in sorted(full) if z not in none], "the records are not the page's elements with a weight, in Z order")
kept = []
for kind, z, sym, value, printed, abr in recs:
    z = int(z)
    check(full.get(z) == (sym, printed), f"{sym}: {printed!r} is not the page's {full.get(z)}")
    check(abridged.get(z) == (sym, abr), f"{sym}: {abr!r} is not the abridged page's {abridged.get(z)}")
    if kind == "standard":
        check(re.fullmatch(r"[\d. ]+\(\d+\)", printed) is not None and value == printed.split("(")[0].replace(" ", ""),
              f"{sym}: {value} is not {printed!r}'s digits")
    else:
        m = re.fullmatch(r"\[([\d. ]+), ([\d. ]+)\]", printed)
        check(m is not None, f"{sym}: {printed!r} is no interval")
        lo, hi = (Fraction(x.replace(" ", "")) for x in m.groups())
        if Fraction(value) != Fraction(abr.split(" ± ")[0]):
            kept.append(f"{sym} {value} (abridged {abr})")
            check(lo <= Fraction(value) <= hi, f"{sym}: {value} is outside {printed}")
print(f"{sum(r[0] == 'standard' for r in recs)} standard values and {sum(r[0] == 'interval' for r in recs)} intervals are the pages'; "
      f"{len(none)} elements have none; not the abridged value: {', '.join(kept)}")
print(f"weight_sources: {FAIL[0]} failure(s)")
sys.exit(1 if FAIL[0] else 0)
