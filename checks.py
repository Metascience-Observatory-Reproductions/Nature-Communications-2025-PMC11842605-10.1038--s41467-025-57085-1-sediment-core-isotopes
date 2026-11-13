"""Consistency checks for PMC11842605 (numbered observations; needs numpy only).

Reads PMC11842605-sediment-core-isotopes.csv (Supplementary Data 2) and compare.csv (written by
replay.py). Checks 1, 2 and 7 also use the draws from replay.py's R-stream implementation.
"""

import csv
from collections import OrderedDict
from decimal import Decimal
from pathlib import Path

import numpy as np

from replay import COL_G, COL_H, N_DRAWS, POS_G, POS_H, r_set_seed, runif

HERE = Path(__file__).resolve().parent
rows = {int(r["SheetRow"]): r for r in csv.DictReader(open(HERE / "PMC11842605-sediment-core-isotopes.csv",
                                                           encoding="utf-8"))}
cmp_rows = list(csv.DictReader(open(HERE / "compare.csv", encoding="utf-8")))
u = runif(r_set_seed(123), N_DRAWS)
CHAIN = ["E7", "E2", "E6", "E5"]
core_rows = OrderedDict()
for rw, r in rows.items():
    core_rows.setdefault(r["Core ID"], []).append(rw)


def val(rw, col):
    t = rows[rw][col]
    return float(t) if t != "" else None


def matches(v, col, tol=0.0005):
    a = -29.0 if col == COL_G else 2.0
    return [p for p in range(N_DRAWS) if abs(a + 3 * u[p] - v) <= tol + 1e-9]


print("1. Chance level of a match against the 79 draws")
p_cell = 2 * 0.0005 * N_DRAWS / 3
print(f"   A 3-decimal value in a range of width 3 matches one of 79 draws by chance with probability "
      f"{p_cell:.4f}.")
for label, cores in (("cores E7, E2, E6, E5", CHAIN), ("other cores", [c for c in core_rows if c not in CHAIN])):
    n = hit = 0
    for c in cores:
        for rw in core_rows[c]:
            for col in (COL_G, COL_H):
                v = val(rw, col)
                if v is None:
                    continue
                n += 1
                hit += bool(matches(v, col))
    print(f"   {label}: {hit} of {n} non-blank cells equal a draw (chance expectation {n * p_cell:.1f})")
n_e = hit_e = 0
for c in ["E8", "E4", "E1", "E3"]:
    for rw in core_rows[c]:
        for col in (COL_G, COL_H):
            v = val(rw, col)
            if v is not None:
                n_e += 1
                hit_e += bool(matches(v, col))
print(f"   Ross Embayment cores E8, E4, E1, E3 alone: {hit_e} of {n_e}")

print("\n2. Position structure (draw index = position in runif(79))")
for name, pos, a in (("G", POS_G, "d13C"), ("H", POS_H, "d15N")):
    steps = []
    for core in CHAIN:
        rs = [rw for rw in core_rows[core] if rw in pos]
        steps += [(rs[i], rs[i + 1], pos[rs[i + 1]] - pos[rs[i]], rs[i + 1] - rs[i]) for i in range(len(rs) - 1)]
    inorder = sum(1 for _, _, dp, dr in steps if dp == dr)
    print(f"   {a}: {len(steps)} consecutive printed cells within a core; {inorder} advance by exactly one draw "
          f"per sheet row")
off = lambda pos, rws: sorted({pos[r] - r for r in rws if r in pos})
print(f"   d13C draw index minus sheet row: E7 {off(POS_G, core_rows['E7'])}, E6 {off(POS_G, core_rows['E6'])}, "
      f"E5 {off(POS_G, core_rows['E5'])}")
print(f"   d15N draw index minus sheet row: E6 {off(POS_H, core_rows['E6'])}, E5 {off(POS_H, core_rows['E5'])}")
print(f"   E2 d13C: {off(POS_G, core_rows['E2'])} (the offset changes after the unmatched cell G290)")

print("\n3. d15N in E6 and E5 is d13C two rows further down, plus 31 (same draw)")
pairs = ok = 0
for core in ("E6", "E5"):
    for rw in core_rows[core]:
        a, b = val(rw, COL_H), val(rw + 2, COL_G) if rw + 2 in rows else None
        if a is not None and b is not None and rows[rw + 2]["Core ID"] == core:
            pairs += 1
            ok += abs(a - (b + 31)) < 1e-9
print(f"   {ok} of {pairs} row pairs with both cells printed satisfy d15N[row] = d13C[row + 2] + 31 exactly")
sh = sum(1 for rw in POS_H if rw in POS_G and POS_H[rw] == POS_G[rw])
print(f"   Rows where d13C and d15N hold the same draw in the same row: {sh} "
      f"({sorted(rw for rw in POS_H if rw in POS_G and POS_H[rw] == POS_G[rw])})")

print("\n4. Draws shared between the two columns, and draws that no printed cell holds")
used_g, used_h = set(POS_G.values()), set(POS_H.values())
print(f"   draws held by a d13C cell: {len(used_g)}; by a d15N cell: {len(used_h)}; by both: {len(used_g & used_h)}")
print(f"   draws held by no printed cell: {sorted(set(range(N_DRAWS)) - used_g - used_h)}")
blank = {c: [rw for rw in core_rows[c] if val(rw, COL_G) is None] for c in CHAIN}
print(f"   blank rows in the chain cores (no d13C, no d15N): " + "; ".join(f"{c} {blank[c]}" for c in CHAIN))
print(f"   d13C draw gaps inside E7, E6, E5 (index between two printed cells that no cell holds): "
      f"{[p for p in range(0, 77) if p not in used_g and p not in (38, 57)]}")

print("\n5. Values of the matched cells")
for col, nm in ((COL_G, "d13C"), (COL_H, "d15N")):
    v = [float(r[f"{col}_published"]) for r in cmp_rows if r[f"{col}_draw"] != ""]
    print(f"   {nm}: n={len(v)} range {min(v):.3f} to {max(v):.3f}, mean {np.mean(v):.3f}, SD {np.std(v, ddof=1):.3f} "
          f"(uniform over 3 units: mean {-27.5 if col == COL_G else 3.5}, SD 0.866)")
for c in ("E8", "E4", "E1", "E3", "O5"):
    for col, nm in ((COL_G, "d13C"), (COL_H, "d15N")):
        v = [val(rw, col) for rw in core_rows[c] if val(rw, col) is not None]
        print(f"   core {c} {nm}: n={len(v)} range {min(v):.3f} to {max(v):.3f}")

print("\n6. Core summaries of d13Corg in Supplementary Table 2 (Supplementary Information, 'mean±SD') vs the sheet")
TABLE2 = {"E1": (-26.3, 0.3), "E2": (-27.0, 0.7), "E3": (-26.7, 0.4), "E4": (-27.4, 0.7), "E5": (-27.3, 0.7),
          "E6": (-28.1, 0.6), "E7": (-27.3, 0.9), "E8": (-28.1, 0.3)}
for c, (m, s) in TABLE2.items():
    v = [val(rw, COL_G) for rw in core_rows[c] if val(rw, COL_G) is not None]
    mm, ss = round(float(np.mean(v)), 1), round(float(np.std(v, ddof=1)), 1)
    print(f"   {c}: table {m}±{s}; sheet n={len(v)} {mm}±{ss} {'equal' if (mm, ss) == (m, s) else 'DIFFERENT'}"
          f"{'   (chain core)' if c in CHAIN else ''}")

print("\n7. The cells of the chain cores that no draw reproduces")
for rw in sorted(set(CHAIN_ROWS := [r for c in CHAIN for r in core_rows[c]])):
    for col, pos, a, nm in ((COL_G, POS_G, -29, "d13C"), (COL_H, POS_H, 2, "d15N")):
        v = val(rw, col)
        if v is not None and rw not in pos:
            near = sorted(range(N_DRAWS), key=lambda p: abs(a + 3 * u[p] - v))[0]
            dec = len(rows[rw][col].split(".")[-1]) if "." in rows[rw][col] else 0
            print(f"   row {rw} ({rows[rw]['Core ID']} {rows[rw]['Top depth (cm)']}-{rows[rw]['Bottom depth (cm)']} cm) "
                  f"{nm} {v}: printed with {dec} decimal(s); nearest draw {near} gives {a + 3 * u[near]:.3f}")

print("\n8. Printed precision (decimals) of the two columns")
for col, nm in ((COL_G, "d13C"), (COL_H, "d15N")):
    for label, cores in (("chain cores", CHAIN), ("other cores", [c for c in core_rows if c not in CHAIN])):
        ds = [max(0, -Decimal(rows[rw][col]).as_tuple().exponent) for c in cores for rw in core_rows[c]
              if rows[rw][col] != ""]
        print(f"   {nm} {label}: " + ", ".join(f"{k} decimals: {ds.count(k)}" for k in sorted(set(ds))))

print("\n9. TOC/TN is TOC% / TN% in the chain cores (a derived column, not a draw)")
bad = tot = 0
for c in CHAIN:
    for rw in core_rows[c]:
        r = rows[rw]
        if r["TOC%"] and r["TN%"] and r["TOC/TN"]:
            tot += 1
            bad += abs(float(r["TOC%"]) / float(r["TN%"]) - float(r["TOC/TN"])) > 5e-4 * float(r["TOC/TN"])
print(f"   {tot - bad} of {tot} rows: TOC/TN equals TOC%/TN% to the printed digits")
