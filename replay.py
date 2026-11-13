"""Regenerate 134 isotope values of PMC11842605 from R's set.seed(123); runif(79).

Paper: "Warming-induced retreat of West Antarctic glaciers weakened carbon sequestration ability but
increased mercury enrichment", Nature Communications 16, 1831 (2025).
https://doi.org/10.1038/s41467-025-57085-1

Supplementary Data 2 (41467_2025_57085_MOESM4_ESM.xlsx, sheet "Supplementary Data 2") is transcribed
in PMC11842605-sediment-core-isotopes.csv. This script regenerates, with NumPy only:

    set.seed(123)
    u <- runif(79)
    d13C <- -29 + 3 * u      # column "δ13Corg (‰, vs PDB)", printed with 3 decimals
    d15N <-  2 + 3 * u       # column "δ15N (‰ vs air)",     printed with 3 decimals

for the cores E7, E2, E6 and E5 (sheet rows 226-245, 286-305, 326-364). POS_G and POS_H below give,
for each cell, which of the 79 draws (0-78) it holds. Those tables were read off the published values
(they are not predicted); checks.py tests how much of that structure is stream order and how often a
draw would match by chance. A cell is reproduced when round(-29 + 3u, 3) or round(2 + 3u, 3) equals the
printed number.

R's generator is implemented here from its documented algorithm (set.seed scrambling, Mersenne
Twister, one 32-bit word per uniform); `Rscript replay.R` gives the same numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC11842605-sediment-core-isotopes.csv"
COL_G = "δ13Corg (‰, vs PDB)"
COL_H = "δ15N (‰ vs air)"
N_DRAWS = 79
DECIMALS = 3          # both columns are printed with 3 decimals (trailing zeros are dropped in the sheet)

# sheet row -> index (0-78) of the runif(79) draw that the cell holds
POS_G = {226: 0, 227: 1, 228: 2, 229: 3, 230: 4, 232: 6, 233: 7, 234: 8, 235: 9, 236: 10, 237: 11, 238: 12,
         240: 14, 241: 15, 242: 16, 243: 17, 244: 18, 245: 19,
         287: 20, 288: 21, 289: 22, 291: 23, 292: 24, 294: 26, 295: 27, 296: 28, 298: 30, 299: 31,
         301: 33, 303: 35, 304: 36, 305: 37,
         327: 39, 328: 40, 329: 41, 330: 42, 331: 43, 332: 44, 333: 45, 334: 46, 335: 47, 336: 48,
         338: 50, 339: 51, 340: 52, 341: 53, 343: 55, 344: 56,
         346: 58, 347: 59, 348: 60, 349: 61, 350: 62, 351: 63, 352: 64, 353: 65, 354: 66, 355: 67,
         356: 68, 357: 69, 358: 70, 359: 71, 360: 72, 362: 74, 363: 75, 364: 76}
POS_H = {226: 20, 227: 21, 228: 22, 229: 23, 230: 24, 232: 25, 233: 26, 234: 28, 235: 29, 236: 30,
         237: 32, 238: 33, 240: 35, 241: 15, 242: 16, 243: 37, 244: 38, 245: 39,
         286: 0, 287: 1, 288: 2, 289: 3, 290: 4, 291: 6, 292: 7, 294: 18, 295: 10, 296: 19, 298: 16,
         299: 17, 301: 8, 303: 12, 304: 14, 305: 15,
         327: 41, 328: 42, 329: 43, 330: 44, 331: 45, 332: 46, 333: 47, 334: 48, 335: 49, 336: 50,
         338: 52, 339: 53, 340: 54, 341: 55, 343: 57, 344: 58,
         346: 60, 347: 61, 348: 62, 349: 63, 350: 64, 351: 65, 352: 66, 353: 67, 354: 68, 355: 69,
         356: 70, 357: 71, 358: 72, 359: 73, 360: 74, 362: 76, 363: 77, 364: 78}
CHAIN_ROWS = list(range(226, 246)) + list(range(286, 306)) + list(range(326, 365))


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def runif(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def printed(x):
    """The generated value rounded to the printed precision (3 decimals), half away from zero."""
    return float(Decimal(repr(x)).quantize(Decimal(1).scaleb(-DECIMALS), rounding="ROUND_HALF_UP"))


def main():
    u = runif(r_set_seed(123), N_DRAWS)               # set.seed(123); runif(79)
    gen = {COL_G: -29.0 + 3.0 * u, COL_H: 2.0 + 3.0 * u}
    pos = {COL_G: POS_G, COL_H: POS_H}
    rows = {int(r["SheetRow"]): r for r in csv.DictReader(open(DATA, encoding="utf-8"))}

    out, tally = [], {COL_G: [0, 0, 0], COL_H: [0, 0, 0]}     # reproduced, claimed, unmatched
    for rw in CHAIN_ROWS:
        r = rows[rw]
        rec = {"SheetRow": rw, "Core ID": r["Core ID"], "Top depth (cm)": r["Top depth (cm)"],
               "Bottom depth (cm)": r["Bottom depth (cm)"]}
        for col in (COL_G, COL_H):
            text = r[col]
            p = pos[col].get(rw)
            rec[f"{col}_published"] = text
            if text != "" and p is not None:
                g = float(gen[col][p])
                pub = float(text)
                d = pub - g
                t = tally[col]
                t[1] += 1
                t[0] += (pub == printed(g))
                rec[f"{col}_draw"] = p
                rec[f"{col}_generated"] = repr(g)
                rec[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
            else:
                if text != "":
                    tally[col][2] += 1          # printed value that no draw of the 79 reproduces
                rec[f"{col}_draw"] = rec[f"{col}_generated"] = rec[f"{col}_diff"] = ""
        out.append(rec)

    with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    ok = n = 0
    for col, label in ((COL_G, "δ13Corg  -29 + 3u"), (COL_H, "δ15N      2 + 3u")):
        t = tally[col]
        print(f"{label}: {t[0]} of {t[1]} claimed cells reproduced at 3 decimals "
              f"({t[2]} other printed cells in cores E7, E2, E6, E5 match none of the 79 draws)")
        ok += t[0]
        n += t[1]
    print(f"\n{ok} of {n} claimed values reproduced.")
    sys.exit(0 if ok == n and n > 0 else 1)


if __name__ == "__main__":
    main()
