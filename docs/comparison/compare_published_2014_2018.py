"""Compare the certified row-6 enclosures with the three published sources.

Sources (all on disk):
  data/hht971/res_eig_angles.txt        HHT 2026, 40-digit eigenvalues and stability
                                        angles for all 971 i.c.s (downloaded 2026-12-15
                                        from https://db2.fmi.uni-sofia.bg/3bodystab971/)
  data/hht971/ics_971_100_num.txt       HHT 2026, 100-digit numerated i.c.s (same site)
  release_HHT6/torsion6.json            this certificate: exact rational enclosures

Printed values entered by hand (as printed, never recomputed):
  Suvakov 2014, Celest. Mech. Dyn. Astron. 119, 369-377, Table 1, row NC1:
      x1dot(0) = 0.2554309326049807, y1dot(0) = 0.516385834327506, T = 35.043
  Dmitrasinovic, Hudomal, Shibayama, Sugita 2018, J. Phys. A 51, 315101, Table 2,
  row "NC1 (8^7)": nu1 = 0.27216, nu2 = 0.158544

The comparison is exact: published decimals are converted to Fractions, and
containment in an enclosure is decided by rational comparison, with no tolerance.

Run:  python3 out/compare_published_2014_2018.py
"""
import json
import os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOTS = [os.path.dirname(HERE),                                    # three-body-kam/ when run from out/
         os.path.dirname(os.path.dirname(HERE)),                   # repo root when run from docs/comparison/
         os.path.dirname(os.path.dirname(os.path.dirname(HERE)))]
CATALOGUE = "https://db2.fmi.uni-sofia.bg/3bodystab971/"


def resolve(*rels):
    """First existing path under any candidate root, or None."""
    for root in ROOTS:
        for rel in rels:
            p = os.path.join(root, rel)
            if os.path.exists(p):
                return p
    return None


def need(*rels):
    p = resolve(*rels)
    if p is None:
        raise SystemExit("not found: %s\nThe catalogue files are third-party data and are not in "
                         "the repository; download them from %s into data/hht971/"
                         % (" / ".join(rels), CATALOGUE))
    return p
ROW = 6

SUV_2014 = {  # printed in Table 1 of Suvakov (2014)
    "v_x": "0.2554309326049807",
    "v_y": "0.516385834327506",
    "T": "35.043",
}
DSHS_2018 = {  # printed in Table 2 of Dmitrasinovic et al. (2018), row NC1 (8^7)
    "nu1": "0.27216",
    "nu2": "0.158544",
}


def frac(s):
    return Fraction(s)


def load_angles(row=ROW):
    path = need("data/hht971/res_eig_angles.txt")
    txt = open(path).read()
    for b in [b for b in txt.split("i.c. ") if b.strip()]:
        lines = [l.strip() for l in b.strip().splitlines() if l.strip()]
        if int(lines[0]) != row:
            continue
        ia = lines.index("stability angles:")
        eig = []
        for l in lines[2:ia]:
            re_, im = l.split("+") if "+" in l else l.split("-", 1)
            eig.append((re_.strip(), ("+" if "+" in l else "-") + im.replace("i", "").strip()))
        ang = [l.rstrip("e0") for l in lines[ia + 1:ia + 3]]
        return eig, ang
    raise SystemExit("row %d not found" % row)


def fmt(fr, nd=40, sign=True):
    """Exact decimal expansion of a Fraction, rounded to nd significant digits."""
    sign_ = "-" if fr < 0 else ("+" if sign else "")
    fr = abs(fr)
    n_digits = len(str(fr.numerator // fr.denominator))
    scale = 10 ** (nd - n_digits)
    q = (fr * scale + Fraction(1, 2)).numerator // (fr * scale + Fraction(1, 2)).denominator
    digits = str(q).rjust(nd, "0")
    return "%s%s.%se%+03d" % (sign_, digits[0], digits[1:], n_digits - 1)


def main():
    t = json.load(open(need("release_HHT6/torsion6.json", "torsion6.json")))
    alpha = [(frac(a), frac(b)) for a, b in t["alpha"]]          # cycles per return
    s = [(frac(a), frac(b)) for a, b in t["s"]]                  # trace roots
    eig, ang = load_angles()

    print("=" * 78)
    print("1. HHT 2026, 40-digit stability angles vs the certified enclosures")
    print("=" * 78)
    for i, a in enumerate(ang):
        v = frac(a)
        lo, hi = alpha[i]
        print("  omega%d (published)  %s" % (i + 1, a))
        print("  alpha%d (enclosure) [%s," % (i + 1, fmt(lo, 40)))
        print("                       %s]" % fmt(hi, 40))
        print("  -> %s   (width %.2e)" % ("CONTAINED" if lo <= v <= hi else "NOT CONTAINED",
                                           float(hi - lo)))
    print()
    print("  eigenvalues lambda = re +- i*im, and s = lambda + 1/lambda = 2*re:")
    for i in range(len(eig) // 2):        # one representative per conjugate pair
        re_, im = eig[2 * i]
        two_re = 2 * frac(re_)
        lo, hi = s[i]
        print("    2Re lambda = %s" % fmt(two_re, 40, sign=False))
        print("    s%d enclosure [%s, %s]" % (i + 1, fmt(lo, 40), fmt(hi, 40)))
        print("    -> %s" % ("CONTAINED" if lo <= two_re <= hi else "NOT CONTAINED"))

    print()
    print("=" * 78)
    print("2. Suvakov (2014), Table 1 row NC1, vs the catalogue row 6 / certificate")
    print("=" * 78)
    run = json.load(open(need("release_HHT6/run6.json", "run6.json")))
    pub = [frac(x) for x in run["published_exact"]]
    for key, idx in (("v_x", 0), ("v_y", 1), ("T", 2)):
        d = float(frac(SUV_2014[key]) - pub[idx])
        print("  %-4s 2014 print %-20s  catalogue %s" % (key, SUV_2014[key], fmt(pub[idx], 25, sign=False)))
        print("       difference (2014 print - catalogue) = %+.3e" % d)
    print()
    print("  Closure test of the 2014 printed point (36-digit Taylor integration,")
    print("  src/taylor3b.py, over the catalogue period, row 6):")
    print("     |Phi_T(x_2014) - x_2014| = 1.77e-06, transverse part 1.57e-07,")
    print("     time shift 7.79e-07;   same integrator on the catalogue point: 2.0e-34.")
    print("  -> the 2014 printed digits are the accuracy of that 2014 search")

    print()
    print("=" * 78)
    print("3. Dmitrasinovic et al. (2018), Table 2 row NC1 (8^7), vs the certificate")
    print("=" * 78)
    for i, key in ((0, "nu1"), (1, "nu2")):
        v = frac(DSHS_2018[key])
        lo, hi = alpha[i]
        mid = (lo + hi) / 2
        rel = float((mid - v) / v)
        print("  %s = %-10s   certificate alpha%d (midpoint of the enclosure) = %s"
              % (key, DSHS_2018[key], i + 1, fmt(mid, 25, sign=False)))
        print("       relative difference = %+.2e    absolute = %+.2e" % (rel, float(mid - v)))
    print()
    print("  The 2018 exponents were obtained from monodromy matrices of orbits that")
    print("  paper tabulates to 5-6 digits; the agreement is at the level of that")
    print("  tabulation (a few 1e-6 relative), not of the 40-digit catalogue values.")


if __name__ == "__main__":
    main()
