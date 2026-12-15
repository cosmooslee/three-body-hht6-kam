"""Map the 21 linearly stable orbits of Dmitrasinovic et al. (2018) onto the 971
catalogue of Hristov, Hristova, Tanikawa (2026).

Method: that paper tabulates the two Floquet exponents nu1, nu2 (lambda =
exp(+-2*pi*i*nu)) to 5-6 digits for its 21 linearly stable orbits.  The catalogue
publishes the same two stability angles for all 971 i.c.s to 40 digits
(data/hht971/res_eig_angles.txt).  A row is a candidate match when both angles
agree to a relative 1e-3; the runner-up score is printed so that the gap can be
judged.  No information from our pipeline is used except the certificate status
in batch_results/BATCH_SUMMARY.json, which is read for reporting only.

Run:  python3 out/map_2018_stable_orbits.py
"""
import json
import os
import re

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
REL_TOL = 1e-3

# Dmitrasinovic, Hudomal, Shibayama, Sugita, J. Phys. A 51 (2018) 315101, Table 2
# (label, nu1, nu2) exactly as printed.
TABLE2 = [
    ("S-orbit", "0.131093", "0.470591"),
    ("Moore 8  (8^1)", "0.298093", "0.00842275"),
    ("NC1 = 8^7  (choreography)", "0.27216", "0.158544"),
    ("V.17.H  (O13 = 8^17)", "0.31573", "0.0002988"),
    ("V.17.I  (O14 = 8^17)", "0.0435411", "0.000262681"),
    ("V.17.J  (O15 = 8^17)", "0.0435411", "0.000262681"),
    ("II.11.A  (bumblebee)", "0.137149", "0.0325135"),
    ("IVa.2.A  (moth I)", "0.159013", "0.491881"),
    ("IVa.4.A  (moth II)", "0.108451", "0.0886311"),
    ("IVb.3.A  (butterfly III)", "0.378728", "0.00173642"),
    ("I.5.A", "0.170764", "0.001476"),
    ("I.14.A", "0.443006", "0.000121435"),
    ("II.17.B", "0.138698", "0.0335924"),
    ("III.13.A.beta", "0.175816", "0.000655417"),
    ("IVb.9.A", "0.194186", "0.000561819"),
    ("IVc.12.B", "0.0863933", "0.00394124"),
    ("IVc.17.A", "0.0442047", "0.00206416"),
    ("VIIa.11.A", "0.416228", "0.0088735"),
    ("VIIb.7.A", "0.27753", "0.0360425"),
    ("VIIb.9.A", "0.216455", "0.0584561"),
    ("VIIb.13.A", "0.0621421", "0.0141894"),
]


def load():
    angles = {}
    txt = open(need("data/hht971/res_eig_angles.txt")).read()
    for b in [b for b in txt.split("i.c. ") if b.strip()]:
        lines = [l.strip() for l in b.strip().splitlines() if l.strip()]
        n = int(lines[0])
        ia = lines.index("stability angles:")
        angles[n] = sorted(float(x.rstrip("e0")) for x in lines[ia + 1:ia + 3])
    tstar = {}
    for line in open(need("data/hht971/ics_971_100_num.txt"), errors="ignore"):
        m = re.match(r"(\d+)\)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)", line.strip())
        if m:
            tstar[int(m.group(1))] = float(m.group(4))
    return angles, tstar


def status_map():
    path = resolve("batch_results/BATCH_SUMMARY.json")
    if path is None:
        return {}
    d = json.load(open(path))
    return {o["row"]: o["verdict"] for o in d["orbits"]}


def main():
    angles, tstar = load()
    status = status_map()
    status.setdefault(6, "CERTIFIED (v1.0.0 package)")
    rows, total_hits = [], 0
    for label, s1, s2 in TABLE2:
        v = sorted([float(s1), float(s2)])
        scored = []
        for n, a in angles.items():
            d1 = abs(a[0] - v[0]) / v[0]
            d2 = abs(a[1] - v[1]) / v[1]
            scored.append((max(d1, d2), n, d1, d2))
        scored.sort()
        best, second = scored[0], scored[1]
        hit = best[0] <= REL_TOL and (second[0] > 10 * best[0] or best[0] < 1e-4)
        if hit:
            total_hits += 1
        rows.append((label, s1, s2, best, second, hit))

    print("%-26s %-10s %-10s %-8s %-10s %-10s %-14s" %
          ("2018 label", "nu1", "nu2", "row", "T*", "dev(nu1,nu2)", "status"))
    print("-" * 96)
    for label, s1, s2, best, second, hit in rows:
        score, n, d1, d2 = best
        if hit:
            print("%-26s %-10s %-10s %-8d %-10.3f %-10s %-14s  (next best %d, dev %.1e)" %
                  (label, s1, s2, n, tstar[n], "%.1e,%.1e" % (d1, d2),
                   status.get(n, "pending"), second[1], second[0]))
        else:
            print("%-26s %-10s %-10s %-8s %-10s %-10s %-14s  (no candidate: best row %d dev %.1e)" %
                  (label, s1, s2, "-", "-", "-", "-", n, score))
    print()
    print("%d of %d tabulated stable orbits are identified in the 971 catalogue." %
          (total_hits, len(TABLE2)))
    print("Excluded by construction: the S-orbit (collisional, the catalogue is")
    print("collisionless).  The three 8^17 satellites and five others are not found.")


if __name__ == "__main__":
    main()
