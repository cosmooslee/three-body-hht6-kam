"""Return to the exact nominal outer separation 2 by Newtonian similarity.
Requires the symmetry proof in verify.py and AUDIT.md."""

from pathlib import Path
import json, sys
from flint import ctx, arb, fmpq
from fractions import Fraction
from verify import exact_interval, embed
from kam.tm_cauchy import require


def iv(v):
    return arb(fmpq(v[0])).union(arb(fmpq(v[1])))


def convert(n):
    ctx.prec = 200

    def read(label):
        return json.loads(Path(f"{label}{n}.json").read_text())

    j = read("jet")
    nf = read("torsion")
    y = [iv(row[0]) for row in j["K"]]
    a, b, l, m = y
    h = iv(j["H"])
    v = embed(y, h)[5].v[0]
    scale = 2 / a
    action = scale.sqrt()
    x0 = l / action
    y0 = v / (2 * action)
    period = iv(j["period"]) * scale * action
    ts = period * (-h / scale) * (-h / scale).sqrt()
    printed = list(map(Fraction, json.loads(Path("rows.json").read_text())[str(n)]))
    vals = [x0, y0, period, ts]
    intervals = [exact_interval(z) for z in vals]
    for i in range(4):
        require(
            Fraction(intervals[i][0]) <= printed[i] <= Fraction(intervals[i][1]),
            "printed value outside nominal-scale interval",
        )
    deltas = [str(max(abs(Fraction(v) - p) for v in w)) for w, p in zip(intervals, printed)]
    data = dict(
        row=n,
        outer_separation="2",
        scale=exact_interval(scale),
        vx_vy_T_Tstar=intervals,
        max_distances=deltas,
        D=[[exact_interval(iv(x) / action) for x in r] for r in nf["D"]],
        detD=exact_interval(iv(nf["detD"]) / scale),
    )
    Path(f"catalogue{n}.json").write_text(json.dumps(data, indent=1))
    print("nominal scale", vals, "maximum distances", [float(Fraction(x)) for x in deltas])


if __name__ == "__main__":
    convert(int(sys.argv[1]))
