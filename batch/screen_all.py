"""Full-catalogue (971-row) float screening with twist-relevant indicators.

The first screening (`batch/screen.py`) ranked candidates by the scale-invariant
closest approach rho = r_min*|E| alone and could only see the 55 rows that had
been float-surveyed.  The first batch showed why rho alone is not enough: row 39
has the second largest rho of the catalogue and still lost stage 4, because its
second multiplier pair sits on the parabolic boundary (s2 = 2 - 3e-10) and the
quadratic divisor of the normal form collapses.  So this script measures, for
every catalogue row, in float64:

  * r_min, rho = r_min*|E|, syzygy count, closure residual, step count;
  * the monodromy of the reduced 6D flow, hence the 4D section-map linear part
    L, hence (A = tr L, B = (A^2 - tr L^2)/2) -> s1, s2, alpha1, alpha2
    exactly as `kam/normalform_arb.py: spectrum()` does it;
  * s margins 2 - |s_i| with which stages 2 and 4 stand or fall,
  * the 1:-1 Krein gap |s2 - s1|,
  * the order<=4 non-resonance gap and the quadratic divisor minimum
    min |k1 a1 + k2 a2 - a_i|, |k| = 2 (the "second division"), as in
    `normalform_arb.nonres()` / `torsion()`.

Nothing here is rigorous; it is a ranking and a risk flag.  The floats are
propagated by the UNMODIFIED engine recurrence `kam/series.py: Series`, driven
by two new level-1 algebras defined here:

  FloatL1  plain IEEE doubles (the value part),
  DualL1   6-component first-order dual numbers (value + gradient w.r.t. the
           six initial coordinates), which turns the same build into the
           variational propagation -- no Jacobian algebra is hand-written.

The reduced model and its initial condition are the engine's own
(`kam/algebra.py: rhs_l1, hamiltonian_l1`):
  q = (q1,q2,q3), p = (p1,p2,p3) = (2, 1, 0, vx, -2vx, 2vy), H = -5/2 + 3(vx^2+vy^2).
The syzygy section is q3 = 0; the three pair distances are
  q1, sqrt(q2^2+q3^2), sqrt((q1-q2)^2+q3^2).

Usage
  python3 batch/screen_all.py --rows 1-55 --out out/screen_all_probe.jsonl
  python3 batch/screen_all.py --workers 4            # all 971 rows
"""

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
HHT6 = ROOT / "astra_delivery" / "HHT6"
if not (HHT6 / "kam").is_dir():  # published layout: the same engine sits at the root
    HHT6 = ROOT
sys.path.insert(0, str(HHT6))
sys.path.insert(0, str(ROOT / "src"))

from kam.series import Series, evaluate, evaluate_derivative  # noqa: E402
from kam.algebra import rhs_l1, hamiltonian_l1              # noqa: E402


# ------------------------------------------------------------------ algebras
class FloatL1:
    """Plain double arithmetic as a level-1 algebra for kam/series.Series."""

    name = "float"

    @staticmethod
    def zero():
        return 0.0

    @staticmethod
    def one():
        return 1.0

    @staticmethod
    def num(s):
        return float(s)

    @staticmethod
    def inv(a):
        return 1.0 / a

    @staticmethod
    def inv3h(a):
        return 1.0 / (a * math.sqrt(a))

    @staticmethod
    def sqrt(a):
        return math.sqrt(a)

    @staticmethod
    def is_ball():
        return False


NP = 6


class Dual:
    """value + gradient w.r.t. the six initial coordinates."""

    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v = v
        self.g = g

    def __add__(self, o):
        if isinstance(o, Dual):
            a, b = self.g, o.g
            return Dual(self.v + o.v, [a[i] + b[i] for i in range(NP)])
        return Dual(self.v + o, self.g)

    __radd__ = __add__

    def __sub__(self, o):
        if isinstance(o, Dual):
            a, b = self.g, o.g
            return Dual(self.v - o.v, [a[i] - b[i] for i in range(NP)])
        return Dual(self.v - o, self.g)

    def __rsub__(self, o):
        return Dual(o - self.v, [-x for x in self.g])

    def __neg__(self):
        return Dual(-self.v, [-x for x in self.g])

    def __mul__(self, o):
        if isinstance(o, Dual):
            a, b, u, w = self.g, o.g, self.v, o.v
            return Dual(u * w, [a[i] * w + u * b[i] for i in range(NP)])
        return Dual(self.v * o, [x * o for x in self.g])

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, Dual):
            a, b, u, w = self.g, o.g, self.v, o.v
            iw = 1.0 / w
            return Dual(u * iw, [(a[i] * w - u * b[i]) * iw * iw for i in range(NP)])
        return Dual(self.v / o, [x / o for x in self.g])

    def __rtruediv__(self, o):
        u, a = self.v, self.g
        iu = 1.0 / u
        return Dual(o * iu, [-o * a[i] * iu * iu for i in range(NP)])

    def __repr__(self):
        return f"Dual({self.v!r})"


class DualL1:
    """First-order automatic differentiation as a level-1 algebra."""

    name = "dual"

    @staticmethod
    def zero():
        return Dual(0.0, [0.0] * NP)

    @staticmethod
    def one():
        return Dual(1.0, [0.0] * NP)

    @staticmethod
    def num(s):
        return Dual(float(s), [0.0] * NP)

    @staticmethod
    def inv(a):
        u, g = a.v, a.g
        iu = 1.0 / u
        return Dual(iu, [-g[i] * iu * iu for i in range(NP)])

    @staticmethod
    def inv3h(a):
        u, g = a.v, a.g
        w = 1.0 / (u * math.sqrt(u))
        c = -1.5 * w / u
        return Dual(w, [c * g[i] for i in range(NP)])

    @staticmethod
    def sqrt(a):
        u, g = a.v, a.g
        r = math.sqrt(u)
        c = 0.5 / r
        return Dual(r, [c * g[i] for i in range(NP)])

    @staticmethod
    def is_ball():
        return False


# --------------------------------------------------------------- integrator
def val(x):
    return x.v if isinstance(x, Dual) else x


def _dist_min(q1, q2, q3):
    r2 = q2 * q2 + q3 * q3
    u2 = (q1 - q2) * (q1 - q2) + q3 * q3
    d = q1
    if r2 < d * d:
        d = math.sqrt(r2)
    if u2 < d * d:
        d = math.sqrt(u2)
    return d


def integrate(y0, tend, N=16, eps_rel=1e-11, hmax=0.2, samples=8, L1=DualL1):
    """One period of the reduced 6D flow with the engine recurrence.

    y0: list of six Duals (initial state + identity gradient).
    Returns the final state (Duals), r_min, crossing times of q3, step count.
    """
    S = None
    state = list(y0)
    t = 0.0
    rmin = (math.inf, 0.0)
    q3prev = val(state[2])
    crosses = []
    steps = 0
    while t < tend - 1e-13:
        S = Series(L1, N)
        S.build(state)
        # Cauchy tail of the highest kept coefficient
        h = hmax
        p = N - 1
        for comp in S.Y:
            a = abs(val(comp[N - 1]))
            if a > 0.0:
                h = min(h, (eps_rel * self_scale(state) / a) ** (1.0 / p))
        h = min(h, tend - t)
        ok = False
        for _ in range(12):
            yN = evaluate(S, h, N)
            yL = evaluate(S, h, N - 3)
            loc = max(abs(val(a) - val(b)) for a, b in zip(yN, yL))
            if loc <= eps_rel * self_scale(state) or h < 1e-13:
                ok = True
                break
            h *= 0.55
        if not ok:
            raise RuntimeError(f"step collapse at t={t:.4f}")
        for k in range(1, samples + 1):
            st = evaluate(S, h * (k / samples), N)
            a3 = val(st[2])
            if q3prev * a3 < 0.0:
                crosses.append(t + h * (k / samples))
            q3prev = a3
            d = _dist_min(val(st[0]), val(st[1]), val(st[2]))
            if d < rmin[0]:
                rmin = (d, t + h * (k / samples))
        state = yN
        t += h
        steps += 1
    return state, rmin, crosses, steps


def self_scale(state):
    s = 0.0
    for a in state:
        s = max(s, abs(val(a)))
    return max(1.0, s)


# ------------------------------------------------------------- indicators
def section_linear_part(M6, f6, y0v, H):
    """4x4 linear part of the q3=0 return map, from the 6D monodromy M6.

    The chart is (q1,q2,p1,p2) with p3 fixed by the energy; the return time is
    corrected so that the q3 displacement vanishes (Poincare section).
    """
    # dH/dp3 and dH/dz at y0, with the engine's own Hamiltonian
    g = [Dual(y0v[k], [1.0 if k == j else 0.0 for j in range(NP)]) for k in range(NP)]
    Hd = hamiltonian_l1(g[0], g[1], g[2], g[3], g[4], g[5], DualL1)
    dH = Hd.g
    if dH[5] == 0.0:
        raise RuntimeError("dH/dp3 vanished")
    # 6x4 embedding matrix E: state rows are (q1,q2,q3,p1,p2,p3).
    # Chart variables are (a,b,l,m) = (q1,q2,p1,p2) with p3 fixed by the
    # energy, so column j carries the corresponding dP3.
    E = [[0.0] * 4 for _ in range(6)]
    E[0][0] = 1.0
    E[1][1] = 1.0
    E[3][2] = 1.0
    E[4][3] = 1.0
    for col, row in ((0, 0), (1, 1), (2, 3), (3, 4)):
        E[5][col] = -dH[row] / dH[5]
    # N = M6 * E
    Nm = [[sum(M6[i][k] * E[k][j] for k in range(6)) for j in range(4)] for i in range(6)]
    if f6[2] == 0.0:
        raise RuntimeError("q3' vanished")
    return [[Nm[i][j] - f6[i] * Nm[2][j] / f6[2] for j in range(4)] for i in (0, 1, 3, 4)]


def spectrum(L):
    A = sum(L[i][i] for i in range(4))
    L2 = [[sum(L[i][k] * L[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    trL2 = sum(L2[i][i] for i in range(4))
    B = (A * A - trL2) / 2.0
    disc = A * A - 4.0 * (B - 2.0)
    if disc <= 0.0:
        raise RuntimeError("discriminant not positive (float)")
    sq = math.sqrt(disc)
    s = [(A - sq) / 2.0, (A + sq) / 2.0]
    alpha = [math.acos(max(-1.0, min(1.0, z / 2.0))) / (2.0 * math.pi) for z in s]
    det = L[0][0] * L[1][1] * L[2][2] * L[3][3]
    return dict(A=A, B=B, disc=disc, s=s, alpha=alpha)


def angle_gap(a1, a2, K=4):
    """Order<=4 non-resonance: min |k1 a1 + k2 a2 - m|, |k1|+|k2| <= 4, m in Z."""
    best = (math.inf, None)
    for k1 in range(-K, K + 1):
        for k2 in range(-K, K + 1):
            n = abs(k1) + abs(k2)
            if not 1 <= n <= K:
                continue
            x = k1 * a1 + k2 * a2
            gap = abs(x - round(x))
            if gap < best[0]:
                best = (gap, (k1, k2))
    return best


def divisor_min(a1, a2):
    """Quadratic divisor min |k.a - a_i|, |k| = 2 (the second division)."""
    best = (math.inf, None)
    for k1 in range(3):
        for k2 in range(3 - k1):
            if k1 + k2 != 2:
                continue
            for i, ai in enumerate((a1, a2)):
                x = k1 * a1 + k2 * a2 - ai
                if abs(x) < best[0]:
                    best = (abs(x), (k1, k2, i))
    return best


# Integrator settings (overridable from the command line; validated against the
# eight first-batch certificates -- s1, s2 agree to 1e-8 or better).
TUNE = dict(N=16, eps=1e-11, hmax=0.2, samples=8)


def screen_row(job):
    row, vx, vy, T, Ts, region, partner = job
    t0 = time.time()
    H = -2.5 + 3.0 * (vx * vx + vy * vy)
    y0v = [2.0, 1.0, 0.0, vx, -2.0 * vx, 2.0 * vy]
    dual = TUNE.get("dual", True)
    if dual:
        y0 = [Dual(y0v[k], [1.0 if k == j else 0.0 for j in range(NP)]) for k in range(NP)]
    else:
        y0 = list(y0v)
    A = DualL1 if dual else FloatL1
    rec = dict(
        row=row, region=region, partner=partner, T=T, Tstar=Ts,
        vx=vx, vy=vy, E=H,
        published=False,
    )
    try:
        yT, rmin, crosses, steps = integrate(
            y0, T, N=TUNE["N"], eps_rel=TUNE["eps"], hmax=TUNE["hmax"],
            samples=TUNE["samples"], L1=A,
        )
        rec.update(
            rmin=rmin[0], rmin_t=rmin[1], rho=rmin[0] * abs(H),
            ncross=len(crosses), steps=steps,
            closure=math.sqrt(sum((val(yT[k]) - y0v[k]) ** 2 for k in range(6))),
            rmin_m3=1.0 / rmin[0] ** 3,
        )
        if not dual:
            return rec
        M6 = [yT[k].g[:] for k in range(6)]
        f6 = rhs_l1(*y0v, FloatL1)
        L = section_linear_part(M6, f6, y0v, H)
        sp = spectrum(L)
        s1, s2 = sp["s"]
        a1, a2 = sp["alpha"]
        nr_gap, nr_k = angle_gap(a1, a2)
        dv_gap, dv_k = divisor_min(a1, a2)
        rec.update(
            s1=s1, s2=s2, alpha1=a1, alpha2=a2, trL=sp["A"], det_disc=sp["disc"],
            s2_minus_2=2.0 - abs(s2), s1_margin=2.0 - abs(s1),
            s_margin=min(2.0 - abs(s1), 2.0 - abs(s2)),
            krein_gap=abs(s2 - s1),
            nonres_gap=nr_gap, nonres_at=list(nr_k),
            div2_gap=dv_gap, div2_gap_mu=2.0 * math.sin(math.pi * dv_gap),
            div2_at=list(dv_k),
        )
    except Exception as e:  # keep the row in the table with the failure
        rec["error"] = f"{type(e).__name__}: {e}"
    rec["seconds"] = round(time.time() - t0, 2)
    return rec


# ------------------------------------------------------------------ driver
def read_rows(spec=None):
    import catalogue as C

    rows = C.load_catalogue()
    C.attach_regions(rows)
    pairs = C.symmetry_pairs(rows)
    out = []
    for o in rows:
        out.append(
            dict(
                row=o.row, vx=float(o.vx), vy=float(o.vy), T=float(o.T), Ts=float(o.Ts),
                region=o.region, partner=pairs.get(o.row),
            )
        )
    if spec:
        keep = set()
        for part in spec.split(","):
            if "-" in part:
                a, b = part.split("-")
                keep.update(range(int(a), int(b) + 1))
            elif part:
                keep.add(int(part))
        out = [r for r in out if r["row"] in keep]
    return out


def main():
    import multiprocessing as mp

    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default=None, help="e.g. 1-55,971")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--out", default=str(ROOT / "batch_results" / "screen_all.jsonl"))
    ap.add_argument("--append", action="store_true")
    ap.add_argument("--skip-done", action="store_true", help="skip rows already in --out")
    ap.add_argument("--order", default="1", help="1: catalogue order, 2: shortest T first")
    ap.add_argument("--budget", type=float, default=1e9, help="stop cleanly after this many seconds")
    ap.add_argument("--no-dual", action="store_true", help="skip the monodromy (rho only)")
    ap.add_argument("--N", type=int, default=TUNE["N"])
    ap.add_argument("--eps", type=float, default=TUNE["eps"])
    ap.add_argument("--hmax", type=float, default=TUNE["hmax"])
    ap.add_argument("--samples", type=int, default=TUNE["samples"])
    a = ap.parse_args()
    TUNE.update(N=a.N, eps=a.eps, hmax=a.hmax, samples=a.samples, dual=not a.no_dual)
    print("tuning", TUNE, flush=True)
    rows = read_rows(a.rows)
    if a.order == "2":
        rows.sort(key=lambda r: r["T"])
    path = Path(a.out)
    path.parent.mkdir(parents=True, exist_ok=True)
    if a.skip_done and path.exists():
        seen = set()
        for line in path.read_text().splitlines():
            try:
                seen.add(json.loads(line)["row"])
            except Exception:
                pass
        before = len(rows)
        rows = [r for r in rows if r["row"] not in seen]
        print(f"skip-done: {before - len(rows)} rows already screened", flush=True)
        a.append = True
    jobs = [(r["row"], r["vx"], r["vy"], r["T"], r["Ts"], r["region"], r["partner"]) for r in rows]
    mode = "a" if a.append else "w"
    done = 0
    t0 = time.time()
    with open(path, mode) as fh, mp.Pool(a.workers, maxtasksperchild=6) as pool:
        for rec in pool.imap_unordered(screen_row, jobs, 1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            done += 1
            if done % 20 == 0 or done == len(jobs):
                el = time.time() - t0
                print(
                    f"{done}/{len(jobs)} rows  {el:7.1f}s  {el/done:5.2f}s/row  "
                    f"eta {(len(jobs)-done)*el/done/60:5.1f} min",
                    flush=True,
                )
            if time.time() - t0 > a.budget:
                print(f"budget reached after {done}/{len(jobs)} rows", flush=True)
                break
    print("wrote", path)


if __name__ == "__main__":
    main()
