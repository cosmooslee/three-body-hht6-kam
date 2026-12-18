"""Candidate-chain planner.

Verbatim port of `astra_delivery/HHT6/plan.py` (same fixed-step search, same
tolerances) with one addition: the chain is checkpointed every 200 steps to
`plan{n}.part.json` and resumed on the next call, so that long orbits can be
planned across several process invocations.  The emitted `plan{n}.json` has
exactly the format `verify.py` reads.

Batch 17: the checkpoint is written to `plan{n}.part.json.tmp` and moved into
place with os.replace, because a call that ends by SIGKILL could otherwise
catch the write half done and leave a truncated checkpoint, which made row 904
restart from step 0 three times (bookkeeping only: the chain arithmetic, the
step search and the emitted plan are unchanged).
"""

import os, sys, time, json
from pathlib import Path
from flint import arb, ctx, fmpq
from kam.series import Series, evaluate
from kam.algebra import ArbL1
from kam.tm_cauchy import _scalar, _time, Rejected, top, symmetric


def load(n):
    return list(map(arb, json.loads(Path("rows.json").read_text())[str(n)]))


def _write_checkpoint(part, obj):
    """Atomic checkpoint write (batch 17): a SIGKILL can no longer truncate it."""
    tmp = part.with_name(part.name + ".tmp")
    tmp.write_text(json.dumps(obj))
    os.replace(tmp, part)


def make(n, N=30, bits=200, resume=True, width="1e-30"):
    start = time.perf_counter()
    ctx.prec = bits
    x, y, T, _ = load(n)
    part = Path(f"plan{n}.part.json")
    steps = []
    p = None
    t = None
    if resume and part.exists():
        try:
            c = json.loads(part.read_text())
        except Exception:
            c = None
        # The checkpoint stores `width` as the string of the arb enclosure (see the
        # write below), so accept both that and the raw argument.
        stored_width = {str(width), str(arb(width).upper())}
        if c and c.get("row") == n and c.get("N") == N and c.get("precision") == bits and c.get("width") in stored_width:
            steps = c["steps"]
            p = [arb(fmpq(s)) for s in c["p"]]
            t = arb(fmpq(c["t"]))
            print(n, "resumed at", len(steps), "steps", float(t), flush=True)
    if p is None:
        p = [z.mid() for z in [arb(2), arb(1), arb(0), x, -2 * x, 2 * y]]
        t = arb(0)
    target = (T - arb("1e-12")).mid()
    M = N + 4
    space = arb("0.0002").upper()
    width = arb(width).upper()
    tol = arb("1e-34")
    while t < target:
        S = Series(ArbL1, N + 10).build(p)
        A = _scalar([a + symmetric(width) for a in p], [space] * 6, M, True)
        h = arb(
            min(
                0.075,
                *[
                    (0.65e-34 / float(top(y[k] for y in A.Y))) ** (1 / k)
                    for k in range(N, M)
                    if top(y[k] for y in A.Y) > 0
                ],
            )
        )
        h = min(h, (target - t).mid())
        for _ in range(40):
            try:
                b = top(_time(A, h, h, N, M))
                if b < tol:
                    break
                h *= arb(min(0.99, 0.98 * (1e-34 / float(b)) ** (1 / N)))
            except Rejected:
                h /= 2
        else:
            raise RuntimeError(f"row {n}: no acceptable step at t={float(t)}")
        steps.append([[str(a.fmpq()) for a in p], str(h.fmpq())])
        t = (t + h).mid()
        p = [a.mid() for a in evaluate(S, h, N + 10)]
        if len(steps) % 200 == 0:
            _write_checkpoint(
                part,
                dict(
                    row=n,
                    precision=bits,
                    N=N,
                    width=str(width),
                    steps=steps,
                    p=[str(a.fmpq()) for a in p],
                    t=str(t.fmpq()),
                ),
            )
            print(n, "steps", len(steps), float(t), time.perf_counter() - start, flush=True)
    print("row", n, len(steps), "time", t, "q3", p[2], "seconds", time.perf_counter() - start)
    out = dict(
        row=n,
        precision=bits,
        N=N,
        space=str(space.fmpq()),
        width=str(width.fmpq()),
        steps=steps,
        end=[str(x.fmpq()) for x in p],
    )
    Path(f"plan{n}.json").write_text(json.dumps(out))
    part.unlink(missing_ok=True)
    return out


if __name__ == "__main__":
    n = int(sys.argv[1])
    kw = {}
    if len(sys.argv) > 2:
        kw["N"] = int(sys.argv[2])
    if len(sys.argv) > 3:
        kw["bits"] = int(sys.argv[3])
    if len(sys.argv) > 4:
        kw["width"] = sys.argv[4]
    make(n, **kw)
