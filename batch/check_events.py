"""Supplementary catalogue checks. Rerun the few short steps containing events.
Uses verify.py output (including the proof of exactly one event in each bracket).

Batch port of `astra_delivery/HHT6/check_events.py`: the row-specific syzygy
word table `{6: "213"*14, 1: "213213", 2: ...}` is replaced by an optional
expectation and the computed word is always recorded. The no-earlier-return
test is unchanged."""

from flint import arb, ctx, fmpq
from pathlib import Path
from kam.tm_cauchy import _scalar, _time, symmetric, require
from kam.series import evaluate
from kam.algebra import ArbL1
from verify import exact_interval, thin
import json, sys


def check(n, expected_word=None):
    plan = json.loads(Path(f"plan{n}.json").read_text())
    data = json.loads(Path(f"jet{n}.json").read_text())
    ctx.prec = plan["precision"]
    N = plan["N"]
    width = thin(plan["width"])
    a0, b0, l0, m0 = [arb(fmpq(a)).union(arb(fmpq(b))) for a, b in data["X"]]
    # Every fixed-time bracket for a pre-final crossing is one full step.
    t = arb(0)
    wanted = data["crossings"][:-1]
    syz = "2"
    info = []
    for j, (p, h) in enumerate(plan["steps"]):
        h = thin(h)
        bracket = [exact_interval(t)[0], exact_interval(t + h)[1]]
        t += h
        if not wanted or bracket != wanted[0]:
            continue
        wanted.pop(0)
        X = [thin(z) + symmetric(width) for z in p]
        S = _scalar(X, [arb(0)] * 6, N + 4, False)
        b = _time(S, h, h, N, N + 4)

        def at(J):
            return [x + symmetric(e) for x, e in zip(evaluate(S, J, N), b)]

        J = arb(0).union(h)
        from kam.algebra import rhs_l1

        rate = rhs_l1(*at(J), ArbL1)[2]
        require(rate > 0 or rate < 0, "derivative")
        # Interval Newton on the local box contracts the event bracket.
        for _ in range(6):
            mid = J.mid()
            J = J.intersection(mid - at(mid)[2] / rate)
        state = at(J)
        a, b2, c, l, m, _ = state
        label = "1" if b2 < 0 else "3" if b2 > a else "2" if b2 > 0 and b2 < a else "?"
        require(label != "?" and c.contains(0), "ambiguous middle body")
        syz += label
        require(
            rate < 0 or any(not x.overlaps(y) for x, y in zip((a, b2, l, m), (a0, b0, l0, m0))),
            "possible shorter labelled period",
        )
        info.append(
            dict(
                step=j,
                section_state=list(map(exact_interval, state)),
                time=exact_interval(t - h + J),
                middle=label,
            )
        )
    require(not wanted, "brackets")
    if expected_word is not None:
        require(syz == expected_word, "catalogue sequence " + syz)
    print("syzygies", syz, "no earlier labelled return")
    Path(f"events{n}.json").write_text(json.dumps(dict(word=syz, interior=info), indent=1))


if __name__ == "__main__":
    check(int(sys.argv[1]))
