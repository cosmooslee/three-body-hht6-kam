"""Re-split steps of the independently refined plan (orbits/<tag>/plan_indep.json)
whose cached Taylor-model gain / error is still too large for the claimed box
radius r = 1e-29 (near close approach the point-wise Lipschitz proxy used by
make_indep_plan.py underestimates the polynomial bound by ~2x).

Reads the existing cache (indep3d.p*.jsonl), keeps rows of unchanged steps,
computes the two half-step rows (h/2 from the same start state, h/2 from the
candidate midpoint) with indep_3d_multi.step(), rewrites plan_indep.json and
the shard files with the new header (sha of the new plan file).

Usage: python3 resplit_indep.py TAG [GAIN_THR] [ERR_THR]
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import indep_3d_multi as I
from flint import ctx

HERE = Path(__file__).resolve().parent


def load_shards(folder):
    shards = []
    k = 0
    while (folder / f"indep3d.p{k}.jsonl").exists():
        shards.append((folder / f"indep3d.p{k}.jsonl").read_text().splitlines())
        k += 1
    header = json.loads(shards[0][0])
    rows = []
    for lines in shards:
        assert json.loads(lines[0]) == header, "shard header mismatch"
        rows += lines[1:]
    return header, rows


def write_shards(folder, header, rows):
    k = 0
    while (folder / f"indep3d.p{k}.jsonl").exists():
        (folder / f"indep3d.p{k}.jsonl").unlink()
        k += 1
    for s in range(0, len(rows), I.SHARD):
        part = rows[s:s + I.SHARD]
        with open(folder / f"indep3d.p{s // I.SHARD}.jsonl", "w") as f:
            f.write(json.dumps(header) + "\n")
            for line in part:
                f.write(line + "\n")


def main(tag, gain_thr=100.0, err_thr=1e-38):
    folder = HERE / "orbits" / tag
    plan = json.loads((folder / "plan_indep.json").read_text())
    header, rows = load_shards(folder)
    assert len(rows) == len(plan["steps"]), (len(rows), len(plan["steps"]))
    eps = int(Q(header[3]) * I.ONE)
    ctx.prec = I.BITS
    ctx.cap = I.ORDER
    I.load_frame(folder)
    I.init_worker(str(folder))
    fr_ball, fr_arb, fr_tm2, mu_ball, mu_arb, mu_tm2 = I._FR_CONST
    new_steps, new_rows = [], []
    nsplit = 0
    for i, (st, row) in enumerate(zip(plan["steps"], rows)):
        r = json.loads(row)
        gain, tail = r[4], r[5] / I.ONE
        if gain > gain_thr or tail > err_thr:
            p = [I.dyadic(x) for x in st[0]]
            h = I.dyadic(st[1])
            h2 = h // 2
            try:
                P = I.candidates(p, h2, fr_arb, mu_arb)
                q_mid = [z.at1().m for z in P]
                res1 = I.step((i, p, h2, eps, None))
                res2 = I.step((i, q_mid, h2, eps, None))
            except ArithmeticError as e:
                print("skip split at", i, e)
                new_steps.append(st)
                new_rows.append(row)
                continue
            new_steps.append([[str(Q(x, I.ONE)) for x in p], str(Q(h2, I.ONE))])
            new_rows.append(json.dumps(I.pack(res1)))
            new_steps.append([[str(Q(x, I.ONE)) for x in q_mid], str(Q(h2, I.ONE))])
            new_rows.append(json.dumps(I.pack(res2)))
            nsplit += 1
        else:
            new_steps.append(st)
            new_rows.append(row)
    plan["steps"] = new_steps
    plan["resplit"] = dict(gain_thr=gain_thr, err_thr=err_thr, nsplit=nsplit,
                           prev_steps=len(rows), steps=len(new_steps))
    (folder / "plan_indep.json").write_text(json.dumps(plan))
    I.PLAN_FILE = folder / "plan_indep.json"
    header2 = I.make_header(eps, folder)
    write_shards(folder, header2, new_rows)
    print(f"[{tag}] resplit {nsplit} steps: {len(rows)} -> {len(new_steps)} steps; shards rewritten", flush=True)


if __name__ == "__main__":
    tag = sys.argv[1]
    gt = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
    et = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-38
    main(tag, gt, et)
