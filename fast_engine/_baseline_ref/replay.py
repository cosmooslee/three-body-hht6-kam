"""Fresh, single-command replay. Results and plan must be in this directory."""

import argparse, os, sys, time, platform, subprocess, hashlib, json
from pathlib import Path
from fractions import Fraction
import flint


def frac(s):
    return str(Fraction(s))


def metadata(n, times, workers):
    raw = json.loads(Path("rows.json").read_text())[str(n)]
    data = json.loads(Path(f"jet{n}.json").read_text())
    pub = list(map(Fraction, raw))
    init = [Fraction(2), Fraction(1), pub[0], -2 * pub[0]]
    dx = max(abs(Fraction(v) - c) for q, c in zip(data["X"], init) for v in q)
    info = dict(
        catalogue="Hristov, Hristova, Tanikawa 2026",
        row=n,
        source="https://db2.fmi.uni-sofia.bg/3bodystab971/ics_971_100.txt",
        retrieved="2026-12-14",
        published_strings=raw,
        published_exact=[str(x) for x in pub],
        masses=["1", "1", "1"],
        normalisation="Euler nominal, COM at rest, outer separation 2, positive p3 by reflection, fixed energy from printed velocities",
        energy=str(3 * (pub[0] ** 2 + pub[1] ** 2) - Fraction(5, 2)),
        symmetry="Euler reversal (a,b,l,m) -> (a,a-b,-l-m,m) on section",
        unknowns=["q1", "q2", "p1", "p2"],
        distance_to_printed_section_point=str(dx),
        exact_centre=data["centre"],
        box=data["X"],
        period=data["period"],
        definition="Single shooting. Plan centres are time-chain reference points, not shooting unknowns.",
        independent_verifier="see independent%d.json for the separate existence check" % n,
        result="four stages accepted by Arb run, independent existence status requires matching verifier output",
        integrator="analytic time-tail bootstrap, 30 time terms on spatial discs, 40 for centre, degree 3",
        seconds=times,
        workers=workers,
        python=platform.python_version(),
        platform=platform.platform(),
        compiler=platform.python_compiler(),
        machine=platform.machine(),
        cpu_count=os.cpu_count(),
        python_flint=flint.__version__,
        flint=flint.__FLINT_VERSION__,
        sha256={
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [Path(f"{v}{n}.json") for v in ("plan", "jet", "events", "torsion")]
        },
    )
    Path(f"run{n}.json").write_text(json.dumps(info, indent=1))


if __name__ == "__main__":
    os.chdir(Path(__file__).resolve().parent)
    parser = argparse.ArgumentParser()
    parser.add_argument("row", type=int, choices=[1, 6])
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--new-plan", action="store_true")
    args = parser.parse_args()
    times = {}

    def do(file, *extra):
        t = time.perf_counter()
        subprocess.run([sys.executable, file + ".py", str(args.row), *extra], check=True)
        times[file] = time.perf_counter() - t

    if args.new_plan:
        do("plan")
    for name in ("run", "independent"):
        Path(f"{name}{args.row}.json").unlink(missing_ok=True)
    do("build", str(args.workers))
    do("verify")
    do("check_events")
    do("finish")
    metadata(args.row, times, args.workers)
    do("independent", str(args.workers))
    print("Four-stage run and separate existence check accepted.", times)
