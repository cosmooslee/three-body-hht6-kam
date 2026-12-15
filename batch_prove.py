#!/usr/bin/env python3
"""🪐 3체 궤도 대량 자동 증명 (Batch Certification Pipeline)

One orbit in, four certified stages out:

  plan   fixed-step candidate chain, every local time tail validated
         (kam/tm_cauchy analytic bootstrap, 200 bits, N=30)
  build  disposable local jet cache (multiprocessing; regenerated locally)
  verify chain links, crossings, Krawczyk existence (DF = DP - I),
         Euler-reversor invariance, degree-3 jet at the true event time
  events syzygy word and proof that no earlier labelled return exists
  finish enclosed Birkhoff normal form: ellipticity of the two pairs,
         order<=4 non-resonance, twist determinant det D != 0
  cert   certificate JSON in batch_results/HHT_row{NNN}.json

The four stages reuse the validated Arb engine of
`astra_delivery/HHT6` unchanged (`kam/tm_cauchy.py`, `kam/normalform_arb.py`,
`kam/local.py`, `kam/ring.py`, `kam/series.py`, `kam/algebra.py`).  Only the
row-specific tables of the delivered drivers (crossing counts, syzygy words,
row-1 regression) are replaced by explicit per-orbit values.

Usage
  python3 batch_prove.py 2 10 39 --workers 3
  python3 batch_prove.py 2 --stage cert          # reassemble certificate only
  python3 batch_prove.py --screen                # screening table only

Every stage is resumable: a long plan or cache is continued in the next call.
"""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
import traceback
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BATCH = ROOT / "batch"
HHT6 = ROOT / "astra_delivery" / "HHT6"
if not (HHT6 / "kam").is_dir():  # published layout: the same engine sits at the root
    HHT6 = ROOT
FAST = ROOT / "fast_engine"
# Which `kam` package the batch stage drivers import.  "orig" is the delivered
# astra_delivery/HHT6 engine (never modified); "fast" is fast_engine/kam, the
# C-core port whose equivalence is documented in fast_engine/BENCHMARK.md.
# The stage drivers in `batch/` are unchanged either way: only the arithmetic
# package on PYTHONPATH moves.
ENGINE = "orig"
RESULTS = ROOT / "batch_results"
WORK = RESULTS / "work"
AUTHOR = "Dongkeun Lee"
ENGINE_TEXT = {
    "orig": "astra_delivery/HHT6 (Arb 4-stage; python-flint 0.9.0 / FLINT 3.6.0, 200 bits)",
    "fast": (
        "fast_engine/kam C core (same FLINT 3.6.0 arb/acb arithmetic, 200 bits; "
        "C port of the spatial jet recursion and time recursion) driving the unchanged "
        "batch/ stage drivers; astra_delivery/HHT6 untouched"
    ),
}


# ---------------------------------------------------------------- catalogue

def catalogue():
    rows = {}
    for i, line in enumerate((ROOT / "data" / "ics_971_100.txt").read_text().splitlines(), 1):
        parts = line.split()
        if len(parts) >= 4:
            rows[i] = parts[:4]
    return rows


def survey():
    out = {}
    for name in ("survey_1_30.json", "survey_31_55.json"):
        p = ROOT / "out" / name
        if p.exists():
            for r in json.loads(p.read_text()):
                out[r["row"]] = r
    return out


def screening():
    """Float screening table (all 971 rows) — used only for labels the old
    55-row survey does not carry (region, partner, rho)."""
    p = RESULTS / "screening.json"
    if not p.exists():
        return {}
    try:
        return {r["row"]: r for r in json.loads(p.read_text())["rows"]}
    except Exception:
        return {}


def workdir(n):
    d = WORK / f"row{n:03d}"
    d.mkdir(parents=True, exist_ok=True)
    rows = d / "rows.json"
    if not rows.exists():
        rows.write_text(json.dumps({str(k): v for k, v in catalogue().items()}))
    return d


# ---------------------------------------------------------------- subprocess

def engine_path():
    return FAST if ENGINE == "fast" else HHT6


def env():
    e = dict(os.environ)
    parts = [str(BATCH), str(engine_path())]
    if e.get("PYTHONPATH"):
        parts.append(e["PYTHONPATH"])
    e["PYTHONPATH"] = os.pathsep.join(parts)
    e["PYTHONUNBUFFERED"] = "1"
    return e


def tail(path, k=8):
    if not Path(path).exists():
        return ""
    lines = [x for x in Path(path).read_text(errors="replace").splitlines() if x.strip()]
    return " | ".join(lines[-k:])


def call(script, args, cwd, log, limit):
    """Run one stage script; return (returncode, timed_out)."""
    cmd = [sys.executable, "-u", str(BATCH / script), *map(str, args)]
    with open(log, "a") as f:
        f.write(f"\n$ {' '.join(cmd)}  (cwd={cwd})\n")
        f.flush()
        try:
            r = subprocess.run(
                cmd, cwd=cwd, env=env(), stdout=f, stderr=subprocess.STDOUT, timeout=limit
            )
            return r.returncode, False
        except subprocess.TimeoutExpired:
            return None, True


def progress(d, script):
    """Monotone progress measure for a resumable stage."""
    if script == "plan.py":
        parts = list(d.glob("plan*.part.json"))
        return max((p.stat().st_size for p in parts), default=0)
    if script == "build.py":
        return sum(x.stat().st_size for x in d.glob("cache*.jsonl"))
    return 0


def resumable(script, args, d, log, done, limit, attempts=40, label=""):
    """Run a stage that checkpoints, until `done()` holds."""
    stall = 0
    last = None
    for i in range(attempts):
        if done():
            return True, ""
        code, timeout = call(script, args, d, log, limit)
        if done():
            return True, ""
        now = progress(d, script)
        stall = stall + 1 if last is not None and now <= last else 0
        last = now
        if not timeout and code not in (0, None) and now == 0:
            return False, f"{label}:exit{code}:{tail(log)}"
        if stall >= 3:
            return False, f"{label}:no-progress:{tail(log)}"
    return False, f"{label}:attempts-exhausted:{tail(log)}"


def once(script, args, d, log, limit, label, target):
    tgt = d / target
    if tgt.exists():
        return True, ""
    code, timeout = call(script, args, d, log, limit)
    if timeout:
        code, timeout = call(script, args, d, log, limit)
    if tgt.exists():
        return True, ""
    return False, f"{label}:exit{code}:{tail(log)}"


# ---------------------------------------------------------------- one orbit

RADII = ["1e-35", "1e-37", "1e-34", "1e-33", "1e-36", "1e-32"]


def prove(n, workers=3, radius="auto", stage="all", limit=280, keep_cache=False, width="1e-30"):
    cat, srv = catalogue(), survey()
    if n not in cat:
        raise SystemExit(f"row {n} outside the 971-row catalogue")
    d = workdir(n)
    logs = d / "logs"
    logs.mkdir(exist_ok=True)
    times = {}
    failures = []

    def jet_steps():
        p = d / f"plan{n}.json"
        return len(json.loads(p.read_text())["steps"]) if p.exists() else 10**9

    stages = ["plan", "build", "verify", "events", "finish"] if stage == "all" else [stage]
    srv_n = srv.get(n) or {}
    if not srv_n:  # rows above 55 only have the 971-row float screening
        row = screening().get(n)
        if row:
            # ncross is deliberately not taken from here: the screening counts it with
            # a different bookkeeping at t=T than the plan chain, so stage 1 keeps its
            # period check only (as for the other rows above 55).
            srv_n = {k: row.get(k) for k in ("region", "partner", "rmin", "E") if row.get(k) is not None}
    for st in stages:
        t0 = time.perf_counter()
        log = logs / f"{st}.log"
        if st == "plan":
            ok, why = resumable(
                "plan.py", [n, 30, 200, width], d, log, lambda: (d / f"plan{n}.json").exists(), limit, label=st
            )
        elif st == "build":
            def built():
                # Sharded cache: one header line per shard, then one line per step.
                lines = 0
                shards = sorted(d.glob(f"cache{n}.p*.jsonl"))
                if shards:
                    for s in shards:
                        lines += max(0, len(s.read_text().splitlines()) - 1)
                else:
                    p = d / f"cache{n}.jsonl"
                    if p.exists():
                        lines = len(p.read_text().splitlines()) - 1
                return lines >= jet_steps()  # one line per step; the header is not counted

            ok, why = resumable(
                "build.py", [n, workers], d, log, built, limit, label=st
            )
        elif st == "verify":
            ladder = RADII if radius in ("auto", "", None) else [radius]
            ok, why = False, "no radius tried"
            for cand in ladder:
                if (d / f"jet{n}.json").exists():
                    ok, why = True, ""
                    break
                ok, why = once("verify.py", [n, cand], d, log, limit, f"verify r={cand}", f"jet{n}.json")
                print(f"[row {n}] verify r={cand} {'ok' if ok else 'rejected'}", flush=True)
                if ok:
                    radius = cand
                    break
        elif st == "events":
            ok, why = once("check_events.py", [n], d, log, limit, "events", f"events{n}.json")
        elif st == "finish":
            ok, why = once("finish.py", [n], d, log, limit, "finish", f"torsion{n}.json")
            if not ok and (d / f"normalform{n}.json").exists():
                ok, why = True, ""  # failure of stage 2/3/4 recorded in normalform.json
        else:  # cert
            ok, why = True, ""
        times[st] = round(time.perf_counter() - t0, 2)
        print(f"[row {n}] {st:<7} {'ok' if ok else 'FAIL'} {times[st]}s {'' if ok else why[:200]}", flush=True)
        if not ok:
            failures.append(why)
            break
    # stage-specific certificate
    cert = build_cert(n, d, cat, srv_n, times, failures, workers, radius)
    prev = RESULTS / f"HHT_row{n:03d}.json"
    if prev.exists():
        try:
            old = json.loads(prev.read_text()).get("timings_s", {})
            merged = dict(old)
            merged.update({k: v for k, v in times.items() if v})
            cert["timings_s"] = merged
        except Exception:
            pass
    out = RESULTS / f"HHT_row{n:03d}.json"
    out.write_text(json.dumps(cert, indent=1))
    print(f"[row {n}] {cert['verdict']}", cert.get("reason", ""), flush=True)
    if cert["verdict"] == "CERTIFIED" and not keep_cache:
        for f in d.glob("cache*.jsonl"):
            f.unlink()
    return cert


# ---------------------------------------------------------------- certificate

def _box_radius(jet):
    try:
        lo, hi = jet["X"][0]
        return repr(float((Fraction(hi) - Fraction(lo)) / 2))
    except Exception:
        return None


def _plan_width(d, n):
    p = d / f"plan{n}.json"
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text())["width"]
    except Exception:
        return None


def iv(x):
    """Endpoint pair -> (lo, hi) as Fractions."""
    if isinstance(x, dict):  # complex acb
        return iv(x["re"])
    lo, hi = x
    return Fraction(lo), Fraction(hi)


def approx(x):
    lo, hi = iv(x)
    return float((lo + hi) / 2)


def width(x):
    lo, hi = iv(x)
    return float(hi - lo)


def build_cert(n, d, cat, srv, times, failures, workers, radius):
    vx, vy, T, Ts = cat[n]
    cert = dict(
        author=AUTHOR,
        pipeline="three-body-kam/batch_prove.py",
        engine=ENGINE_TEXT.get(ENGINE, ENGINE_TEXT["orig"]),
        producer_engine=ENGINE,
        row=n,
        published=dict(vx=vx, vy=vy, T=T, Tstar=Ts),
        orbit=dict(
            region=srv.get("region"),
            partner=srv.get("partner"),
            rmin=srv.get("rmin"),
            rho=(srv["rmin"] * abs(srv["E"])) if srv.get("rmin") else None,
            float_ncross=srv.get("ncross"),
            float_closure=srv.get("closure"),
        ),
        environment=dict(python=sys.version.split()[0]),
        stages={},
        timings_s=times,
        timings_note="seconds of the invocation(s) that wrote this certificate; plan and cache stages were resumed across calls on a 4 vCPU host",
        work_dir=str(d.relative_to(ROOT)),
    )
    jet_p, tor_p, nf_p, ev_p = (d / f"{k}{n}.json" for k in ("jet", "torsion", "normalform", "events"))
    jet = json.loads(jet_p.read_text()) if jet_p.exists() else None
    tor = json.loads(tor_p.read_text()) if tor_p.exists() else None
    nf = json.loads(nf_p.read_text()) if nf_p.exists() else None
    ev = json.loads(ev_p.read_text()) if ev_p.exists() else None

    # ---- stage 1: existence
    s1 = dict(verdict="FAIL", method="Krawczyk, DF = DPhi - I, single shooting")
    if jet:
        internal = len(jet["crossings"]) - 1
        s1.update(
            radius=_box_radius(jet) or radius,
            chain_width=_plan_width(d, n),
            box=jet["X"],
            energy=jet["H"],
            period=jet["period"],
            defect_norm_upper=Approx(jet["norm_upper"]),
            krawczyk_ratio_upper=Approx(jet["K_ratio_upper"]),
            max_chain_link=Approx(jet["max_link"]),
            time_tail_max=Approx(jet["time_tail_max"]),
            crossings=len(jet["crossings"]),
            interior_crossings=internal,
            contour_steps=jet["steps"],
            precision_bits=jet["prec"],
            time_terms=jet["N"],
        )
        tlo, thi = iv(jet["period"])
        s1["published_T_inside_period"] = tlo <= Fraction(T) <= thi
        ok = s1["published_T_inside_period"]
        if srv.get("ncross") is not None:
            s1["survey_crossings"] = srv["ncross"]
            # The float survey counts the crossing at t=T in some rows and not
            # in others, so accept either bookkeeping; a real miss would differ
            # by more than one.
            ok = ok and len(jet["crossings"]) in (srv["ncross"], srv["ncross"] + 1)
        s1["verdict"] = "PASS" if ok else "FAIL"
        if not ok:
            s1["reason"] = "period or crossing count disagrees with the catalogue"
    else:
        s1["reason"] = failures[0] if failures else "no jet file"

    # ---- stage 2..4 from the normal form
    s2 = dict(verdict="FAIL", method="symplectic monodromy spectrum (a=tr L, b=(a^2-tr L^2)/2)")
    s3 = dict(verdict="FAIL", method="order<=4 divisor gaps |k1 a1 + k2 a2 - m|")
    s4 = dict(verdict="FAIL", method="third-order Birkhoff normal form, det D != 0")
    if tor and tor.get("ok"):
        lo1, hi1 = iv(tor["s"][0])
        lo2, hi2 = iv(tor["s"][1])
        s2.update(
            s1=[float(lo1), float(hi1)],
            s2=[float(lo2), float(hi2)],
            alpha=[[float(iv(a)[0]), float(iv(a)[1])] for a in tor["alpha"]],
            krein_signs=tor.get("sigma"),
            discriminants=[approx(tor["disc"]), width(tor["disc"])],
        )
        s2["verdict"] = (
            "PASS"
            if hi1 < 2 and lo1 > -2 and hi2 < 2 and lo2 > -2 and hi1 < lo2
            else "FAIL"
        )
        nr = tor["nonres"]
        s3.update(
            min_multiplier_gap=Approx(nr[0]),
            multiplier_at=nr[1],
            min_angle_gap=Approx(tor["nonres_alpha"][0]),
            angle_at=tor["nonres_alpha"][1],
            quadratic_divisor_min=Approx(tor["divisor_min"]),
        )
        s3["verdict"] = (
            "PASS" if iv(nr[0])[0] > 0 and iv(tor["divisor_min"])[0] > 0 else "FAIL"
        )
        dlo, dhi = iv(tor["detD"])
        s4.update(
            detD=[float(dlo), float(dhi)],
            detD_width=float(dhi - dlo),
            twist_ok=tor.get("twist_ok"),
            symmetry_gap=tor.get("symmetry_gap"),
            uniform_cubic_radius=Approx(tor["uniform_cubic_radius"]),
        )
        s4["verdict"] = "PASS" if tor.get("twist_ok") and (dlo > 0 or dhi < 0) else "FAIL"
    elif nf and not nf.get("ok"):
        stage = nf.get("failed_stage")
        msg = nf.get("message")
        for s in (s2, s3, s4):
            s["normal_form_message"] = msg
        {2: s2, 3: s3, 4: s4}.get(stage, s4)["reason"] = msg
        if nf.get("eigenvalues"):
            s2["eigenvalues"] = nf["eigenvalues"]
    else:
        why = failures[0] if failures else "normal form not reached"
        s2["reason"] = why

    if ev:
        cert["syzygy"] = dict(word=ev["word"], length=len(ev["word"]), events=len(ev["interior"]))

    cert["stages"] = {
        "1_existence": s1,
        "2_linear_stability": s2,
        "3_nonresonance": s3,
        "4_twist": s4,
    }
    verdicts = {k: v["verdict"] for k, v in cert["stages"].items()}
    cert["cost"] = dict(
        steps=jet["steps"] if jet else None,
        crossings=len(jet["crossings"]) if jet else None,
        precision_bits=jet["prec"] if jet else None,
        time_terms=jet["N"] if jet else None,
        workers=workers,
    )
    cert["stage_verdicts"] = verdicts
    if all(v == "PASS" for v in verdicts.values()):
        cert["verdict"] = "CERTIFIED"
        cert["reason"] = ""
    else:
        cert["verdict"] = "FAILED"
        first = next(k for k in sorted(verdicts) if verdicts[k] != "PASS")
        cert["failed_stage"] = first
        cert["reason"] = cert["stages"][first].get("reason") or f"stage {first} not closed"
    cert["note"] = (
        "Computer-assisted certificate, not peer reviewed. No claim of world first: rows 1, 4 and 88 "
        "already carry KAM proofs by Kapela-Simo (2017) and Nguyen (2026). Independent existence "
        "verifier (independent.py) is not run in this batch; the existence stage here is the primary "
        "Krawczyk image only."
    )
    cert["hashes"] = {}
    for k in ("plan", "jet", "torsion", "normalform", "events"):
        p = d / f"{k}{n}.json"
        if p.exists():
            cert["hashes"][f"{k}{n}.json"] = hashlib.sha256(p.read_bytes()).hexdigest()
    return cert


class Approx(float):
    """Print an interval midpoint as a float in JSON."""

    def __new__(cls, x):
        if isinstance(x, str):
            return float(Fraction(x))
        if isinstance(x, (list, tuple)) and len(x) == 2:
            lo, hi = (Fraction(v) if not isinstance(v, float) else v for v in x)
            return float((lo + hi) / 2)
        return float.__new__(cls, float(x))


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rows", nargs="*", type=int)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--radius", default="auto", help="Krawczyk box radius, or 'auto' to scan the ladder")
    ap.add_argument("--stage", default="all")
    ap.add_argument("--limit", type=int, default=280)
    ap.add_argument("--keep-cache", action="store_true")
    ap.add_argument("--width", default="1e-30")
    ap.add_argument("--engine", default="orig", choices=sorted(ENGINE_TEXT),
                    help="kam package for the stages: orig = astra_delivery/HHT6, fast = fast_engine")
    ap.add_argument("--screen", action="store_true")
    a = ap.parse_args()
    global ENGINE
    ENGINE = a.engine
    if a.screen:
        subprocess.run([sys.executable, str(BATCH / "screen.py")], check=False)
        return
    if not a.rows:
        raise SystemExit("give at least one row number, or --screen")
    RESULTS.mkdir(exist_ok=True)
    for n in a.rows:
        try:
            prove(n, a.workers, a.radius, a.stage, a.limit, a.keep_cache, a.width)
        except Exception:
            traceback.print_exc()


if __name__ == "__main__":
    main()
