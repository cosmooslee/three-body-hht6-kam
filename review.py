"""Check rational outputs, SHA links and display bounds. Does not integrate."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path


def ok(value):
    if not value:
        raise RuntimeError("output consistency or bound failed")


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def contains(pair, number):
    return Q(pair[0]) <= Q(number) <= Q(pair[1])


def within(pair, lower, upper):
    ok(Q(lower) < Q(pair[0]) <= Q(pair[1]) < Q(upper))


def review(n):
    def read(name):
        return json.loads(Path(f"{name}{n}.json").read_text())

    info = read("run")
    for name, sha in info["sha256"].items():
        ok(digest(name) == sha)
    a = read("torsion")
    j = read("jet")
    e = read("events")
    g = read("independent")
    c = read("catalogue")
    ok(g["run_sha256"] == digest(f"run{n}.json"))
    ok(a["jet_sha256"] == digest(f"jet{n}.json") and a["plan_sha256"] == digest(f"plan{n}.json"))
    ok(j["steps"] == g["steps"] == len(read("plan")["steps"]))
    ok(g["input_metadata_checked"] and g["period_inside_claim"])
    ok(len(e["word"]) == g["crossings"] == len(j["crossings"]))
    ok(g["distance_to_printed_section_point"] == info["distance_to_printed_section_point"])
    for t in g["period"]:
        ok(contains(j["period"], t))
    for ref, pair in zip(info["published_exact"], c["vx_vy_T_Tstar"], strict=True):
        ok(contains(pair, ref))
    for q in ([r[0] for r in j["K"]], g["K"]):
        for k, b in zip(q, j["X"], strict=True):
            within(k, *b)
    ok(Q(g["norm_bound"]) < 1 and Q(j["norm_upper"]) < 1)
    ok(a["sigma"] == [1, -1] and a["twist_ok"] and contains(a["symmetry_gap"], 0))
    ok(len(a["divisors"]) == 40 and all(Q(x[0]) > 0 for x in a["divisors"]))
    ok(all(contains(z["im"], 0) for row in a["d"] for z in row))
    if n == 6:
        for key in ["detD"]:
            for z in (a, c):
                within(z[key], "-8657050.913", "-8657050.851")
        for pair, lo, hi in zip(
            a["D"][0] + a["D"][1],
            ["-1707.811355", "-3246.031111", "-3246.031111", "-1100.629213"],
            ["-1707.811349", "-3246.031102", "-3246.031102", "-1100.629209"],
        ):
            within(pair, lo, hi)
        within(
            j["period"],
            "35.0430870216673892231023115975993789",
            "35.0430870216673892231023115975993874",
        )
        ok(Q(a["divisor_min"][0]) > Q("0.2813452672853"))
        ok(Q(a["nonres"][0][0]) > Q("0.1567631799850"))
        ok(Q(a["nonres_alpha"][0][0]) > Q("0.02497525294675"))
        ok(Q(a["uniform_cubic_radius"][0]) > Q("1.64"))
        ok(Q(g["K_distance"]) < Q("8.86e-39") and Q(g["norm_bound"]) < Q("0.000885"))
        ok(Q(j["K_ratio_upper"]) < Q("1.167e-9") and Q(j["norm_upper"]) < Q("1.274e-21"))
        ok(
            Q(j["time_tail_max"]) < Q("7.2e-35")
            and Q(j["min_distance_fixed_chain"]) > Q("0.3525")
        )
        ok(Q(j["jet_radii"][2]) < Q("4.429e-7"))
    else:
        within(a["detD"], "-15.303079316597", "-15.303079316582")
    print("row", n, "linked data and rational display bounds passed")


if __name__ == "__main__":
    review(1)
    review(6)
