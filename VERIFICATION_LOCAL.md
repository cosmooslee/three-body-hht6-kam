# Local verification record — HHT rows 1 and 6

Run by the owner of this workspace (Dongkeun Lee) on 2026-12-14.
Host: Linux x86-64 guest, 4 CPUs, Python 3.12.16, python-flint 0.9.0, FLINT 3.6.0.
Nothing in this record is an independent referee report; it documents that the delivered
pipeline and the independent verifiers were executed here, from the delivered package,
and what they returned.

## 0. Provenance of the two deliveries

| Package | Source | SHA-256 |
|---|---|---|
| `HHT6_Arb.zip` (four-stage pipeline) | ChatGPT thread `6b1f7153-8240-83ee-86d9-ce540d78d385`, GPT-6.3 Astra / Extra High, answer of 2026-12-14 | see `downloads/` copy |
| `HHT6_twist_independent.zip` (stage-4 independent verifier) | same thread, follow-up request of 2026-12-14 | see `downloads/` copy |

Both archives verified against their own `SHA256SUMS` before use. All 60 entries of the
pipeline manifest were `OK`; the stage-4 archive verified `OK` for all 12 entries
(`sha256sum -c SHA256SUMS`).

## 1. Delivered pipeline, unmodified

| Command | Result |
|---|---|
| `python test_bounds.py` | `3.8997e-40` at the opening step (deg 0/2/3); close samples `9.2039e-33` (row 6) and `9.0997e-33` (Moth I); `h=0.03` rejected at the Moth I close sample |
| `python compare.py` | local solver vs supplied ring recurrence, `1.4e-119` radii |
| `python checks.py` | row-1 regression: `D = [[-37.524349272048, 3.502161216538], [3.502161216538, 0.080959328780]]`, `det = -15.30307931658…`, `2π`-scaled `det = -15.3723797745 ± 2.1e-11`; all refusal tests passed |
| `python review.py` | row 1 and row 6 linked rational data passed |
| `python catalogue.py 1` | `T = 6.325913982926211677589…`, distances `≤ 8.7e-34` |
| `python catalogue.py 6` | `T = 35.04308702166738922310231159759938`, distances `1.19e-44, 1.69e-44, 4.17e-33, 7.69e-33` |
| `python compare_tails.py` | bootstrap `9.0997e-33` (deg 1), `9.1011e-33` (deg 12), `None` (deg 14/25) |

## 2. Four-stage replay, both rows

```
python3 replay.py 6 --workers 8
  build 212.07 s · verify 11.49 s · check_events 0.60 s · finish 0.22 s · independent 47.75 s
  Four-stage run and separate existence check accepted.

python3 replay.py 1 --workers 8
  build 28.02 s · verify 1.80 s · check_events 0.25 s · finish 0.23 s · independent 6.72 s
  Four-stage run and separate existence check accepted.
```

Row 6 output of that replay (same endpoints as the delivered certificate):

```
period      [35.0430870216673892231023115975993789, 35.0430870216673892231023115975993874]
CF          < 1.167e-44       I - C DF(X) < 1.274e-21        K ratio < 1.167e-9
jet radii   linear 2.839e-22, quadratic 1.421e-14, cubic 4.428e-7
s           -0.27757720052872943916 ± 4.3e-21 , 1.08706253316245528999 ± 1.6e-21
alpha       0.272160427320195450097 , 0.158543465092658278983
sigma       (+1, -1)
nonres      0.0249752529467553707252003985740  at (-3,-1)
divisor     0.2813452672853790568421558855419
D           [[-1707.81135 ± 4.6e-6, -3246.03111 ± 7.2e-6],
             [-3246.03111 ± 7.7e-6, -1100.62921 ± 2.8e-6]]
symmetry    D12 - D21 ∈ ±7.70e-6
det D       [-8657050.9124133805629065843984490427785274798059794740770961,
             -8657050.8519673435251428398057824168019649798059794740770961]
syzygies    213213213213213213213213213213213213213213, no earlier labelled return
```

Row 1 output of that replay:

```
D           [[-37.524349272048 ± 4.2e-13, 3.502161216538 ± 6.3e-13],
             [ 3.502161216538 ± 6.3e-13, 0.080959328780 ± 2.1e-13]]
det D       [-15.303079316596702152155029698657896968…, -15.303079316582102970997428069724767734…]
2π scaled   [[-37.6092183732962, 3.510082080740], [3.510082080740, 0.081142435099]], det -15.3723797745 ± 2.1e-11
```

Bit-identical reproduction: after the replays, `plan1/6.json`, `jet1/6.json`, `events1/6.json`
and `torsion1/6.json` are byte-for-byte equal to the files inside the delivered archive
in the author's environment (Python 3.12.16). Only `run*.json` and
`independent*.json` differ, in their timing fields. In other environments the
numerical content is identical; only the recorded `python` version string in
`jet*`/`torsion*` may differ.

## 3. Separate existence and period verifier

```
python3 independent.py 6 2   → Independent existence and period check passed 6   (91.0 s)
python3 independent.py 1 2   → Independent existence and period check passed 1   (11.9 s)
```

`independent.py` imports no producer module; it uses its own 235-bit fixed-point interval
arithmetic, integer Taylor models and Gronwall estimates.

## 4. Stage 4 — independent twist verifier (`verify_twist.py`)

```
python3 verify_twist.py        → row 1: 37/37 PASS, 31 ms ; row 6: 32/32 PASS, 24 ms
python3 test_verify_twist.py   → 3 tests OK (conjugated exact twist, conjugated zero twist,
                                 clean-room run with corrupted reference files → exit 1)
```

Row 6, independently recomputed (two readouts: averaged-Hamiltonian Hessian, and
angular-drift projection with eight-point exact quadrature):

```
D           [[-1707.8113522294375 ± 2.6e-6, -3246.0311064116828 ± 4.3e-6],
             [-3246.0311064116828 ± 4.3e-6, -1100.6292112697970 ± 1.9e-6]]
det D       -8657050.8821903620 ± 0.0303   (Hamiltonian Hessian)
            -8657050.8821903616 ± 0.185    (angular drift)
delivered   [-8657050.9124, -8657050.8520]  → overlap, 0 excluded by both readouts
```

Row 1, independently recomputed and rescaled to period 2π:

```
D11 -37.609218373296183 ± 3.6e-13   D12 = D21 3.5100820807401292 ± 4.2e-13
D22  0.081142435099030448 ± 2.6e-13  det D -15.372379774513404 ± 1.3e-11
all inside the Kapela–Simó printed intervals stored in the verifier
```

The locally produced `twist_independent1.json` and `twist_independent6.json` are
byte-identical to the ones shipped by the author of the verifier, apart from `elapsed_ns`.

## 5. What this record does not establish

* Both twist implementations consume the same enclosed cubic return jet. Neither one
  proves that jet's provenance; that is the coverage of stage 2–3 of the pipeline and of
  `independent.py` for existence and period only.
* No peer review, no literature-completeness claim, no second independent authorship of
  the return-map computation.
* No statement about Lyapunov stability, about distance to the boundary of the KAM region,
  or about rows other than 1 and 6.
