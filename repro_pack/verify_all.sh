#!/usr/bin/env bash
# =============================================================================
#  CosmoSpace — spatial (3D) three-body KAM certificates v1.6.0
#  ONE-COMMAND REPRODUCTION CHECK  (Zenodo DOI 10.5281/zenodo.25607159)
#
#  Usage:
#     bash verify_all.sh                 # default: 4 layers, ~1-2 min on a laptop
#     bash verify_all.sh --spectra all   # also Floquet spectra of all three orbits (~2x)
#     bash verify_all.sh --spectra none  # skip the Floquet spectrum (layer 3 base only)
#     PYTHON=/path/to/venv/bin/python bash verify_all.sh
#
#  Exit code 0 iff every check passed.  Any single failed check -> non-zero exit.
# =============================================================================
set -u

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$HERE"
PY="${PYTHON:-python3}"
mkdir -p results
rm -f results/*.json results/sha256_check.txt results/sha256_rc.txt
T0=$(date +%s)

echo "=============================================================================="
echo " CosmoSpace v1.6.0 — one-command reproduction check"
echo " Zenodo DOI 10.5281/zenodo.25607159 | cosmooslee/three-body-hht6-kam"
echo " Python: $("$PY" --version 2>&1)"
"$PY" - <<'EOF' || { echo "MISSING python-flint / mpmath — run:  pip install -r requirements.txt"; exit 2; }
import flint, mpmath
print(" python-flint %s (FLINT %s), mpmath %s" % (flint.__version__, flint.__FLINT_VERSION__, mpmath.__version__))
EOF
echo "=============================================================================="

# ---------------------------------------------------------------- Layer 1a: pack SHA-256
sha256sum -c SHA256SUMS > results/sha256_check.txt 2>&1
echo $? > results/sha256_rc.txt

# ---------------------------------------------------------------- Layer 1b: Zenodo mirror
"$PY" verify/verify_mirror.py --out results/layer1_mirror.json || true

# ---------------------------------------------------------------- Layer 2: certificate audit
"$PY" verify/verify_certificates.py --out results/layer2.json || true

# ---------------------------------------------------------------- Layer 3: independent integration
"$PY" verify/verify_integrate.py --out results/layer3.json "$@" || true

# ---------------------------------------------------------------- summary table + exit code
ELAPSED=$(( $(date +%s) - T0 ))
"$PY" verify/summarize.py --results-dir results --elapsed "$ELAPSED"
exit $?
