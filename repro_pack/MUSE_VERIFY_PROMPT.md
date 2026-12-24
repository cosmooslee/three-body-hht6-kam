# Paste-prompt for a clean external Linux VM (Meta Muse or any fresh box) — ~10 lines

You are on a clean Linux machine with internet access. Execute exactly these steps, do not modify any repository file, and report raw terminal output with exact numbers:

1. `git clone --depth 1 https://github.com/cosmooslee/three-body-hht6-kam.git kam && cd kam/repro_pack`
2. Docker route: `docker build -t kam-repro . && docker run --rm kam-repro | tee run.log; echo EXIT=${PIPESTATUS[0]}`
   (if Docker is not available: `python3 -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt && bash verify_all.sh | tee run.log; echo EXIT=$?`)
3. Wait ~1–2 minutes (single process, no parallelism). Expected: a summary block ending in `OVERALL: PASS` and `EXIT=0`.
4. Report: the Python / python-flint / mpmath versions at the top, the full summary table, the `OVERALL` line, `EXIT`, and the wall time.
5. Negative control (venv route, same machine): `cp data/zenodo_v160/o6_m17__refined.json /tmp/ref.bak && python3 -c "p='data/zenodo_v160/o6_m17__refined.json';b=bytearray(open(p,'rb').read());b[10]^=1;open(p,'wb').write(b)" && bash verify_all.sh | tail -12; echo EXIT_TAMPER=$?` — it must print `FAIL` and `EXIT_TAMPER` must be non-zero. Then restore: `cp /tmp/ref.bak data/zenodo_v160/o6_m17__refined.json`.
6. Optional online check: `python3 verify/verify_zenodo_online.py` — compares the 64 mirrored files with the live Zenodo API record `25607159` (md5 + size).
7. Optional deeper spectrum: `bash verify_all.sh --spectra all` (Floquet spectra of all three orbits, ~2 min).
8. Report anything that is not `PASS` verbatim (file names, check names, numbers). Do not summarise away numbers and do not claim anything beyond the command output.
