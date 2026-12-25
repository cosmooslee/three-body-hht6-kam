#!/usr/bin/env python3
"""Stage the v1.7.0 Zenodo upload folder (flat names, same rule as v1.6.0):
orbits/<tag>/<file> -> <tag>__<file>, scripts/<f> -> scripts__<f>, root files
unchanged.  Reads SHA256SUMS.txt as the authoritative file list, adds
SHA256SUMS.txt itself and ZENODO_FILE_MAP_v1.7.0.tsv, and writes the map
(uploaded_name, package_path, sha256, md5, size_bytes)."""
import hashlib
import shutil
from pathlib import Path

ROOT = Path('/workspace/three-body-kam/spatial_3d_disjoint_v17')
OUT = Path('/workspace/downloads/zenodo_v170_upload')


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def md5(p):
    return hashlib.md5(p.read_bytes()).hexdigest()


def flat(rel):
    parts = rel.split('/')
    if len(parts) == 1:
        return rel
    if parts[0] == 'orbits' and len(parts) == 3:
        return f'{parts[1]}__{parts[2]}'
    return '__'.join(parts)


if OUT.exists():
    shutil.rmtree(OUT)
OUT.mkdir(parents=True)

rels = []
for line in (ROOT / 'SHA256SUMS.txt').read_text().splitlines():
    if not line.strip():
        continue
    rel = line.split('  ', 1)[1]
    if rel.startswith('./'):
        rel = rel[2:]
    rels.append(rel)
# add SHA256SUMS.txt itself
rels.append('SHA256SUMS.txt')

rows = []
for rel in rels:
    src = ROOT / rel
    if not src.exists():
        raise SystemExit('missing ' + rel)
    name = flat(rel)
    dst = OUT / name
    shutil.copyfile(src, dst)
    rows.append((name, './' + rel, sha(src), md5(src), src.stat().st_size))

map_path = OUT / 'ZENODO_FILE_MAP_v1.7.0.tsv'
lines = ['uploaded_name\tpackage_path\tsha256\tmd5\tsize_bytes']
lines += [f'{u}\t{p}\t{s}\t{m}\t{n}' for u, p, s, m, n in rows]
lines.append(f'ZENODO_FILE_MAP_v1.7.0.tsv\t./ZENODO_FILE_MAP_v1.7.0.tsv\t{sha(map_path) if map_path.exists() else ""}\t\t')
map_path.write_text('\n'.join(lines[:-1]) + '\n', encoding='utf-8')
print('staged', len(rows), 'files (+ map) in', OUT)
print('map md5', md5(map_path))
