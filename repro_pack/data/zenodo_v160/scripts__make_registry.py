import json, sys
from pathlib import Path
ROOT=Path('/workspace/three-body-kam/spatial_3d_disjoint_v16')
cands=json.load(open(ROOT/'candidate_list_disjoint.json'))['candidates']
reg={}
for c in cands:
    reg[c['tag']]=dict(idx=c['idx'], m3=str(c['m3']), T=c['T'], printed=c['printed'],
                       f3_raw=c['f3_raw'], cmin=c['cmin'], gap=c['gap'], rmin=c['rmin'], alphas=c['alphas'])
out=Path(sys.argv[1])
out.write_text(json.dumps(reg, indent=1))
print('wrote', out, len(reg))
