import sys, os, json, time, re
from multiprocessing import Pool
sys.path.insert(0, '/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine')
import screen3d as S, screen_half as SH

TLO = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0
THI = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
OUT = sys.argv[3] if len(sys.argv) > 3 else '/workspace/three-body-kam/spatial_3d_disjoint_v16/screening/half_probe_40_100.json'
NW = int(sys.argv[4]) if len(sys.argv) > 4 else 4

def job(r):
    t0=time.time()
    try:
        d = SH.probe(r, 0.5)
        ok = d['dq']<1e-5 and d['dp']<1e-4 and d['dMrel']<1e-5
        out = dict(r)
        out.update(dq=float(d['dq']), dp=float(d['dp']), dMrel=float(d['dMrel']), half_ok=bool(ok), seconds=time.time()-t0)
        return out
    except Exception as e:
        out=dict(r); out.update(error=str(e), half_ok=False, seconds=time.time()-t0); return out

if __name__ == '__main__':
    rows=[r for r in S.parse_catalogue() if r['S']=='S' and r['m3']!=1.0 and TLO <= r['T'] < THI]
    print('rows', len(rows), flush=True)
    res=[]
    t0=time.time()
    with Pool(NW) as p:
        for i,d in enumerate(p.imap_unordered(job, rows, 1)):
            res.append(d)
            if d.get('half_ok'):
                print('HIT O%d(%.1f) T=%.3f dq=%.1e dp=%.1e dM=%.1e' % (d['idx'],d['m3'],d['T'],d['dq'],d['dp'],d['dMrel']), flush=True)
            if (i+1)%25==0:
                print('progress', i+1, '/', len(rows), 'elapsed %.1fs'%(time.time()-t0), flush=True)
    res.sort(key=lambda d:(d['m3'], d['T'], d['idx']))
    json.dump(res, open(OUT,'w'), indent=1)
    print('DONE hits', sum(1 for d in res if d.get('half_ok')), 'elapsed %.1fs'%(time.time()-t0), '->', OUT, flush=True)
