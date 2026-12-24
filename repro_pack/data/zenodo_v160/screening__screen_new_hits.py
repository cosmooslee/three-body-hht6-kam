import sys, os, json, time
from multiprocessing import Pool
sys.path.insert(0, '/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine')
import screen_ext_full as SEF

IN = sys.argv[1]
OUT = sys.argv[2]
NW = int(sys.argv[3]) if len(sys.argv)>3 else 4

if __name__ == '__main__':
    rows = json.load(open(IN))
    hits = [r for r in rows if r.get('half_ok')]
    print('hits', len(hits), flush=True)
    res=[]; t0=time.time()
    with Pool(NW) as p:
        for d in p.imap_unordered(SEF.job, hits, 1):
            res.append(d)
            print('O%d(%.1f) T=%.3f ell=%s gap=%s rmin=%.4f cmin=%s bdot=%.2f' % (
                d['idx'],d['m3'],d['T'],d.get('elliptic'),
                ('%.5f'%d['gap_angle']) if 'gap_angle' in d else 'NA',
                d.get('rmin',-1), ('%.3f'%d['cmin']) if 'cmin' in d else 'NA', d.get('bdot',0)), flush=True)
    res.sort(key=lambda d:(d['T'],d['m3']))
    json.dump(res, open(OUT,'w'), indent=1)
    print('DONE', len(res), 'in %.1fs'%(time.time()-t0), OUT)
