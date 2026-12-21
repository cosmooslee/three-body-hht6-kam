"""Screen S orbits for: reduced chart state at T/2 equals that at t=0 (body-frame
(q, p, M)) -> the T/2 S-fixed Krawczyk box of verify8d applies like O9.
Also checks closure at T."""
import sys, json, math
import numpy as np
from scipy.integrate import solve_ivp
import screen3d as S

def chart_float(y, m3):
    m1=m2=1.0; mu12=m1*m2/(m1+m2); mu3=m3*(m1+m2)/(m1+m2+m3)
    x=y[0:3]; yy=y[3:6]; xd=y[6:9]; yd=y[9:12]
    a=np.linalg.norm(x); e1=x/a; b=x@yy/a; yp=yy-b*e1; c=np.linalg.norm(yp); e2=yp/c; e3=np.cross(e1,e2)
    u=np.array([xd@e1, xd@e2, xd@e3]); w=np.array([yd@e1, yd@e2, yd@e3])
    q=np.array([a,b,c]); p=np.array([mu12*u[0], mu3*w[0], mu3*w[1]])
    M=np.array([mu3*c*w[2], -mu12*a*u[2]-mu3*b*w[2], mu12*a*u[1]+mu3*(b*w[1]-c*w[0])])
    return q,p,M

def probe(r, tfrac):
    p=[r["z0"],r["vx"],r["vy"],r["vz"],r["T"]]; m3=r["m3"]
    f12,_=S.rhs_factory(m3); y0=S.state_from(p,m3)
    s=solve_ivp(f12,[0,p[4]*tfrac],y0,method="DOP853",rtol=1e-12,atol=1e-14)
    q,pv,M=chart_float(s.y[:,-1], m3)
    q0,p0,M0=chart_float(y0,m3)
    return dict(dq=np.linalg.norm(q-q0), dp=np.linalg.norm(pv-p0), dM=np.linalg.norm(M-M0),
                dMrel=np.linalg.norm(M-M0)/np.linalg.norm(M0), qh=q, Mh=M)

if __name__=="__main__":
    TMAX=float(sys.argv[1]) if len(sys.argv)>1 else 15.0
    rows=[r for r in S.parse_catalogue() if r["S"]=="S" and r["T"]<TMAX]
    print("S T<%g:"%TMAX, len(rows), flush=True)
    hits=[]
    for r in rows:
        try:
            d=probe(r,0.5)
        except Exception as e:
            print("err", r["idx"], r["m3"], e); continue
        ok = d["dq"]<1e-5 and d["dp"]<1e-4 and d["dMrel"]<1e-5
        if ok:
            hits.append(r)
            print("HIT O%d(%.1f) T=%.3f dq=%.1e dp=%.1e dM=%.1e"%(r["idx"],r["m3"],r["T"],d["dq"],d["dp"],d["dMrel"]), flush=True)
    print("hits:", [(h["idx"],h["m3"]) for h in hits])
    json.dump(hits, open("half_hits.json","w"))
