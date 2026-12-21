import sys, json
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_c_engine")
sys.path.insert(0, "/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot")
from flint import arb, ctx, fmpq
import frame8d, valid8d as V8, fast8d as F8, chart8d as C8
plan = json.load(open("/workspace/three-body-kam/expansion_3d_unequal/three_d_pilot/plan8d.json"))
ctx.prec = plan["bits"]; fr = frame8d.load_frame(plan["bits"])["fr"]
p=[arb(fmpq(q)) for q in plan["steps"][0][0]]
Y0 = C8.init_ext(p, fr)
a,b,c,pa,pb,pc,z,ph,wa,wc,wI,g13,g23,r,wr,sn,cs = Y0
m = fr.m; mu12, mu3, c13, c23 = m.mu12, m.mu3, m.c13, m.c23
f1,f2,f3 = fr.f1, fr.f2, fr.f3
M = [r*(cs*f1[i]+sn*f2[i])+z*f3[i] for i in range(3)]
M0,M1,M2 = M
I33 = mu12*a*a + mu3*(b*b+c*c)
u1 = ((mu12*a*a+mu3*b*b)*M0 + mu3*b*c*M1)*wa*wa*wc*wc/(mu12*mu3)
u2 = (b*M0+c*M1)*wa*wa*wc/(mu12)
u3 = M2*wI
pi1=pa; pi2=pb-(-mu3*c)*u3; pi3=pc-(mu3*b)*u3
qd1=pi1/mu12
qd2=((I33-mu3*b*b)*pi2 - mu3*b*c*pi3)*wa*wa/(mu3*mu12)
qd3=(-mu3*b*c*pi2 + (I33-mu3*c*c)*pi3)*wa*wa/(mu3*mu12)
K1=wa*wa*wc*wc/(mu12*mu3)
N1=(mu12*a*a+mu3*b*b)*M0+mu3*b*c*M1
du1_da=2*mu12*a*M0*K1 + N1*(-2*K1*wa)
du1_db=(2*mu3*b*M0+mu3*c*M1)*K1
du1_dc=(mu3*b*M1)*K1 + N1*(-2*K1*wc)
K2=wa*wa*wc/mu12
N2=b*M0+c*M1
du2_da=N2*(-2*K2*wa)
du2_db=M0*K2
du2_dc=M1*K2+N2*(-K2*wc)
du3_da=M2*(-wI*wI)*(2*mu12*a)
du3_db=M2*(-wI*wI)*(2*mu3*b)
du3_dc=M2*(-wI*wI)*(2*mu3*c)
gH1=[(M0*du1_da+M1*du2_da+M2*du3_da)/2,(M0*du1_db+M1*du2_db+M2*du3_db)/2,(M0*du1_dc+M1*du2_dc+M2*du3_dc)/2]
C2=mu12*a*a+mu3*c*c; C3=mu12*a*a+mu3*b*b
A2=C2*wa*wa/(mu3*mu12); A3=C3*wa*wa/(mu3*mu12)
A23=-2*b*c*wa*wa/mu12
dA2=[(2*mu12*a*wa*wa-2*C2*wa*wa*wa)/(mu3*mu12), 0*a, 2*mu3*c*wa*wa/(mu3*mu12)]
dA3=[(2*mu12*a*wa*wa-2*C3*wa*wa*wa)/(mu3*mu12), 2*mu3*b*wa*wa/(mu3*mu12), 0*a]
dA23=[4*b*c*wa*wa*wa/mu12, -2*c*wa*wa/mu12, -2*b*wa*wa/mu12]
dpi2=[mu3*c*du3_da, mu3*c*du3_db, u3*mu3+mu3*c*du3_dc]
dpi3=[-mu3*b*du3_da, -u3*mu3-mu3*b*du3_db, -mu3*b*du3_dc]
dH2=[]
for k in range(3):
    val=(dA2[k]*pi2*pi2 + 2*A2*pi2*dpi2[k] + dA3[k]*pi3*pi3 + 2*A3*pi3*dpi3[k]
         + dA23[k]*pi2*pi3 + A23*dpi2[k]*pi3 + A23*pi2*dpi3[k])/2
    dH2.append(val)
g13_3=g13*g13*g13; g23_3=g23*g23*g23
m1m2=m.m1*m.m2; m1m3=m.m1*m.m3; m2m3=m.m2*m.m3
dU_da=-m1m2*wa*wa - m1m3*c13*(c13*a-b)*g13_3 - m2m3*c23*(c23*a+b)*g23_3
dU_db=m1m3*(c13*a-b)*g13_3 - m2m3*(c23*a+b)*g23_3
dU_dc=-c*(m1m3*g13_3+m2m3*g23_3)
pd=[-gH1[k]-dH2[k]+[dU_da,dU_db,dU_dc][k] for k in range(3)]
b_c = F8.series_ext(p, fr, 3)
for nm,v,cv in [("pd1",pd[0],b_c[3][1]),("pd2",pd[1],b_c[4][1]),("pd3",pd[2],b_c[5][1])]:
    print(nm, "py rad=%.3e C rad=%.3e  mid=%.3e/%.3e" % (float(v.rad()), float(cv.rad()), float(v.mid()), float(cv.mid())))
for nm,v in [("M0",M0),("M1",M1),("M2",M2),("u1",u1),("u3",u3),("pi2",pi2),("qd2",qd2),("K1",K1),("K2",K2),("N1",N1),("du1_db",du1_db),("du2_db",du2_db),("du3_db",du3_db),("gH1_b",gH1[1]),("dH2_1",dH2[1]),("dU_db",dU_db),("A2",A2),("A3",A3),("A23",A23),("dA2_da",dA2[0]),("dpi2_1",dpi2[1]),("dpi3_1",dpi3[1]),("g13_3",g13_3),("wa",wa),("cs",cs),("r",r)]:
    print("  %-8s rad=%.3e mid=%.3e" % (nm, float(v.rad()), float(v.mid())))
