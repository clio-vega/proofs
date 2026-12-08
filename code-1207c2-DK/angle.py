"""The frame identification as GEOMETRY, not as a tally: what angle does induced() return,
and is (u_A,w_A) forced?"""
import sys, copy, cmath, math
sys.path.insert(0,'/home/clio/projects/proofs/code-1207-Q602b')
from collections import Counter
from boards import all_boards
from eng import *
neg=lambda v: tuple(-a for a in v)
st=Counter()
for lam,mu,nu,M0 in all_boards(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 4):
    uC,wC=M0.nest[2]['u'],M0.nest[2]['w']; uA,wA=M0.nest[0]['u'],M0.nest[0]['w']
    deg=lambda z: round(math.degrees(cmath.phase(z)),6)
    # standard frames of the three nests, as angles
    st['angle(u_A)=%g'%deg(unit_dir(uA))]+=1
    st['angle(u_C)->angle(u_A) = %g'%deg(unit_dir(uA)/unit_dir(uC))]+=1
    st['angle(w_C)->angle(w_A) = %g'%deg(unit_dir(wA)/unit_dir(wC))]+=1
    E_,N_=neg(uC),neg(wC)
    st['-(u_C,w_C) -> (u_A,w_A): E by %g, N by %g'%(deg(unit_dir(uA)/unit_dir(E_)),deg(unit_dir(wA)/unit_dir(N_)))]+=1
    # what induced() actually picks, and the angle it reports
    b=copy.deepcopy(M0)
    try:
        fl=unique_flock(b,2,E_,N_); dst,out,fr,boxes,s=migrate_flock(b,2,fl,E_,N_,'S')
    except Exception as e:
        st['stuck']+=1; continue
    E2,N2,ang=induced(b,dst,E_,N_)
    st['induced at nest %s, rotation %g deg, = (u_A,w_A): %s'%('ABC'[dst],round(math.degrees(ang),6),(E2,N2)==(uA,wA))]+=1
    # and are the four candidates all distinct, i.e. is the pick unique?
    cands=[(uA,wA),(neg(uA),neg(wA)),(wA,uA),(neg(wA),neg(uA))]
    inwin=[c for c in cands if abs(cmath.phase(unit_dir(c[0])/unit_dir(E_))-cmath.phase(unit_dir(c[1])/unit_dir(N_)))<1e-9
           and abs(cmath.phase(unit_dir(c[0])/unit_dir(E_)))<=math.pi/3+1e-9]
    st['candidates in the <=60 window: %d'%len(inwin)]+=1
for k in sorted(st): print("  %-62s %d"%(k,st[k]))
