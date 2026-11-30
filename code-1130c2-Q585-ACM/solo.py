import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from wake import send
from collections import Counter
def boxes(b, Rs):
    info=b.nest[0]; E2,N2,ang=induced(b,1,info['u'],info['w'])
    return [box_of(b,1,b.tiles[R][1],E2,N2) for R in Rs]
st=Counter()
if __name__=="__main__":
    N=int(sys.argv[1]); MN=int(sys.argv[2]) if len(sys.argv)>2 else 1
    for lam,mu,nt,T,c in census(N,MN):
        if len(lam)!=2: continue
        b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
        a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
        if bb==0 or a==bb: continue
        X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
        for i in range(1,bb+1):
            Mi=copy.deepcopy(b0)
            for x in X[:i-1]: send(Mi,x)
            wx=set(); wy=set()
            bx=copy.deepcopy(Mi); rx=send(bx,X[i-1],wx); tx=boxes(bx,[rx])[0]
            by=copy.deepcopy(Mi); ry=send(by,y,wy); ty=boxes(by,[ry])[0]
            inter=bool(wx&wy); same=tx==ty
            st['n']+=1; st['intersect']+=inter; st['same solo target']+=same
            st['SC']+= inter==same
            if same:
                b1=copy.deepcopy(Mi); r1=send(b1,X[i-1]); r2=send(b1,y); P1=boxes(b1,[r1,r2])
                b2=copy.deepcopy(Mi); s1=send(b2,y); s2=send(b2,X[i-1]); P2=boxes(b2,[s1,s2])
                st['SC2 first-sent wins (both orders)']+= P1[0]==tx and P2[0]==ty
    print(dict(st))
