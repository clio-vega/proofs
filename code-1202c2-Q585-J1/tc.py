"""PROVE 12-02 c2: the commutation-chain premises of [J_A^1]. ARR, INV, TC (see PREDICTION.md)."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM')
from common import *
from wake import send, tiling
from helpers import syts, fslide, corners, semistd
from collections import Counter

def readout_board(board):
    b=copy.deepcopy(board); u,w=b.nest[2]['u'],b.nest[2]['w']
    E_=tuple(-a for a in u); N_=tuple(-a for a in w)
    fl=unique_flock(b,2,E_,N_)
    before=set(b.nest[0]['pos'])
    # arrival order: patch journey to record
    arr=[]; orig=b.journey
    def jr(t,src,d,**kw):
        r=orig(t,src,d,**kw); 
        if r[1]==0: arr.append(r[2])
        return r
    b.journey=jr
    dst,out,fr_,boxes,s_=migrate_flock(b,2,fl,E_,N_,'S'); del b.journey
    g={ij:out[t] for ij,t in b.nest[0]['pos'].items() if t in out}
    return b,g,arr

def std_order(g):  # increasing standard order: value, then i increasing
    return sorted(g,key=lambda c:(g[c],c[0]))

def sendC(b,ij):
    info=b.nest[0]; t=info['pos'].pop(ij); R,X,ij2,s=b.journey(t,0,unit_dir(info['u'])); return X,ij2
def sendB(b,ij):
    info=b.nest[0]; t=info['pos'].pop(ij); R,X,ij2,s=b.journey(t,0,unit_dir(info['w'])); return X,ij2

if __name__=='__main__':
    st=Counter(); N=int(sys.argv[1]); mn=int(sys.argv[2]) if len(sys.argv)>2 else 1
    for lam,mu,nt,T0,cc in census(N,mn):
        if len(lam)!=2: continue
        b0=mosaic_of(T0,nt); A=sorted(b0.nest[0]['pos'])
        a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
        if bb==0 or a==bb: continue
        X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0])
        for lv in range(1,bb+1):
            Mi=copy.deepcopy(b0)
            for x in X[:lv-1]: send(Mi,x)
            for P in syts(set(Mi.nest[0]['pos'])):
                order=sorted(P,key=lambda c:-P[c]); M=copy.deepcopy(Mi)
                for c in order:
                    Mg,g,arr=readout_board(M)
                    st['n']+=1
                    st['ARR arrival = increasing std order']+= arr==std_order(g)
                    Minv=copy.deepcopy(Mg)
                    for d in reversed(std_order(g)): sendC(Minv,d)
                    st['INV reverse C-sends recover M']+= tiling(Minv)==tiling(M)
                    pred,e=fslide(g,c)
                    Mc=copy.deepcopy(M); lc=sendB(Mc,c)
                    Mcg,g2,_=readout_board(Mc)
                    Mge=copy.deepcopy(Mg); le=sendB(Mge,e)
                    st['TC tiling(M_c^g)==tiling(send_B(e) M^g)']+= tiling(Mcg)==tiling(Mge)
                    st['TC B-landing(c,M)==B-landing(e,M^g)']+= lc==le
                    st['J1 again']+= g2==pred
                    send(M,c)
    for k in sorted(st): print(k,st[k])
