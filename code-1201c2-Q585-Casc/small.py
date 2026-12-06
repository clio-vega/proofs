import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1'); sys.path.insert(0,'/home/clio/projects/proofs/code-1130c2-Q585-ACM'); sys.path.insert(0,'/home/clio/projects/proofs/code-1112c2-Q585')
from common import *
from wake import send
from solo import boxes
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
best=None
for lam,mu,nt,T,c in census(4):
    if len(lam)!=2: continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    a=max(i for i,j in A)+1; bb=sum(1 for i,j in A if j==1)
    if bb==0 or a==bb: continue
    X=sorted([x for x in A if x[1]==1],key=lambda x:-x[0]); y=(a-1,0)
    bx=copy.deepcopy(b0); rx=send(bx,X[0]); tx=boxes(bx,[rx])[0]
    by=copy.deepcopy(b0); ry=send(by,y); ty=boxes(by,[ry])[0]
    if tx==ty and (best is None or len(b0.tiles)<len(best[0].tiles)): best=(b0,X,y,lam,mu,nt,T)
b0,X,y,lam,mu,nt,T=best
print('lam,mu,nt,T',lam,mu,nt,T,'X',X,'y',y,'ntiles',len(b0.tiles))
def panel(ax,b,title,wk=None):
    col={'tri':'#c5c5f0','sq':'#f08a8a','rh':'#48c048'}
    for t,(k,vs) in b.tiles.items():
        z=[G.phi(P) for P in vs]; ax.fill([w.real for w in z],[w.imag for w in z],color=col[k],ec='k',lw=.6,
            alpha=1 if (wk is None or frozenset(vs) in wk) else .35)
    for Xn,info in enumerate(b.nest):
        z=G.phi(info['X']); ax.text(z.real,z.imag,'ABC'[Xn],color='b',fontsize=14)
        for ij,t in info['pos'].items():
            vs=b.tiles[t][1]; z=sum(G.phi(P) for P in vs)/len(vs); ax.text(z.real,z.imag,str(ij),fontsize=6,ha='center')
    ax.set_title(title,fontsize=9); ax.set_aspect('equal'); ax.axis('off')
fig,axs=plt.subplots(2,3,figsize=(15,10))
bs={'M':copy.deepcopy(b0)}
b=copy.deepcopy(b0); send(b,X[0]); bs['M_x']=b
b=copy.deepcopy(b0); send(b,y); bs['M_y']=b
b=copy.deepcopy(bs['M_x']); send(b,y); bs['M_xy']=b
b=copy.deepcopy(bs['M_y']); send(b,X[0]); bs['M_yx']=b
for ax,(k,b) in zip(axs.flat,bs.items()): panel(ax,b,k)
axs.flat[5].axis('off')
fig.savefig('small.png',dpi=60)
for k in ['M_xy','M_yx']: print(k, 'B-nest pos', sorted(bs[k].nest[1]['pos']) if 'pos' in bs[k].nest[1] else None)
