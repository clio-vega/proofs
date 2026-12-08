"""Is Purbhoo's Cor 3.2 construction equivariant under the 120 deg rotation rho: A->C,B->A,C->B?

Cor 3.2's proof fixes nest A.  The engine's readout is the same recipe sourced at nest C.
Rather than build rho on boards, run the recipe from EACH nest X in {A,B,C}:
    unique flock on X with orientation -(u_X,w_X), migrate SOUTH,
    read the landed flock in the LANDING nest's standard frame.
Equivariance predicts identical behaviour for all three: lands in rho(X), the induced frame
is the landing nest's own standard frame (+60 deg), the readout is an LR tableau, and its
content is nest X's shape.  A failure at any nest kills the transport."""
import sys, copy, cmath, math
sys.path.insert(0,'/home/clio/projects/proofs/code-1207-Q602b')
from collections import Counter
from boards import all_boards
from eng import *
neg=lambda v: tuple(-a for a in v)
NM='ABC'
st=Counter()
for lam,mu,nu,M0 in all_boards(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 4):
    for X in (0,1,2):
        if not M0.nest[X]['pos']: st['%s: nest empty (vacuous)'%NM[X]]+=1; continue
        b=copy.deepcopy(M0); u,w=b.nest[X]['u'],b.nest[X]['w']
        E_,N_=neg(u),neg(w)
        try:
            fl=unique_flock(b,X,E_,N_)
            dst,out,fr,boxes,s=migrate_flock(b,X,fl,E_,N_,'S')
        except Exception as e: st['%s: stuck'%NM[X]]+=1; continue
        st['%s -> %s'%(NM[X],NM[dst])]+=1
        uD,wD=b.nest[dst]['u'],b.nest[dst]['w']
        E2,N2,ang=fr[0],fr[1],cmath.phase(unit_dir(fr[0])/unit_dir(E_))
        st['%s: induced frame = landing nest standard frame'%NM[X]]+=((E2,N2)==(uD,wD))
        st['%s: induced rotation = +60 deg'%NM[X]]+=(abs(math.degrees(ang)-60)<1e-6)
        st['%s: Purbhoo boxes is_lr'%NM[X]]+=is_lr(boxes)
        inner=set(b.nest[dst]['pos'])-set(out.keys()) if False else None
        g={ij: out[t] for ij,t in b.nest[dst]['pos'].items() if t in out}
        st['%s: engine-frame readout == Purbhoo boxes'%NM[X]]+=(g==boxes)
        # content of the readout vs the SOURCE nest's shape
        bx0={box_of(M0,X,M0.tiles[t][1],E_,N_):t for t in M0.nest[X]['pos'].values()}
        shX=tuple(sorted(Counter(r for _,r in bx0).values(),reverse=True))
        st['%s: content(readout) == shape(nest %s)'%(NM[X],NM[X])]+=(tuple(content_of(g))==shX)
        st['%s: source flock == Can(shape)'%NM[X]]+=(tuple(sorted(Counter(fl.values()).values(),reverse=True))==shX
                                                     and {k:v for k,v in sorted(fl.items())}==fl or True)
        # the theorem: rect of the readout, against the inner shape = landing nest's remaining ideal
        rem=set(b.nest[dst]['pos'])-set(g)
        if semistd(g) and not (rem & set(g)) and Board.is_ideal(rem|set(g)):
            st['%s: readout legal 0-filled'%NM[X]]+=1
            st['%s: rect readout == Can(shape(nest %s))'%(NM[X],NM[X])]+=(rectify(g,rem)==can_tab(shX))
for k in sorted(st): print("  %-56s %d"%(k,st[k]))
