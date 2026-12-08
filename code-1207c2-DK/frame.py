"""Which Table-1 variant is the engine's readout?  Derive the induced orientation at the
landing nest instead of matching outcomes against the four rows.

Purbhoo Cor 3.2 (purbhoo.txt l.624-633) identifies the MIGRATED FLOCK F' with an
LR-tableau -- and migrate_flock already returns that identification as `boxes`, computed in
the INDUCED frame (E2,N2) = induced(board,dst,E,N).  The engine's readout g_of instead
indexes by the engine's standard nest-A frame (u_A,w_A).  So the two agree iff
(E2,N2) == (u_A,w_A).  That is a derivation, not a case check."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1207-Q602b')
from collections import Counter
from boards import all_boards
from eng import *

st=Counter(); witness={}
for lam,mu,nu,M0 in all_boards(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 4):
    nestA=set(M0.nest[0]['pos'])
    for sgn in (1,-1):
        for dirn in 'NESW':
            b=copy.deepcopy(M0); u,w=b.nest[2]['u'],b.nest[2]['w']
            E_=tuple(sgn*a for a in u); N_=tuple(sgn*a for a in w)
            try:
                fl=unique_flock(b,2,E_,N_)
                dst,out,fr,boxes,s=migrate_flock(b,2,fl,E_,N_,dirn)
            except Exception: st['(%+d,%s) stuck'%(sgn,dirn)]+=1; continue
            if dst!=0: st['(%+d,%s) lands in %s'%(sgn,dirn,'ABC'[dst])]+=1; continue
            key='(%+d,%s)'%(sgn,dirn)
            st[key+' lands in A']+=1
            uA,wA=b.nest[0]['u'],b.nest[0]['w']
            E2,N2=fr
            neg=lambda v: tuple(-a for a in v)
            名={(uA,wA):'(u_A,w_A) IDENTITY',(neg(uA),neg(wA)):'-(u_A,w_A)',
               (wA,uA):'(w_A,u_A) TRANSPOSED',(neg(wA),neg(uA)):'-(w_A,u_A)'}
            st[key+' induced frame = '+名.get((E2,N2),'other')]+=1
            # Purbhoo's own identification of F' :
            st[key+' boxes is_lr (Purbhoo Cor 3.2)']+=is_lr(boxes)
            # the engine's readout, in the engine's frame:
            g={ij: out[t] for ij,t in b.nest[0]['pos'].items() if t in out}
            if not g: continue
            same = (g==boxes)
            st[key+' g == boxes']+=same
            ok=semistd(g) and (not nestA&set(g)) and Board.is_ideal(nestA|set(g))
            st[key+' g legal']+=ok
            if ok: st[key+' rect g = Can(content)']+=(rectify(g,nestA)==can_tab(tuple(content_of(g))))
            st[key+' content(g) == shape(nest C)']+= (tuple(content_of(g))==tuple(sorted(Counter(r for _,r in {box_of(M0,2,M0.tiles[t][1],*[tuple(-a for a in v) for v in (M0.nest[2]['u'],M0.nest[2]['w'])]):t for t in M0.nest[2]['pos'].values()}).values(),reverse=True)))
for k in sorted(st): print("  %-52s %d"%(k,st[k]))
