"""Smallest crossing: alpha=(2,1), lam=mu=(2,1), nu=(3,2,1). Trace x then y vs y then x: wakes, shared tiles, landing boxes."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1130-Q585-K1')
from common import *
from crys import word_cells
from wake import send
def boxes(b, Rs):
    info=b.nest[0]; E2,N2,ang=induced(b,1,info['u'],info['w'])
    return [box_of(b,1,b.tiles[R][1],E2,N2) for R in Rs]
def cen(vs):
    G=__import__('migrate').Board  # unused
    return vs
for lam,mu,nt,T,c in census(4):
    if not (lam==(2,1) and mu==(2,1) and nt==trim((3,2,1))): continue
    b0=mosaic_of(T,nt); A=sorted(b0.nest[0]['pos'])
    x=(0,1); y=(1,0); w=(0,0)
    wx=set(); wy=set()
    bx=copy.deepcopy(b0); rx=send(bx,x,wx)
    by=copy.deepcopy(b0); ry=send(by,y,wy)
    L1,_=peel(b0,[x,y,w]); L2,_=peel(b0,[y,x,w])
    Tt={L1[0]:2,L1[1]:1,L1[2]:1}; wc=word_cells(Tt)
    print('T reading word', [Tt[p] for p in wc], 'cells', wc)
    print(' run x y w lands', L1, ' run y x w lands', L2)
    print(' |wake x|',len(wx),' |wake y|',len(wy),' shared',len(wx&wy))
    print(' solo x lands',boxes(bx,[rx]),' solo y lands',boxes(by,[ry]))
