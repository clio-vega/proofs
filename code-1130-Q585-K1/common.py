"""K1 session 2026-11-30. Shared: build the mosaic P = kappa^{-1}(T) exactly as test_big.py, and migrate nest A in an
arbitrary peeling order (same physical direction N_A as both R_A(+,N) and R_A(-,S))."""
import sys, copy
sys.path.insert(0,'/home/clio/projects/proofs/code-1112c2-Q585'); sys.path.insert(0,'/home/clio/projects/proofs/code-1113-Q585-H1')
from readouts import *
from test_K import hw, revrot
from compare import beta_cm, trim
from commutor import LR, parts

def mosaic_of(T, nt):
    k0=max(nt[0],1)+1; k1=len(nt)+1
    b=canonical(nt,k0,k1); B=b.nest[1]; EB,NB=B['u'],B['w']
    F={B['pos'][(c,r)]:v for (c,r),v in T.items()}
    migrate_flock(b,1,F,EB,NB,'E')
    return b

def census(maxsize, minmax=1, rows=4):
    """yield (lam,mu,nt,T) over c>=2 cells with |lam|,|mu|<=maxsize and max(|lam|,|mu|)>=minmax"""
    for a in range(1,maxsize+1):
      for c_ in range(1,maxsize+1):
        if max(a,c_)<minmax: continue
        for lam in parts(a,rows):
          for mu in parts(c_,rows):
            for nu,bs in LR(lam,mu,rows).items():
              if len(bs)<2: continue
              nt=trim(nu)
              for bb in bs: yield lam,mu,nt,beta_cm(bb,lam,mu,nt),len(bs)

def peel(board, order_cells, sgn=1):
    """Migrate the nest-A rhombi at A-frame cells order_cells (list of (i,j) in nest A's (u,w) frame), in that order,
    direction N_A. Returns list of landing boxes in the induced frame of B for orientation sgn*(E_A,N_A)."""
    b=copy.deepcopy(board); info=b.nest[0]; u,w=info['u'],info['w']
    E_=tuple(sgn*a for a in u); N_=tuple(sgn*a for a in w)
    d=unit_dir(w)  # physical N_A
    landed=[]; dst=None
    for ij in order_cells:
        t=info['pos'].pop(ij)
        R,X,ij2,st=b.journey(t,0,d); assert dst in (None,X); dst=X; landed.append(R)
    E2,N2,ang=induced(b,dst,E_,N_)
    return [box_of(b,dst,b.tiles[R][1],E2,N2) for R in landed], b
