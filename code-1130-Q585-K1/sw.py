"""Standard skew tableaux (French (c,r)), jdt rectification, shape evolution, linear extensions."""
import itertools
def is_std(S):
    return all(((c+1,r) not in S or S[(c+1,r)]>v) and ((c,r+1) not in S or S[(c,r+1)]>v) for (c,r),v in S.items())
def inner_of(cells):
    """inner shape = cells of the bounding ideal (c,r>=0) not in cells, must be an ideal"""
    C=max(c for c,r in cells)+1; R=max(r for c,r in cells)+1
    inn={(c,r) for c in range(C) for r in range(R) if (c,r) not in cells and any((c2,r2) in cells for c2 in range(c,C) for r2 in range(r,R))}
    return inn
def slide(S, inner, x):
    """forward slide of S into inner corner x (x in inner, maximal). returns new S, new inner, vacated cell"""
    S=dict(S); inner=set(inner); inner.discard(x); cur=x
    while True:
        a=(cur[0]+1,cur[1]); b=(cur[0],cur[1]+1)
        ca=S.get(a); cb=S.get(b)
        if ca is None and cb is None: break
        nxt = a if (cb is None or (ca is not None and ca<cb)) else b
        S[cur]=S.pop(nxt); cur=nxt
    return S, inner, cur
def translate(S):
    c0=min(c for c,r in S); r0=min(r for c,r in S); return {(c-c0,r-r0):v for (c,r),v in S.items()}
def rect(S, order='row'):
    S=translate(S); inner=inner_of(set(S)); ev=[]
    while inner:
        corners=[x for x in inner if (x[0]+1,x[1]) not in inner and (x[0],x[1]+1) not in inner]
        x = max(corners, key=(lambda z:(z[1],z[0])) if order=='row' else (lambda z:(z[0],z[1])))
        S,inner,v=slide(S,inner,x); ev.append(v)
    return S, tuple(ev)
def lin_ext(cells):
    """all standard numberings (SYT) of a straight shape given as cell set; returns lists of cells in order 1..n"""
    cells=set(cells); out=[]
    def rec(done,seq):
        if len(seq)==len(cells): out.append(list(seq)); return
        for x in cells-done:
            if (x[0]==0 or (x[0]-1,x[1]) in done) and (x[1]==0 or (x[0],x[1]-1) in done):
                done.add(x); seq.append(x); rec(done,seq); seq.pop(); done.discard(x)
    rec(set(),[]); return out
