"""CONJECTURE (general words).  For any word w = x.y:
   D = SYT(lam) from the prepend chain of x      (lam = shape P(x))
   E = Q(y) in SYT(mu)                           (mu  = shape P(y))
   Top = prepend chain of x into y, on nu/mu     (nu  = shape P(x.y))
   Rgt = Q(x.y) restricted to entries > |x|, on nu/lam
Then switching (E on mu, Top on nu/mu) = (D on lam, Rgt on nu/lam).
"""
import itertools, collections, random
from core import *
from grid import chain_to_skew

def pshape(w):
    P,_ = rsk(list(w))
    return trim(tuple(len(r) for r in P))

def prepend_chain(x, y):
    return [pshape(list(x[len(x)-i:])+list(y)) for i in range(len(x)+1)]

def switch_pair(inner, mu, outer):
    """BSS switching: inner = SYT on mu (dict), outer = SYT on nu/mu (dict).
    Process inner cells in DECREASING entry; slide outer inward into each;
    the vacated outer cell gets the inner entry."""
    T = dict(outer); out = {}
    for cell in sorted(inner, key=lambda c: -inner[c]):
        T, vac = slide_in(T, cell)
        out[vac] = inner[cell]
    return T, out        # (new inner on lam, new outer on nu/lam)

st = collections.Counter()
random.seed = None
alphabets = [2,3,4]
for n in alphabets:
    for Lx in range(1,5):
        for Ly in range(1,5):
            for x in itertools.product(range(1,n+1), repeat=Lx):
                for y in itertools.product(range(1,n+1), repeat=Ly):
                    lam = pshape(x); mu = pshape(y); nu = pshape(list(x)+list(y))
                    D   = chain_to_skew(prepend_chain(x, ()))
                    E   = chain_to_skew([pshape(y[:j]) for j in range(Ly+1)])
                    Top = {k: v for k, v in chain_to_skew(prepend_chain(x, y)).items()}
                    _, Q = rsk(list(x)+list(y))
                    Rgt = {(r,c): t-Lx for r,row in enumerate(Q) for c,t in enumerate(row) if t > Lx}
                    st['cases'] += 1
                    st['Top shape ok'] += (set(Top)==set(skew_cells(nu,mu)))
                    st['Rgt shape ok'] += (set(Rgt)==set(skew_cells(nu,lam)))
                    newin, newout = switch_pair(E, mu, Top)
                    st['SWITCH: inner==D'] += (newin == D)
                    st['SWITCH: outer==Rgt'] += (newout == Rgt)
                    if newout != Rgt and st['fail_shown'] < 3:
                        st['fail_shown'] += 1
                        print('FAIL x=%s y=%s lam=%s mu=%s nu=%s' % (x,y,lam,mu,nu))
                        print('   D   ', sorted(D.items()))
                        print('   E   ', sorted(E.items()))
                        print('   Top ', sorted(Top.items()))
                        print('   Rgt ', sorted(Rgt.items()))
                        print('   new ', sorted(newin.items()), sorted(newout.items()))
for k,v in sorted(st.items()): print('%-22s %d'%(k,v))
