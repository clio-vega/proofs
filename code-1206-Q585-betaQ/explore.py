from core import *
from test2 import vword, beta_Q, Uorder
import collections

def show(T, nu, mu=()):
    nu=trim(nu); mu=trim(mu)
    for r in range(len(nu)):
        s=''
        for c in range(nu[r]):
            s += ' . ' if (r,c) not in T else '%2s ' % T[(r,c)]
        print('   ', s)

def Xchain(b, lam, mu, nu, verbose=True):
    """outward slides of Can(lam) into the insertion cells, step by step"""
    v = vword(mu); wb = read_word(b)
    ins = insertion_cells(wb+v)[len(wb):]
    X = {(r,c): r+1 for r,l in enumerate(trim(lam)) for c in range(l)}
    out=[]
    for t,cell in enumerate(ins, start=1):
        X, d = slide_out(X, cell, None)
        nu_t = shape_of({**X, cell:0}) if False else None
        out.append((cell, d, dict(X)))
        if verbose:
            print('  t=%d: slide into %s, vacated %s' % (t, cell, d))
            show(X, nu)
    return out, ins

# the unique c>=2 cell at |nu|=6
lam, mu, nu = (2,1),(2,1),(3,2,1)
print('lam',lam,'mu',mu,'nu',nu,'v =', ''.join(map(str,vword(mu))))
bs=[b for b,n2 in hw_elements(lam,mu,4) if n2==nu]
print('hw elements:',bs)
for b in bs:
    print('='*50); print('b =',b, ' read(b)=',''.join(map(str,read_word(b))))
    T=beta_cm(b,lam,mu,nu); BQ=beta_Q(b,lam,mu)
    print(' beta_CM(b) on nu/mu:'); show(T,nu)
    print(' beta_Q(b)  on nu/lam:'); show(BQ,nu)
    print(' std(beta_Q) order:', std_order(BQ))
    ch, ins = Xchain(b,lam,mu,nu)
    print(' insertion cells:',ins,' vacated:',[d for _,d,_ in ch], ' Uorder:',Uorder(mu))
    print(' Sigma(beta_CM)==beta_Q:', sigma(T,mu)==BQ)
