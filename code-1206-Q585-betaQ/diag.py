from core import *
from grid import grid, pad, trim, rowdiff
import collections
cnt=collections.Counter(); ex={}
for N0 in range(2,6):
  for a in range(1,N0):
    for lam in parts(a,4):
      for mu in parts(N0-a,4):
        for b,nu in hw_elements(lam,mu,4):
          G,N,M = grid(b,lam,mu)
          for i in range(1,N+1):
            for j in range(1,M+1):
              al,be,ga,de = G[(i-1,j-1)],G[(i-1,j)],G[(i,j-1)],G[(i,j)]
              # be = +1 in j (append v), ga = +1 in i (prepend read(b))
              if be!=ga:
                cnt['be!=ga: al==cap'] += (al==trim(tuple(min(x,y) for x,y in zip(pad(be,9),pad(ga,9)))))
                cnt['be!=ga: de==cup'] += (de==trim(tuple(max(x,y) for x,y in zip(pad(be,9),pad(ga,9)))))
                cnt['be!=ga tot']+=1
              else:
                rd = rowdiff(be,de); ra = rowdiff(al,be)
                cnt['be==ga tot']+=1
                cnt['rd==ra+1']+= (rd==ra+1)
                cnt['rd,ra=(%d,%d)'%(rd,ra)]+=1
                if rd!=ra+1 and 'ex' not in ex: ex['ex']=(lam,mu,nu,b,i,j,al,be,ga,de)
for k,v in sorted(cnt.items()): print('%-22s %d'%(k,v))
print(ex.get('ex'))
