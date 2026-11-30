"""Pure tableau check (no mosaics): along the chain u_alpha -> lw by s_i (reduced word of w0 applied right to left),
each R_{j-1} is i-highest-weight (no unmatched i+1), for all alpha with <=5 rows, |alpha|<=8; and R_N = lw_alpha."""
from chain import s, w0_word, unmatched
from commutor import parts
ok=n=end=0
for m in range(1,9):
  for lam in parts(m,5):
    l=len(lam); A={(c,r) for r in range(l) for c in range(lam[r])}
    R={x:x[1]+1 for x in A}
    for i in reversed(w0_word(l)):
        n+=1; ok+= not unmatched(R,i)[1]; R=s(R,i)
    colh={c:sum(1 for (a,b) in A if a==c) for c in range(lam[0])}
    end+= R=={(c,r):l+1-(colh[c]-r) for (c,r) in A}
print('i-hw steps',ok,'/',n,' end=lw',end)
