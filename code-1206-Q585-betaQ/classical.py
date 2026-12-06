"""Verify the three classical inputs used in eq (1), in exactly the form used."""
import itertools, collections
from core import rsk, trim
from lr2 import rowins, colins, shp
st=collections.Counter()
for n in [2,3,4]:
  for L in range(0,6):
    for u in itertools.product(range(1,n+1), repeat=L):
        P,_=rsk(list(u))
        for a in range(1,n+1):
            Pa,_=rowins(P,a); Pw,_=rsk(list(u)+[a])
            st['P(wa)=P(w)<-a'] += (Pa==Pw)
            for z in range(1,n+1):
                Pz,_=colins(P,z); Pzw,_=rsk([z]+list(u))
                st['P(zw)=z->P(w)'] += (Pz==Pzw)
                Pza,_=colins(Pa,z); Pzwa,_=rsk([z]+list(u)+[a])
                st['P(zwa) both ways'] += (Pza==Pzwa)
                st['tot']+=1
for k,v in sorted(st.items()): print('%-22s %d'%(k,v))
