exec(open('pick.py').read().split("# candidate")[0])
T=[[0,0,1],[0,1,2],[1,2]]; k=1; JM=5; IM=5
A=lambda j,r: alpha(T,j,r)
r=[k]
for j in range(JM+1): r.append(r[j] + (1 if W(T,r[j],j)==0 else 0))
print("r:",r[:JM+2], "interleave ok:", all(A(j+1,i+1)<=A(j,i) for i in range(1,IM+2) for j in range(JM+1)))
B=lambda j,i: A(j,i) - (1 if r[j]==i else 0)
F=lambda a,i,j: sum(a(j,s) for s in range(1,i+1))
def udkp(a,b,i,j): return F(a,i,j)+F(b,i,j+1) == max(F(a,i+1,j+1)+F(b,i-1,j), F(a,i,j+1)+F(b,i,j))
tot=0; fail=0; disc=0
for i in range(1,IM+1):
  for j in range(JM):
    tot+=1
    if not udkp(A,B,i,j): fail+=1
    if F(A,i+1,j+1)+F(B,i-1,j) != F(A,i,j+1)+F(B,i,j): disc+=1
print(f"true r: sites {tot}, failures {fail}, discriminating {disc}")
# lesion: freeze r
rL=[k]*(JM+2)
BL=lambda j,i: A(j,i) - (1 if rL[j]==i else 0)
tot=0; fail=0
for i in range(1,IM+1):
  for j in range(JM):
    tot+=1
    if not udkp(A,BL,i,j): fail+=1
print(f"lesion (r frozen): sites {tot}, failures {fail}")
print("increment fires at j =", [j for j in range(JM) if W(T,r[j],j)==0])
# per-j failure
for j in range(JM):
  f=[i for i in range(1,IM+1) if not udkp(A,BL,i,j)]
  print("  j=",j,"failing rows",f)
