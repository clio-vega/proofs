import sys; K = int(sys.argv[1])
exec(open('precheck.py').read().split("st = Counter(); rows = []")[0])
out = []
for mu in partitions(K):
    for nu in partitions(2*K):
        c = cLR(mu, nu)
        if c >= 2:
            d = dp2(mu, nu); e = eps2_all(nu); e = next(iter(e))
            out.append((mu, nu, int(c), int(d), e))
print('c>=2 rows at |mu|=', K, ':', len(out), ' with d!=0:', sum(1 for r in out if r[3] != 0), ' sign ok:', all((r[3] > 0) == (r[4] == 1) for r in out if r[3] != 0))
for r in out:
    if r[3] != 0: print(r)
