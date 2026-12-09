"""Where IS the tie-break load-bearing?  eq:udKP <=> the recursion
   r_{j+1} = r_j + [W_{r_j,j} = 0]   (udkp_iff_rec_of_derived_slide, given h-beta).
lesion_census.py showed h-beta holds under BOTH tie-breaks, so eq:udKP fails
under the lesion iff the RECURSION fails.  That is the paper's 142/142 claim."""
import importlib.util, sys
spec = importlib.util.spec_from_file_location("lc", "lesion_census.py")
# re-use the primitives without re-running the census
src = open("lesion_census.py").read().split("stats = Counter()")[0]
ns = {}
exec(src, ns)
partitions, rowlen, path, fillings, inside_corners = (
    ns["partitions"], ns["rowlen"], ns["path"], ns["fillings"], ns["inside_corners"])
from collections import Counter
MAXV = ns["MAXV"]

stats, shape, ex = Counter(), Counter(), {}
for nu in partitions(3, 3):
    w = {0: nu[0]}
    for r in range(1, len(nu) + 1):
        w[r] = nu[r - 1]
    for r in range(len(nu) + 1, len(nu) + 4):
        w[r] = 0          # rows beyond nu: width 0, so rowLen = 0 (as in Lean)
    for mu in partitions(3, 3):
        if len(mu) > len(nu) or any(mu[i] > nu[i] for i in range(len(mu))):
            continue
        for A in fillings(nu, mu):
            if any(rowlen(w, A, r, 0) != (mu[r-1] if r-1 < len(mu) else 0)
                   for r in range(1, len(nu)+1)):
                continue
            for p0 in inside_corners(mu):
                if A[p0[0]][p0[1]] != 0:
                    continue
                for td in (True, False):
                    tag = "down" if td else "LESION"
                    for r in range(len(nu) + 1, len(nu) + 4):
                        A.setdefault(r, [])
                    p = path(w, A, p0, td)
                    L = len(p) - 1
                    tie = any(c < w.get(r+1, 0) and c+1 < w[r] and A[r+1][c] == A[r][c+1]
                              for r, c in p[:L])
                    def rj(j):
                        return p[max(s for s in range(L+1)
                                     if A[p[s][0]][p[s][1]] <= j)][0]
                    for j in range(0, MAXV):
                        W = rowlen(w, A, rj(j), j) - rowlen(w, A, rj(j)+1, j+1)
                        ok = rj(j+1) == rj(j) + (1 if W == 0 else 0)
                        stats[(tag, "rec_ok" if ok else "rec_FAIL")] += 1
                        if tie:
                            stats[(tag, ("rec_ok" if ok else "rec_FAIL") + "_eligible")] += 1
                        if not ok:
                            shape[(tag, W, rj(j+1) - rj(j))] += 1
                            ex.setdefault((tag, W, rj(j+1)-rj(j)),
                                          (nu, mu, dict(A), p0, j, p, W, rj(j), rj(j+1)))
print("=== the recursion r_{j+1} = r_j + [W=0] ===")
for k in sorted(stats, key=lambda t: (t[0], t[1])):
    print("  %-7s %-22s %d" % (k[0], k[1], stats[k]))
print("\n=== failure shape (tag, W, r_{j+1}-r_j) ===")
if not shape: print("  NO FAILURES UNDER EITHER TIE-BREAK")
for k, v in sorted(shape.items(), key=lambda t: -t[1]):
    print("  ", k, v)
for k in sorted(shape, key=lambda t: -shape[t])[:3]:
    print("   example", k, ":", ex[k])
