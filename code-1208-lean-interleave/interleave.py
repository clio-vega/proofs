"""Lesion search for `eq:interleave` (lem:chain), LEAN 2026-12-08.

Model (def:tab of 2026-12-06c2-Q602-tropical-KP-vs-migration.tex):
  nu given by row widths w = (w_1,...,w_R), weakly decreasing.
  A[r][c] in NN for c < w[r];  A[r][c]==0  <=>  (r,c) in mu.
  rows weakly increasing; columns strictly increasing among POSITIVE values;
  mu (the zero set) is a Young diagram, i.e. A[r][c]>0 => A[r+1][c]>0.

  lam^{(j)}_r = #{c < w[r] : A[r][c] <= j}
  interleave   lam^{(j+1)}_{i+1} <= lam^{(j)}_i

LESION: replace strict column increase by WEAK column increase, keep all else.
Pre-registered prediction: interleave becomes FALSE.
Score reported as fired / eligible, plus max divergence.
"""
import itertools, json

MAXE = 3          # entries in 0..MAXE
JMAX = MAXE + 1

def rowlen(A, w, r, j):
    if r >= len(w): return 0
    return sum(1 for c in range(w[r]) if A[r][c] <= j)

def rowlen_skew(A, w, r, j):
    """The brief's prescribed alpha: counts only cells with A != 0 (mu excluded)."""
    if r >= len(w): return 0
    return sum(1 for c in range(w[r]) if A[r][c] != 0 and A[r][c] <= j)

def rows_weak(A, w):
    return all(A[r][c] <= A[r][c+1] for r in range(len(w)) for c in range(w[r]-1))

def mu_young(A, w):
    return all(A[r][c] == 0 or A[r+1][c] > 0
               for r in range(len(w)-1) for c in range(w[r+1]))

def col_strict(A, w):
    return all(A[r][c] < A[r+1][c]
               for r in range(len(w)-1) for c in range(w[r+1])
               if A[r][c] > 0 and A[r+1][c] > 0)

def col_weak(A, w):
    return all(A[r][c] <= A[r+1][c]
               for r in range(len(w)-1) for c in range(w[r+1])
               if A[r][c] > 0 and A[r+1][c] > 0)

def shapes(R, W):
    for w in itertools.product(range(1, W+1), repeat=R):
        if all(w[r+1] <= w[r] for r in range(R-1)):
            yield list(w)

def fillings(w):
    n = sum(w)
    for flat in itertools.product(range(MAXE+1), repeat=n):
        A, k = [], 0
        for wr in w:
            A.append(list(flat[k:k+wr])); k += wr
        yield A

def interleave_div(A, w, rowfn):
    """max over i>=1 (1-indexed), j>=0 of lam^{(j+1)}_{i+1} - lam^{(j)}_i (0-indexed i-1)."""
    best = 0
    for i in range(len(w)-1):          # 0-indexed: row i is paper row i+1
        for j in range(JMAX+1):
            d = rowfn(A, w, i+1, j+1) - rowfn(A, w, i, j)
            best = max(best, d)
    return best

def census(R, W):
    out = {k: 0 for k in ["ssyt", "ssyt_fired", "lesion_eligible", "lesion_fired",
                          "skew_eligible", "skew_fired"]}
    maxdiv_les = 0; wit_les = None
    maxdiv_skew = 0; wit_skew = None
    for w in shapes(R, W):
        for A in fillings(w):
            if not (rows_weak(A, w) and mu_young(A, w)): continue
            if col_strict(A, w):
                out["ssyt"] += 1
                d = interleave_div(A, w, rowlen)
                if d > 0: out["ssyt_fired"] += 1
                # brief's prescribed alpha (mu excluded) on a LEGAL tableau
                out["skew_eligible"] += 1
                ds = interleave_div(A, w, rowlen_skew)
                if ds > 0:
                    out["skew_fired"] += 1
                    if ds > maxdiv_skew: maxdiv_skew, wit_skew = ds, (list(w), [r[:] for r in A])
            elif col_weak(A, w):
                # LESIONED: weak but not strict -> a genuine strictness violation
                out["lesion_eligible"] += 1
                d = interleave_div(A, w, rowlen)
                if d > 0:
                    out["lesion_fired"] += 1
                    if d > maxdiv_les: maxdiv_les, wit_les = d, (list(w), [r[:] for r in A])
    return out, maxdiv_les, wit_les, maxdiv_skew, wit_skew

for (R, W) in [(2, 3), (3, 3)]:
    out, dl, wl, ds, ws = census(R, W)
    print(f"=== R={R} W={W} MAXE={MAXE} ===")
    print(f"  legal semistandard instances : {out['ssyt']}")
    print(f"  interleave FAILS on legal    : {out['ssyt_fired']}/{out['ssyt']}  (must be 0)")
    print(f"  LESION (col weak not strict) : fired {out['lesion_fired']}/{out['lesion_eligible']}"
          f"  max divergence {dl}")
    print(f"     witness: {wl}")
    print(f"  BRIEF alpha (mu excluded) on LEGAL tableaux:"
          f" fired {out['skew_fired']}/{out['skew_eligible']} max div {ds}")
    print(f"     witness: {ws}")
