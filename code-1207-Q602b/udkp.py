"""udKP machinery in Iwao's conventions (PROVE 2026-12-06 c2 tex, eq:udKP, def:tab).
Rows r=1,2,... downward; columns c=1,2,... rightward.  F_{i,j} = # cells of lam^{(j)} in rows <= i,
where lam^{(j)} = {cells of theta : S <= j} and the INNER cells carry the value 0 and ARE counted."""

def ftab(nu, g):
    """0-filled skew tableau from engine coords (i,j)=(col-1,row-1): S[(r,c)]."""
    S = {}
    for (i, j) in nu: S[(j+1, i+1)] = 0
    for (i, j), v in g.items(): S[(j+1, i+1)] = v
    return S

def Fmat(S, imax, jmax):
    """F[i][j] for 0<=i<=imax, 0<=j<=jmax.  F_{0,j}=0."""
    rows = {}
    for (r, c), v in S.items(): rows.setdefault(r, []).append(v)
    F = [[0]*(jmax+1) for _ in range(imax+1)]
    for i in range(1, imax+1):
        for j in range(jmax+1):
            F[i][j] = F[i-1][j] + sum(1 for v in rows.get(i, []) if v <= j)
    return F

def udkp_sites(FA, FB, imax, jmax):
    """yield (i,j,lhs,rhs) over i>=1, j>=0 with all indices inside the padded box."""
    for i in range(1, imax):
        for j in range(jmax):
            lhs = FA[i][j] + FB[i][j+1]
            rhs = max(FA[i+1][j+1] + FB[i-1][j], FA[i][j+1] + FB[i][j])
            yield i, j, lhs, rhs

def udkp_sites_shift(FA, FB, imax, jmax):
    """LESION 'shift': F^{t+1}_{i-1,j} -> F^{t+1}_{i,j} in the first bracket."""
    for i in range(1, imax):
        for j in range(jmax):
            lhs = FA[i][j] + FB[i][j+1]
            rhs = max(FA[i+1][j+1] + FB[i][j], FA[i][j+1] + FB[i][j])
            yield i, j, lhs, rhs

def Fmat_noempty(S, imax, jmax):
    """LESION 'noempty': count only FILLED boxes (drop Iwao's 'empty box = 0')."""
    rows = {}
    for (r, c), v in S.items():
        if v > 0: rows.setdefault(r, []).append(v)
    F = [[0]*(jmax+1) for _ in range(imax+1)]
    for i in range(1, imax+1):
        for j in range(jmax+1):
            F[i][j] = F[i-1][j] + sum(1 for v in rows.get(i, []) if v <= j)
    return F

def Wmat(S, imax, jmax):
    """W_{i,j} = F_{i,j}+F_{i,j+1}-F_{i-1,j}-F_{i+1,j+1} = lam^{(j)}_i - lam^{(j+1)}_{i+1}."""
    F = Fmat(S, imax+1, jmax+1)
    return {(i, j): F[i][j]+F[i][j+1]-F[i-1][j]-F[i+1][j+1]
            for i in range(1, imax+1) for j in range(jmax+1)}

def Qmat(SA, SB, imax, jmax):
    """Q_{i,j} = F_{i,j}(A)+F_{i-1,j}(B)-F_{i-1,j}(A)-F_{i,j}(B)."""
    FA = Fmat(SA, imax, jmax); FB = Fmat(SB, imax, jmax)
    return {(i, j): FA[i][j]+FB[i-1][j]-FA[i-1][j]-FB[i][j]
            for i in range(1, imax+1) for j in range(jmax+1)}
