"""Elizalde's cylindric growth-diagram local rule, implemented from the statement
quoted first-hand in state/PROVE.md 2026-12-08 c1 (BROWSE appends 1 and 2) off the
journal source 2507.01097 (`eq:forward` l.2649, `eq:backward` l.2686, edge form
l.2906-2918).  Abstract version NOT used: BROWSE measured two typos in it.

Shapes are 1-indexed lists of length d:  rho = [rho_1, ..., rho_d], extended by the
periodicity  rho_{i+d} = rho_i - L   (journal l.544), so  rho_0 = rho_d + L.

eq:forward      ur_i = max(ul_i, lr_i) + min(ul_{i-1}, lr_{i-1}) - ll_{i-1}
eq:backward     ll_i = max(ul_{i+1}, lr_{i+1}) + min(ul_i, lr_i) - ur_{i+1}
edge form       m_i = min(dL_i, dB_i),  Dm_i = m_{i-1} - m_i,
                dR = dL + Dm,  dT = dB + Dm
with every index mod d and the  +L  shift applied when the index leaves 1..d.
"""


def _get(rho, i, d, L):
    """rho_i for any integer i, via rho_{i+d} = rho_i - L  <=>  rho_{i-d} = rho_i + L."""
    q, r = divmod(i - 1, d)          # i = 1 + r + q*d,  0 <= r < d
    return rho[r] - q * L


def forward(ll, ul, lr, d, L):
    """eq:forward.  All arguments lists of length d."""
    return [max(_get(ul, i, d, L), _get(lr, i, d, L))
            + min(_get(ul, i - 1, d, L), _get(lr, i - 1, d, L))
            - _get(ll, i - 1, d, L)
            for i in range(1, d + 1)]


def backward(ur, ul, lr, d, L):
    """eq:backward."""
    return [max(_get(ul, i + 1, d, L), _get(lr, i + 1, d, L))
            + min(_get(ul, i, d, L), _get(lr, i, d, L))
            - _get(ur, i + 1, d, L)
            for i in range(1, d + 1)]


def classical_forward(ll, ul, lr, d):
    """The same expression with the i=1 wrap term DELETED (the planar convention:
    there is no row 0, so  min{ul_0,lr_0} - ll_0  is replaced by 0)."""
    out = []
    for i in range(1, d + 1):
        t = max(ul[i-1], lr[i-1])
        if i >= 2:
            t += min(ul[i-2], lr[i-2]) - ll[i-2]
        out.append(t)
    return out


def edge_forward(dL, dB, d):
    """Edge form.  dL, dB lists of length d; returns (dR, dT).
    Journal l.2716: in edge coordinates the labels are periodic with period d and
    NO +L shift, so the index is a plain mod-d cycle."""
    m = [min(dL[i], dB[i]) for i in range(d)]
    Dm = [m[(i - 1) % d] - m[i] for i in range(d)]
    return ([dL[i] + Dm[i] for i in range(d)],
            [dB[i] + Dm[i] for i in range(d)])


# ---------------- TRANSCRIPTION CONTROLS (run these before scoring anything) ------

if __name__ == '__main__':
    ok = True

    # Control 1: the paper's worked example, Lambda_{3,4}  (brief: cgd.tex l.624)
    ll, ul, lr = [2, 1, 0], [4, 2, 1], [3, 1, 1]
    got = forward(ll, ul, lr, 3, 4)
    print('control 1  forward([2,1,0],[4,2,1],[3,1,1]) in Lambda_{3,4} =', got,
          ' expected [5,3,1]', 'OK' if got == [5, 3, 1] else 'FAIL')
    ok &= got == [5, 3, 1]
    # and the wrap really is what the paper says it is
    print('           wrap check: ul_0 = ul_3 + L =', _get(ul, 0, 3, 4), '(expect 5);',
          'lr_0 =', _get(lr, 0, 3, 4), '(expect 5)')

    # Control 2: backward inverts forward on the same square
    back = backward(got, ul, lr, 3, 4)
    print('control 2  backward([5,3,1],[4,2,1],[3,1,1]) =', back, ' expected [2,1,0]',
          'OK' if back == ll else 'FAIL')
    ok &= back == ll

    # Control 3: the paper's edge-form test vector (journal l.2906-2918)
    dR, dT = edge_forward([2, 1, 1], [1, 0, 1], 3)
    print('control 3  edge_forward(dL=[2,1,1], dB=[1,0,1]) -> dR =', dR, '(expect [2,2,0]),',
          'dT =', dT, '(expect [1,1,0])',
          'OK' if (dR == [2, 2, 0] and dT == [1, 1, 0]) else 'FAIL')
    ok &= dR == [2, 2, 0] and dT == [1, 1, 0]

    # Control 4: the edge form and the vertex form are the same rule, on control 1
    dLe = [ul[i] - ll[i] for i in range(3)]
    dBe = [lr[i] - ll[i] for i in range(3)]
    dRe, dTe = edge_forward(dLe, dBe, 3)
    ur_from_edges = [lr[i] + dRe[i] for i in range(3)]
    print('control 4  edge form on control 1: dL =', dLe, 'dB =', dBe,
          '-> ur =', ur_from_edges, 'OK' if ur_from_edges == got else 'FAIL')
    ok &= ur_from_edges == got

    # Control 5: conservation law  dR - dL = dT - dB  (sum of Dm around the cycle = 0)
    print('control 5  conservation dR-dL == dT-dB:',
          [dRe[i] - dLe[i] for i in range(3)] == [dTe[i] - dBe[i] for i in range(3)],
          '; |dR|=|dL|:', sum(dRe) == sum(dLe), '; |dT|=|dB|:', sum(dTe) == sum(dBe))

    print('\nALL CONTROLS', 'PASS' if ok else 'FAIL -- stop')
