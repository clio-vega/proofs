"""Instrumented migration: exactly flock.py's migrate_flock (l.68) with the per-tile board states
EXPOSED instead of discarded (readouts.py l.23).  Nothing else is changed."""
import copy
from collections import Counter
from eng import *

def migrate_flock_traced(board, src, flock, E, N, direction):
    dvec = {'E': E, 'N': N, 'W': tuple(-a for a in E), 'S': tuple(-a for a in N)}[direction]
    d = unit_dir(dvec)
    key = {t: (v, box_of(board, src, board.tiles[t][1], E, N)[0]) for t, v in flock.items()}
    order = sorted(flock, key=lambda t: key[t], reverse=(direction in 'NE'))
    inv = {t: ij for ij, t in board.nest[src]['pos'].items()}
    out = {}; dst = None; tot = Counter(); trace = []
    for t in order:
        cell = inv[t]
        del board.nest[src]['pos'][cell]
        R, X, ij, st = board.journey(t, src, d); tot += st
        assert dst is None or dst == X, 'Prop 3.1 violated'
        dst = X; out[R] = flock[t]
        trace.append(dict(src_cell=cell, value=flock[t], land=ij, dst=X,
                          board=copy.deepcopy(board)))
    E2, N2, ang = induced(board, dst, E, N)
    boxes = {box_of(board, dst, board.tiles[R][1], E2, N2): v for R, v in out.items()}
    return dst, out, (E2, N2), boxes, tot, trace

def A_flock_migration(M0):
    """migrate nest A's unique flock into nest B, traced.  Returns (flock, trace)."""
    b = copy.deepcopy(M0); u, w = b.nest[0]['u'], b.nest[0]['w']
    fl = unique_flock(b, 0, u, w)
    dst, out, fr, boxes, tot, trace = migrate_flock_traced(b, 0, fl, u, w, 'N')
    return fl, dst, trace
