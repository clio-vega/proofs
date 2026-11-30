"""Crystal operators on French tableaux (dict (c,r)->v). Reading word: rows top->bottom, each west->east.
Bracket: an i matches an earlier unmatched i+1. Unmatched subword is i^a (i+1)^b.
e_i: leftmost unmatched i+1 -> i.  f_i: rightmost unmatched i -> i+1."""
def word_cells(T):
    rows=sorted({r for c,r in T},reverse=True)
    return [(c,r) for r in rows for c in sorted(c for c,rr in T if rr==r)]
def unmatched(T,i):
    stack=[]; ui=[]
    for x in word_cells(T):
        v=T[x]
        if v==i+1: stack.append(x)
        elif v==i:
            if stack: stack.pop()
            else: ui.append(x)
    return ui, stack
def e(T,i):
    ui,uj=unmatched(T,i)
    if not uj: return None
    T=dict(T); T[uj[0]]=i; return T
def f(T,i):
    ui,uj=unmatched(T,i)
    if not ui: return None
    T=dict(T); T[ui[-1]]=i+1; return T
def ssyt(cells, m):
    """all SSYT on a straight shape (cell set, French) with entries 1..m"""
    cells=sorted(cells,key=lambda x:(x[1],x[0])); out=[]; T={}
    def rec(k):
        if k==len(cells): out.append(dict(T)); return
        c,r=cells[k]; lo=1
        if (c-1,r) in T: lo=max(lo,T[(c-1,r)])
        if (c,r-1) in T: lo=max(lo,T[(c,r-1)]+1)
        for v in range(lo,m+1): T[(c,r)]=v; rec(k+1)
        T.pop((c,r),None)
    rec(0); return out
def strip_order(R):
    """processing order for an SSYT R on alpha: largest label first, within a label east->west"""
    return sorted(R,key=lambda x:(-R[x],-x[0]))
