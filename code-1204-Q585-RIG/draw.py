import sys
sys.path.insert(0, '/home/clio/projects/code-1005c3-mosaic')
import mosaic as M
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from census import comp
def draw(n,d,beta,fn):
    m=n-d; gamma=comp(beta,d,m)
    T=M.mosaics_with_boundary(n,d,(),beta,gamma,limit=5)
    print(n,d,beta,gamma,'count',len(T))
    fig,ax=plt.subplots(figsize=(7,7))
    for t in T[0]:
        P=[M.xy(v) for v in t]
        k=M.tile_kind(t)
        if k=='T': col = '#9ecae1' if M.sub(t[1],t[0])[2:]==(0,0) else '#fdae6b'
        else: col = '#ffffff' if k=='S' else '#d62728'
        ax.fill(*zip(*P),color=col,ec='k',lw=0.8)
    verts,nests=M.hexagon(n,d)
    for nm,v in zip(["A'","A","B'","B","C'","C"],verts):
        x,y=M.xy(v); ax.text(x,y,nm,fontsize=14,color='g')
    ax.set_aspect('equal'); ax.axis('off'); fig.savefig(fn,dpi=70)
draw(int(sys.argv[1]),int(sys.argv[2]),tuple(int(x) for x in sys.argv[3].split(',') if x),sys.argv[4])
