import sys
sys.path.insert(0, '/home/clio/projects/code-1005c3-mosaic')
import mosaic as M
from collections import Counter
for n,d in [(2,1),(3,1),(3,2)]:
    for T,b in M.mosaics(n,d):
        print(n,d,b, Counter(M.tile_kind(t)+str(len(t)) + ('0' if len(t)==3 and M.sub(t[1],t[0])[2:]==(0,0) else '') for t in T))
