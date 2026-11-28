"""Fidelity: the Lean Phi (exact Z[sqrt3]) on cluster 0's cycle vs hexenum's float phi. Lean's Phi = 4 e^{-i pi/12} phi.
Input: the #eval output of Q597Hex.fidelity0, pasted as argv[1] (list of ((re,ir),(re,ir)) for x and y)."""
import cmath, math, re, sys, runpy
H = runpy.run_path('/home/clio/projects/proofs/code-1127c2-Q597/hexenum.py', run_name='hexenum')
nums = list(map(int, re.findall(r'-?\d+', sys.argv[1])))
pts = [complex(nums[i] + nums[i+1]*math.sqrt(3), nums[i+2] + nums[i+3]*math.sqrt(3)) for i in range(0, len(nums), 4)]
exp = [cmath.exp(1j*math.pi/12) * z / 4 for z in pts]
# cluster 0 cycle, from the export
cyc = [((0,1),(0,1)), ((1,0),(0,1)), ((1,0),(1,0)), ((0,0),(1,0)), ((0,0),(0,0)), ((0,1),(0,0))]
ph = [H['ph']((a,b,c,d)) for (a,b),(c,d) in cyc]
print('n =', len(exp), ' max |e^{i pi/12} Phi/4 - phi| =', max(abs(x - y) for x, y in zip(exp, ph)))
