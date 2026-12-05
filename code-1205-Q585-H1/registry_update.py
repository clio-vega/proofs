import json, sys
P='/home/clio/projects/proofs/registry/q585-ybe-train-vs-commutor.json'
d=json.load(open(P)); S6=sys.argv[1]
def find(n,i):
  if n.get('id')==i: return n
  for c in n.get('children',[]):
    r=find(c,i)
    if r: return r
F='proofs/2026-12-05-Q585-H1-composition.tex'
h=find(d['tree'],'H1-migration-equals-switching')
assert not any(c['id'].startswith('H1-comp-') for c in h['children'])
new=[
 dict(id='H1-comp-rotation-closes-M',role='premise',trust='proved',file=F,
  approach='Lemma rotM: the 120-degree rotation tau=R+t (R = rotation in each Lambda_k) maps class M to itself, nest s+1 frame -> nest s frame, packed (i,j) unchanged; Q=rho^{-1}P in M.',
  verification='code-1205-Q585-H1/rot.py R0: engine rotate() finds tau=protk(.,2)+t, frames literally equal, packed_at re-derived: 134/134 (<=5).',children=[]),
 dict(id='H1-comp-g-of-rotation-is-kappa',role='premise',trust='proved',file=F,
  approach='Lemma gk: g(rho^{-1}P) = kappa(P) EXACTLY (C-flock readout of the rotated mosaic is Cor 3.2 readout of P). Proof = readout covariance (general form of H1-rotation-covariance) + Lemma frames (induced frame from -(E_A,N_A) on B is +(E_B,N_B), box = packed position).',
  verification='code-1205-Q585-H1/exact.py: exact, unnormalised 20/20 (<=4); rot.py R1 134/134 (<=5); wrong-rotation lesion C2 agrees only 10/134.',children=[]),
 dict(id='H1-comp-uses-switch-chain',role='premise',trust='proved',shared='q585-ybe-train-vs-commutor#H1-K1-L-Sw-JA-switch-chain',
  approach='Cor c2all + RIG => c2J applied at Q=rho^{-1}P with sending order = strip order of u_mu: Z_Q(u_mu) = chi_* Sigma(std g(Q)). No shape hypothesis.',children=[]),
 dict(id='H1-comp-uses-G1',role='premise',trust='proved',shared='q585-ybe-train-vs-commutor#H1-prop51-engine',
  approach='G1 at Q: R_ii(Q)=R_iii(Q).',children=[]),
 dict(id='H1-comp-uses-same-dynamics',role='premise',trust='proved',shared='q585-ybe-train-vs-commutor#H1-K1-same-dynamics',
  approach='11-30 Lemma flocks: Z(u_alpha)=R_ii (top row first, east to west, labels r+1).',children=[]),
 dict(id='H1-comp-uses-lemmaA',role='premise',trust='lean-verified',shared='q585-ybe-train-vs-commutor#H1-G4-rotation-map-is-switching',
  approach='Lemma A of the G4 tex (std commutes with slides; Sigma(X)=Sigma(std X)); inside the lean-verified G4 node (recalled Fulton 1.2: slides preserve semistandardness).',children=[]),
 dict(id='H1-G3-cor53-readout-form',role='attempt',trust='proved',file=F,
  approach='G3 (Purbhoo Cor 5.3, direction rho^{-1}) was UNREGISTERED until 2026-12-05 (Step-0 audit). Now a COROLLARY, not a premise: R_ii(rho^{-1}P) = Sigma(hw revrot R_ii(P)) = [proof of Thm H1] + H1-K1. Literal Phi-form of Cor 5.3 additionally needs H1-G4-with-K (computed). Role attempt: the route H1 <= G1+K1+G3+G4 is bypassed.',children=[]),
]
h['children'].extend(new)
for i in ['H1-K1','H1-G4-rotation-map-is-switching','H1-G4-with-K']:
  n=find(h,i)
  if n and n['role']=='premise': n['role']='attempt'; n['approach']+=' | PROVE 2026-12-05 c1: re-roled premise -> attempt: Thm H1 (2026-12-05 composition tex) does not use this node (bypassed route via G3).'
old=h['trust']; h['trust']='proved'
h['file']=F
h['approach']+=(' | PROVE 2026-12-05 c1: PROVED (self-graded) by composition, NEW ROUTE: Phi_G(P) =[rot-cov]= R_iii(Q) =[G1]= R_ii(Q) =[flocks]= Z_Q(u_mu) =[c2J at Q]= chi_* Sigma(std g(Q)) =[Lemma gk]= chi_* Sigma(std kappa P) =[Lemma A]= chi_* Sigma(kappa P), Q=rho^{-1}P. '
 'K1, G3, G4, G4-with-K, vL [LS], crys(d) NOT used; no c>=2 or row hypothesis. Step-0 audit (code-1205-Q585-H1/USES.md): on the old chain G3 was unregistered, so H1 was NOT yet a composition of proved links; the new route avoids it. '
 'FIDELITY (option a): for migration as defined by engine rule (S1)-(S4) incl. tie-break-interpretation (computed); REVIEW 12-03 c1 settles INV time-reversal inside the engine, not the tie rule vs Purbhoo prose. Promotion was '+old+' -> proved; awaiting REVIEW cold read.')
h['verification']+=('; code-1205-Q585-H1/rot.py (PREDICTION.md first; fresh Sigma, no switch.py import): <=5 R0-R4 134/134, controls C1 0/134, C2 10/134, C3 28/134; size6 '+S6)
d['date_updated']='2026-12-05'
s=json.dumps(d,indent=2,ensure_ascii=True)+'\n'
open(P,'w').write(s); print('ok')
