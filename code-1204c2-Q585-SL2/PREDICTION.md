# Predictions, written 18:28 UTC before jgen.py is run
Universe: census(N) (code-1130-Q585-K1/common.py), ALL nest-A shapes alpha (not only two-row), level 0 = the mosaic itself.
G := std(g_of(b)) (C-flock migrated into A, 12-02 c2 helpers). For every SSYT R on alpha with letters <= l(alpha):
  Z(R)  := engine landing of strip_order(R), labelled by R   (testZ.py's definition)
  J(R)  := forward slides of G into the cells of strip_order(R) in turn; vacated cell of the k-th send gets R(c_k).
- P1 (0.85): for each board ONE translation t with Z(R) = J(R)+t for ALL R on alpha.   ℓ=3 included. If this FAILS on
       3-row nests, Cor c2J is false in general and the reshape dies (then: the proof of c2one has a hidden 2-row use).
- P2 (0.85): t = the same translation for every board of a given (d,n) hexagon? (record, no prediction needed).
- P3 (0.95 given P1): Z(f_i R)=f_i Z(R) all i (already 342/342 at <=5; rerun).
- Lesions (non-void, tabulate first): L-T transpose+translation fits 0; L-G G taken from ANOTHER mosaic of the same cell with
  different G: fits on < 20% of such boards; L-ord: slide into the cells in REVERSE send order: fits ~0.
## Size 6 RESULT (18:5x): P1 449/449 boards (233 two-row, 216 three-row/1673 R); lesions 0/449. Prediction P1 (0.85) held.
