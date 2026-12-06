#!/bin/bash
# all offline analyses on the remaining 21 size-6 chunks (TAG=rest), after rolesdump.py CHUNKS=3-24 TAG=rest
cd /home/clio/projects/proofs/code-1122c2-Q597
until [ -s rolesdump6rest.out ]; do sleep 20; done
export TAG=rest
for s in signtab orient perm lformula share momcheck suffix stepside wsbkind wsa stale p1trans tnext wslast edgep1; do
  python3 $s.py 6 > ${s}6rest.out 2>&1 || echo "FAIL $s"
done
echo DONE
