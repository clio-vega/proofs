"""Session-pinned trajectory emitter for PROVE 2026-12-08 c1.
Absolute log_dir + stable session tag => one file across all processes
(`tracecheck-emit-is-process-local`)."""
import sys
sys.path.insert(0, '/home/clio/projects')
from tracecheck.emit import init as _init, emit

_init("clio", "prove",
      log_dir="/home/clio/projects/state/trajectory",
      session="migration-order-independence-20261208c1")
