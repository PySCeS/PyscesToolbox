"""cProfile do_symca (internal_fixed=True) on a model; print the top functions.

Usage: profile_symca.py MODEL [N_LINES]
Writes results/MODEL.prof as well.
"""

import contextlib
import cProfile
import io
import pstats
import sys
from pathlib import Path

import pysces

from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent

model = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 35
with contextlib.redirect_stdout(io.StringIO()):
    mod = pysces.model(model, dir=str(HERE / 'models'))
    mod.SetQuiet()
    mod.doState()
    sc = Symca(mod, internal_fixed=True)
    prof = cProfile.Profile()
    prof.enable()
    sc.do_symca()
    prof.disable()
(HERE / 'results').mkdir(exist_ok=True)
prof.dump_stats(str(HERE / 'results' / f'{model}.prof'))
stats = pstats.Stats(prof)
stats.sort_stats('cumulative').print_stats(n)
stats.sort_stats('tottime').print_stats(20)
