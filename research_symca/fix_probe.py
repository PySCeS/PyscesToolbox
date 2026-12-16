"""1.7 commit B research: what does fix_expressions receive?

Usage: fix_probe.py MODEL [MODEL ...]

Captures the arguments of SymcaToolBox.fix_expressions during do_symca (aborted right
after) and prints per model: den(common denominator), how many entries have a
denominator other than 1, and the distinct entry denominators (up to 10).
"""

import contextlib
import io
import json
import sys

import pysces
from sympy import fraction

import research as R
from psctb.analyse._symca._symca import Symca
from psctb.analyse._symca.symca_toolbox import SymcaToolBox as TB


class Stop(Exception):
    pass


def run(model):
    info = {'model': model}
    original = TB.fix_expressions

    def probe(cc_num, cd):
        cd_num, cd_den = fraction(cd)
        info['cd_denominator'] = str(cd_den)
        dens = [fraction(e)[1] for e in cc_num]
        info['entries'] = len(dens)
        info['entries_with_denominator'] = sum(d != 1 for d in dens)
        distinct = sorted({str(d) for d in dens if d != 1})
        info['distinct_entry_denominators'] = distinct[:10]
        info['n_distinct'] = len(distinct)
        raise Stop

    TB.fix_expressions = staticmethod(probe)
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            mod = pysces.model(model, dir=str(mdir))
            mod.SetQuiet()
            Symca(mod, internal_fixed=True).do_symca()
    except Stop:
        pass
    finally:
        TB.fix_expressions = staticmethod(original)
    print(json.dumps(info), flush=True)


if __name__ == '__main__':
    for m in sys.argv[1:]:
        run(m)
