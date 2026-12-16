"""1.7 commit B research: where does do_symca spend its time outside polynomial_inverse?

Usage: b_profile.py [--cprofile N] MODEL [MODEL ...]

Wraps the SymcaToolBox steps called by do_symca (fix_expressions, build_cc_matrix,
spawn_cc_objects, make_CC_dot_dict, make_internals_dict, invert, solve_dep) and
Symca._positive_denominator with timers, and counts CCoef/CPattern objects. Prints one JSON
line per model. With --cprofile N, do_symca also runs under cProfile and the top N
functions by cumulative and by internal time go to stderr.
"""

import contextlib
import cProfile
import io
import json
import pstats
import resource
import sys
import time

import pysces

import research as R
from psctb.analyse._symca import ccobjects
from psctb.analyse._symca._symca import Symca
from psctb.analyse._symca.symca_toolbox import SymcaToolBox as TB

STEPS = ['invert', 'solve_dep', 'fix_expressions', 'build_cc_matrix', 'spawn_cc_objects',
         'make_CC_dot_dict', 'make_internals_dict']


def install(times, counts):
    originals = {}
    for name in STEPS:
        fn = getattr(TB, name)
        originals[name] = fn

        def wrapped(*args, _fn=fn, _name=name):
            t0 = time.perf_counter()
            out = _fn(*args)
            times[_name] = times.get(_name, 0.0) + time.perf_counter() - t0
            counts[_name] = counts.get(_name, 0) + 1
            return out

        setattr(TB, name, staticmethod(wrapped))

    pos = Symca._positive_denominator

    def positive(self, *args):
        t0 = time.perf_counter()
        out = pos(self, *args)
        times['_positive_denominator'] = (times.get('_positive_denominator', 0.0)
                                          + time.perf_counter() - t0)
        counts['_positive_denominator'] = counts.get('_positive_denominator', 0) + 1
        return out

    Symca._positive_denominator = positive

    for cls in (ccobjects.CCoef, ccobjects.CPattern):
        init = cls.__init__

        def counted(self, *args, _init=init, _cls=cls.__name__):
            counts[_cls] = counts.get(_cls, 0) + 1
            _init(self, *args)

        cls.__init__ = counted


def run(model, ntop):
    times, counts = {}, {}
    install(times, counts)
    mdir = R.DATA / 'models' if (R.DATA / 'models' / f'{model}.psc').exists() else R.BIG
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(mdir))
        mod.SetQuiet()
        sc = Symca(mod, internal_fixed=True)
        prof = cProfile.Profile() if ntop else None
        t0 = time.perf_counter()
        if prof:
            prof.enable()
        sc.do_symca()
        if prof:
            prof.disable()
        total = time.perf_counter() - t0
    info = {'model': model, 'do_symca_s': round(total, 1),
            'steps_s': {k: round(v, 2) for k, v in times.items()},
            'calls': counts,
            'unaccounted_s': round(total - sum(times.values()), 2),
            'peak_rss_mb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024}
    print(json.dumps(info), flush=True)
    if prof:
        for key in ('cumulative', 'tottime'):
            s = io.StringIO()
            pstats.Stats(prof, stream=s).sort_stats(key).print_stats(ntop)
            print(f'== {model} by {key}\n{s.getvalue()}', file=sys.stderr, flush=True)


if __name__ == '__main__':
    args = sys.argv[1:]
    ntop = 0
    if '--cprofile' in args:
        i = args.index('--cprofile')
        ntop = int(args[i + 1])
        del args[i : i + 2]
    for m in args:
        run(m, ntop)
