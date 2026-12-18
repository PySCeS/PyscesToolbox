"""Where does the time of the reduction stage (_reduce_over, after the line test) go?

Usage: reduce_probe.py MODEL [MODEL ...]   (models read from research_symca_extra/models)

Wraps polynomial_inverse._may_divide and the ring's divmod to count how many numerators
pass the degree filter and how long the exact divisions take, then runs do_symca.
"""

import contextlib
import io
import logging
import sys
import time
from pathlib import Path

import pysces

from psctb.analyse._symca import polynomial_inverse as PI
from psctb.analyse._symca._symca import Symca

HERE = Path(__file__).resolve().parent
logging.basicConfig(stream=sys.stderr, level=logging.WARNING,
                    format='%(asctime)s %(name)s %(message)s', datefmt='%H:%M:%S')
logging.getLogger('psctb').setLevel(logging.INFO)

STATS = {'filter_calls': 0, 'filter_pass': 0, 'divmod_calls': 0, 'divmod_s': 0.0,
         'divisible': 0, 'degrees_s': 0.0}
_orig_may_divide = PI._may_divide
_orig_degrees = PI._degrees


def may_divide(num_degrees, factor_degrees):
    STATS['filter_calls'] += 1
    ok = _orig_may_divide(num_degrees, factor_degrees)
    STATS['filter_pass'] += ok
    return ok


def degrees(poly):
    t0 = time.perf_counter()
    out = _orig_degrees(poly)
    STATS['degrees_s'] += time.perf_counter() - t0
    return out


def run(model):
    for k in STATS:
        STATS[k] = 0
    PI._may_divide = may_divide
    PI._degrees = degrees
    orig_divmod_cls = None
    with contextlib.redirect_stdout(io.StringIO()):
        mod = pysces.model(model, dir=str(HERE / 'models'))
        mod.SetQuiet()
        mod.doState()
        sc = Symca(mod, internal_fixed=True)
        # patch divmod on the ring element class once the ring exists: wrap _ring
        orig_ring = PI._ring

        def ring_wrapper(symbols):
            nonlocal orig_divmod_cls
            ring = orig_ring(symbols)
            cls = type(ring.one)
            if orig_divmod_cls is None:
                orig_divmod_cls = (cls, cls.__divmod__)

                def timed_divmod(self, other):
                    t0 = time.perf_counter()
                    q, r = orig_divmod_cls[1](self, other)
                    STATS['divmod_calls'] += 1
                    STATS['divmod_s'] += time.perf_counter() - t0
                    STATS['divisible'] += not r
                    return q, r

                cls.__divmod__ = timed_divmod
            return ring

        PI._ring = ring_wrapper
        try:
            t0 = time.perf_counter()
            sc.do_symca()
            dt = time.perf_counter() - t0
        finally:
            PI._ring = orig_ring
            if orig_divmod_cls:
                orig_divmod_cls[0].__divmod__ = orig_divmod_cls[1]
            PI._may_divide = _orig_may_divide
            PI._degrees = _orig_degrees
    print(model, f'do_symca {dt:.1f} s (internal_fixed=True)',
          {k: round(v, 2) if isinstance(v, float) else v for k, v in STATS.items()},
          flush=True)


if __name__ == '__main__':
    for m in sys.argv[1:]:
        run(m)
