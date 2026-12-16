# 1.2 Findings: scalable exact inversion for SymCA

Status 2026-12-14, 22:00. Research code: `research_symca/research.py` (monkeypatches
`SymcaToolBox.invert`, `solve_dep`, `maxima_factor` and `make_internals_dict`). Raw results:
`research_symca/results/*.jsonl`, logs: `research_symca/logs/`. All runs: sympy 1.14,
`Symca(mod, internal_fixed=True).do_symca()`, with the 1.1 Float fix in place.

## Summary

- **Recommended method: `laplace_f3`.** Its output is **string-identical to maxima on all
  14 models with a maxima result**: the 13 references plus branched6 (denominators,
  numerators, control patterns, `internal_fixed` groupings). The numeric control
  coefficients match pysces on every model it finished (`numeric_bad = 0`), including
  chain20, which has no maxima result.
- It is **faster than maxima on every model**: 5.5–41x on the references, about 6x on
  branched6 (79 s vs 472 s), and chain20 takes 8.2 s where maxima did not finish in 600 s.
- **Scaling on the branched series is now fine:** the speed-up stays at about 6–9x from
  branched4 to branched6 instead of shrinking (with f2 it fell from 5.2x to 3.5x).
- **Remaining bottleneck:** `internals_f1`, mostly factoring the common denominator once
  (branched6: 48 s of 79 s, degree 11), and on very large models the conversion of the
  results to sympy expressions (branched10: 321 s). branched10 ran out of memory (7 GB) in
  `internals_f1` with f2 and f3 alike; neither maxima nor any other method finished it.
- **Recommendation:** remove maxima (1.3/1.4 as planned) and implement `laplace_f3`. Keep
  the maxima results only as frozen reference data in `psctb/tests/data/symca_reference/`.

## The method

SymCA needs adj(E) and det(E) of the scaled elasticity matrix E. Its entries contain flux
and concentration ratios (J/J, S/S), so E is a matrix of rational functions. The old code
(custom Bareiss + n² adjugate minors) produced deeply nested fractions, and cleaning those
up was the real cost, in maxima as well as in sympy (chain12: sympy `cancel` 1775 s, maxima
36 s).

`laplace_f3`:

1. **Row-clear (`row_clear`).** Multiply each row of E by the LCM of its denominators:
   P = D_r·E has polynomial entries in ZZ[ec…, J…, S…].
2. **Invert P (`invert_P`) by memoised sparse Laplace expansion.** Expand each determinant
   along the sparsest row or column of the current submatrix. All n² cofactors and det(P)
   share one minor cache. E is very sparse, so the cache stays small (chain20: 3109 minors)
   and no fraction ever appears. The results stay ring elements (no conversion to sympy).
3. **Map back in the ring (`map_back`).** adj(E) = adj(P)·D_r / ∏r, det(E) = det(P) / ∏r.
   Every row factor r is a single term (1, a flux or a species; checked on chain12,
   branched5, moiety2 and branched10). Each entry is kept as a pair (polynomial numerator,
   single-term denominator). gcd(polynomial, term) is itself a term, so reducing a pair
   needs only exponent minima and one integer gcd, **no multivariate GCD**.
4. **`solve_dep` in the ring (`solve_ring`).** The dependent coefficients
   `scaled_k0 · j_cci` and `scaled_l0 · s_cci` are formed with the same pairs. The
   denominators of `scaled_k0`/`scaled_l0` are single terms too (checked). Sums use the
   monomial LCM, then one reduction. The conversion to sympy expressions (`to_sympy`)
   happens only here, once.
5. **Reduce each control coefficient (`internals_f1` with `FAST_NORMAL`).** Every control
   coefficient is N / D over the common denominator D. Factor D **once** for the whole
   model; it has always come out irreducible so far (degree 7 to 19). Then divide each N
   exactly by D's factors as far as that goes. What remains has no common polynomial factor.
   Apply `cancel()`'s own normalisation (integer content, positive leading coefficient of
   the denominator, generators ordered with `sympy.polys.polyutils._sort_gens`) **without**
   running a GCD. That gives the same normal form as maxima.

Earlier variants, all with identical results:
- `laplace_f2` = steps 1, 2 and 5, but `map_back` and `solve_dep` in sympy with `cancel()`
  per entry (n² + 1 and m·n multivariate GCDs).
- `laplace_f1` = like f2, but step 5 ends with a full `cancel()` per coefficient.
- `laplace` = the old `cancel()` per coefficient everywhere (chain20: 144 s of 149 s in
  `simplify`).

**Moiety models** (moiety2/6/8/14): after `fix_expressions`, species remain in the
denominators of the expressions, so step 5 sees non-polynomial input and falls back to
`cancel()` per coefficient. The results are still identical to the references, but this is
the slow path. This links to subpoint 1.5 (multi-moiety `fix_expressions`).

## Correctness

- **13 references** (`psctb/tests/data/symca_reference/`): `laplace_f3` is string-identical
  on all of them (`results/f3_all.jsonl`).
- **branched6:** compared with the session-1 maxima benchmark output
  `old_bench/maxima_res/branched6.maxima.res` (same model file, float fix applied,
  `internal_fixed=True`): identical on all 280 numerators, the common denominator and the
  block (`compare_res.py run branched6`). That benchmark format was validated first:
  `branched5.maxima.res` is identical to the committed branched5 reference (all 204
  numerators, denominator, block).
- **Numeric check** against pysces (`numeric_bad = 0`) on every completed run, including
  chain20 (no maxima result).

## Timings

`do_symca` wall time in seconds. "n" = size of E. Single-threaded BLAS, nice 19, 7 GB memory
cap per run. "–" = not run. The f3 column is the recommended method.

| model | n | maxima | old sympy `cancel` | `laplace` | `laplace_f2` | **`laplace_f3`** | f3 vs maxima | ref match | peak MB (f3) |
|---|---|---|---|---|---|---|---|---|---|
| example_model | 3 | 1.2 | – | – | 0.11 | **0.10** | 12x | identical | 293 |
| lin4_fb | 4 | 3.3 | – | – | 0.14 | **0.12** | 28x | identical | 293 |
| JoesModel | 5 | 4.6 | – | 0.31 | 0.23 | **0.17** | 27x | identical | 293 |
| lin5_hill | 5 | 6.0 | – | – | 0.20 | **0.15** | 40x | identical | 293 |
| branch_cycle | 7 | 10.3 | – | – | 1.61 | **0.91** | 11x | identical | 294 |
| chain8 | 8 | 14.9 | – | – | 0.59 | **0.36** | 41x | identical | 293 |
| branched4 | 9 | 18.3 | 9.0 | 5.88 | 3.54 | **2.04** | 9x | identical | 295 |
| chain10 | 10 | 26.4 | 3.4 | – | 1.08 | **0.65** | 41x | identical | 294 |
| chain12 | 12 | 41.3 | 1775 | 4.41 | 2.11 | **1.14** | 36x | identical | 295 |
| branched5 | 12 | 132.9 | – | > 1800 | 37.7 | **22.9** | 5.8x | identical | 537 |
| moiety2 | 7 | 11.8 | – | 2.92 | 2.74* | **2.13*** | 5.5x | identical | 295 |
| moiety6 | 7 | 15.9 | – | – | 2.81* | **2.11*** | 7.5x | identical | 295 |
| moiety8 | 9 | 32.0 | – | – | 7.12* | **5.70*** | 5.6x | identical | 298 |
| branched6 | 14 | 472† | > 600 | – | 124 | **79** | ~6x† | identical (vs .res) | 1978 |
| chain20 | 20 | > 600 | > 600 | 148.7 | 11.7 | **8.2** | > 70x | no maxima; values OK | 310 |
| moiety14 | 15 | > 600 | > 600 | 65.6 | – | – | – | no maxima; values OK | – |
| branched10 | 19 reactions | > 600 | > 600 | > 1800 | stopped at 54 min; rerunning | running | – | – | – |

\* Moiety models take the `cancel()` fallback in step 5 (non-polynomial input).
† Session-1 benchmark (`old_bench/`), `do_symca` part only, measured differently from the
reference runs (branched5 in that benchmark: 98 s `do_symca`, 267 s total, vs 133 s in the
reference run). So the branched6 ratio is approximate: 6x on the benchmark's numbers, about
8x scaled to the reference runs. The "old sympy `cancel`" and maxima timeouts for moiety14,
chain20 and branched10 also come from the session-1 benchmarks. The f1 column was dropped:
f1 was slower than f2 on every model, and on JoesModel and branched4 even slower than plain
`laplace` (see `results/f1_small.jsonl`).

Stage split, larger models (s):

| model / method | row_clear | invert_P | map_back | solve_dep (`simplify` / `solve_ring` + `to_sympy`) | internals_f1 (of which factoring D) | do_symca |
|---|---|---|---|---|---|---|
| chain20 f2 | 0.008 | 0.32 | 3.3 | 2.5 | 4.3 | 11.7 |
| chain20 f3 | 0.010 | 0.06 | 0.01 | 0.005 + 0.86 | 6.3 | 8.2 |
| branched5 f2 | 0.009 | 0.39 | 4.4 | 12.2 | 17.5 (12.0, degree 10) | 37.7 |
| branched5 f3 | 0.011 | 0.06 | 0.12 | 0.02 + 1.7 | 19.0 | 22.9 |
| branched6 f2 | 0.010 | 1.08 | 13.2 | 39.8 | 62.6 (44.4, degree 11) | 124 |
| branched6 f3 | 0.012 | 0.24 | 0.20 | 0.06 + 5.2 | 67.4 (47.9, degree 11) | 78.8 |
| branched10 f2 | 0.018 | 54.2 | 967 | 3125 (29×19 matrix, 34 M ops) | **MEMORY** (7 GB cap) | – |
| branched10 f3 | 0.021 | 5.9 | 5.7 | 2.3 + **321** | **MEMORY** (7 GB cap) | – |

branched10 (cache of 65 828 minors, 51 generators): both runs ran out of memory in
`internals_f1` before the factoring of the common denominator was logged, i.e. in the
polynomial check (`together`/`fraction` on every entry), the conversion into the ring
(`from_expr`) or `factor_list` itself. Which one needs sub-stage logging (see "Further
possible improvements"). f3 reached that point after 5.6 min, f2 after 71 min.

In f2, `invert_P` includes the conversion of all n² cofactors to sympy. In f3 it doesn't,
so branched10's `invert_P` drops from 54 s to 5.9 s.

**Overnight run, committed module (method `module`, 16 GB cap, no time limit, 14–15 Dec):**
branched10 ended **MEMORY at 15.6 GB peak, at 03:25**. Stages: `invert` 9.5 s, `solve_dep`
285.6 s (includes the `to_sympy` conversion), `fix_expressions` 102.6 s. In
`make_internals_dict` the conversion into the ring was cheap: D has 12 544 terms, degree 19,
51 generators (4.2 s), all 551 numerators in 45.9 s at 2.2 GB. **Then `factor_list(D)` ran
from ~23:13 for about 4 h 10 min and grew from 2.2 GB to the 16 GB cap.** So the bottleneck
on large branched models is factoring the common denominator alone; everything before it
takes under 9 min. This makes improvement 2 below (avoid the full factorisation) the
priority for the "further improvements" subpoint. Log: `logs/err.branched10.module.txt`,
result: `results/module_large.jsonl` (no `.res`, since do_symca didn't finish).

## Scaling

- **Chains:** clear. maxima: chain8 → chain12 = 14.9 → 41.3 s, chain20 > 600 s.
  `laplace_f3`: 0.36 → 1.14 s, chain20 8.2 s. The gap widens with size.
- **Branched series:** with f2 the gap narrowed (speed-up 5.2x → 3.5x from branched4 to
  branched5). With f3: branched4 → branched5 → branched6 = 2.0 → 22.9 → 79 s against maxima
  18.3 → 133 → about 472–640 s†. The speed-up stays at roughly 6–9x.
- **What dominates f3 now:**
  1. Factoring the common denominator once in `internals_f1`: 12 s at degree 10 (branched5),
     48 s at degree 11 (branched6). This grows fast with the degree. branched10 will show
     how far.
  2. Converting results to sympy expressions (`to_sympy`: `as_expr().expand()` per entry),
     and back again in `internals_f1` (`from_expr`): negligible up to branched6 (5 s), but
     321 s on branched10.

## Approaches that failed

- **`DomainMatrix.adj_det()` / `inv_den()` / cofactor-by-`det()` over ZZ[…].** These are fine
  up to chain12/branched4 (identical results, about 3.5–7 s). On chain20, branched10 and
  moiety14 they all hit the 7 GB memory cap: fraction-free elimination over a ring with 39–60
  generators swells badly in its intermediate results. The sparse Laplace expansion never
  builds those intermediates.
- **`DomainMatrix` over the fraction field ZZ(…)** (no row clearing): moiety14 454 s;
  chain20/branched10 over 600 s.
- **`cancel()` per entry** after a good inversion, in `map_back`, `solve_dep` and per
  control coefficient: this was the dominant cost in f2 and earlier (chain20 plain
  `laplace`: 144 of 149 s; branched10 f2: `map_back` 967 s). f3 removes all of it.

## Further possible improvements (not needed for 1.3)

1. **Keep the ring pairs through `make_internals_dict`.** Passing the pairs from
   `solve_dep` straight on would save the `to_sympy` → `from_expr` round trip (321 s on
   branched10). Expressions are then only built for the final CC objects. In the module
   this changes the interface between `solve_dep`, `fix_expressions` and
   `make_internals_dict`. Also test whether `as_expr()` without `.expand()` gives the same
   strings (it should already be expanded).
2. **Cheaper treatment of the common denominator (priority: branched10 spent > 4 h and
   > 16 GB in `factor_list(D)` alone, degree 19, 12 544 terms).** Factoring is the largest
   single item on branched models. Options to test: a squarefree decomposition plus a direct test
   whether D divides each numerator (enough if D is irreducible), a factoring cache keyed on
   the model, or skipping internal_fixed reduction when it doesn't change anything.
3. Rerun moiety14 with f3, and branched10 to completion. Optionally make `run2.sh`'s
   deadline adjustable during a run: killing `timeout` (coreutils 9.12) also kills its
   child.

## Side finding: evaluating `.value` is slow on large models (outside `do_symca`)

On branched6 (f2), `do_symca` finished after 124 s, but the run only ended about 20 min
later. All that remains after `do_symca` in `research.py` is the numeric check, which reads
`.value` for every control coefficient. The f3 run on branched6 shows the same.

**Cause** (from reading the code, not profiled yet), `psctb/analyse/_symca/ccobjects.py`:
- `CCoef._calc_value()` (line 387) evaluates every control pattern separately and sums the
  values.
- A `CPattern` stores `expression = numerator_term / common_denominator` (line 469), so each
  pattern carries the **full common denominator**.
- `CPattern._calc_value()` (line 479) calls `get_value(self._str_expression, subsdict)`:
  `str()` of the whole expression with sympy's printer (term ordering), then Python
  `compile`/`eval` of that string (`psctb/utils/misc/_misc.py:421`).
- So the common denominator (degree 11 and several hundred terms on branched6) is printed,
  parsed and evaluated once **per control pattern**: hundreds of coefficients times their
  patterns. Everything is cached once computed (`_str_expression_`), so the cost comes on
  first access.

**Impact:** every user who reads `.value`, prints the results or shows them as LaTeX
(`_repr_latex_` uses `.value`) on a large model. It is independent of the inversion method
and of maxima.

**Possible fix:** evaluate the common denominator once per CC block (it is shared through
`denominator_object`), evaluate each pattern's numerator term on its own, and divide. A
further step: evaluate through `lambdify` instead of `str` + `eval`. Expected cost:
milliseconds instead of minutes, but this still needs measuring.

**Not yet decided:** whether this fix belongs in task 1 (e.g. as an extra subpoint after
1.3) or comes later. It needs a profile to confirm the cause first.

## Decision needed

1. **Remove maxima** (recommended), or keep it as an optional backend. Every model maxima
   finishes (now including branched6) is reproduced exactly and 5.5–41x faster, and the
   advantage no longer shrinks on the branched series.
2. **1.3 implements `laplace_f3`** (steps 1–5 above). Improvements 1 and 2 above can come
   later as their own subpoint, after measuring branched10.
3. Whether **branched6 becomes a 14th reference** (gzipped, `slow` marker), built from
   `old_bench/maxima_res/branched6.maxima.res` into the reference JSON format.
4. Where the **`.value` fix** goes (task 1 or later).

## Notes

- Before the fix on 2026-12-14 evening, the `method` field in the JSON results said
  `"laplace"` for f1/f2 runs, because `main()` stripped the suffix before logging. The file
  names (`f1_*`, `f2_*`) identify those runs. f3 runs and later are labelled correctly.
- Tools: `run2.sh` (benchmark runner), `compare_res.py` / `run_cmp.sh` (comparison with the
  benchmark `.res` files), `analyse_log.py`, `verify_refs.py`, `issue9_repro.py`.
