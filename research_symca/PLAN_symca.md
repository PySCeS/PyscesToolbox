# Task 1: Fix symca matrix inversion & control-pattern expressions

## Context

Two problems in `psctb/analyse/_symca/`:

1. **Issue #9: wrong expressions with sympy ≥ 1.13.** Root cause found and reproduced (sympy
   1.14.0, JoesModel from the issue): since sympy 1.13, `Float(0.0) != 0` is `True`.
   `get_nmatrix()` builds N from numpy floats, so in `get_es_matrix_no_mca()`
   (`symca_toolbox.py:195`, `cond1 = nmat[row,col] != 0`) every entry counts as nonzero and the
   elasticity matrix becomes full (spurious `ecV5_S1`, `ecV4_S1`, …). The numeric values are still
   correct, because the spurious elasticities are 0 in pysces, but the expressions and control
   patterns are wrong. `Matrix(mod.kmatrix)` and `Matrix(mod.lmatrix)` (`_symca.py:170,177`) are
   Float matrices too.
2. **Maxima dependency / scalability.** `maxima_factor()` writes each expression to a temp file
   and runs `maxima --batch` with `factor()`. It is called for the common denominator, every
   numerator, and every `internal_fixed` ratio.

### Findings so far (scratch: `/tmp/claude-1000/s/867312634337/scratchpad/{cmp,big}/`)
- **Small models (≤ 10 reactions; 6 models, incl. 2 moieties, branches, a cycle):**
  `sympy.cancel` gives string-identical denominators, numerators, control patterns and
  `internal_fixed` groupings to maxima. The only difference is the sign of the `internal_fixed`
  blocks. It is 2–10x faster.
- **Larger models:** sympy.cancel is **not** faster.

  | model (reactions) | sympy.cancel | maxima |
  |---|---|---|
  | chain10 (10) | 3.4 s | 17.4 s |
  | branched4 (8) | 9.0 s | 16.5 s |
  | chain12 (12) | **1775 s** | **36 s** |
  | chain20 (20), moiety14 (15) | >600 s | >600 s |
  | branched10 (19) | >600 s | error (empty output) |
- **Cause:** the custom `det_bareis` (with `cancel` removed) and `adjugate_matrix` (n² separate
  Bareiss minors) are fast, but they produce exponentially nested, unsimplified fractions. That
  clean-up is what costs the time, in either backend.
- **Promising:** `DomainMatrix.from_Matrix(E).adj_det()` over a polynomial ring (`ZZ[ec…]`) gives
  chain12's whole adjugate and determinant, already simplified, in 0.9 s. With J/J and S/S ratios
  in E (fraction field `ZZ(…)`) it is much slower: moiety14 took 454 s, and chain20/branched10
  went over 600 s.

**Decisions made:** fix the float bug first. Investigate a new inversion before deciding about
maxima (timeboxed research subpoint). Normalise the sign of the `internal_fixed` blocks.
Multi-moiety `fix_expressions` is a separate subpoint. Tests go in `psctb/tests/`.

## Housekeeping (first actions after approval)
- Write memory:
  (a) a project memory listing tasks 1–4 with their status and a pointer in MEMORY.md;
  (b) a feedback memory: check every new test model for a valid steady state
  (`mod.doState()`, `mod.__StateOK__`) **and** nonzero steady-state fluxes/concentrations before
  using it. Why: moiety14 wasted two runs, first with no steady state, then with a zero flux.
- Write a copy of this plan as `PLAN_symca.md` in the repo root, not committed. **Switch to
  accept-edits mode before this step.**
- Create the branch `fix/symca-sympy` from `development`.

## Subpoints (one commit each, except research; wait for "continue" between them)

### 1.0 Capture maxima reference results (no library changes)
- With the float fix applied in-memory only (monkeypatch), run symca with maxima on all models
  maxima handles in reasonable time: the 6 small models plus chain8/10/12, branched4–6 and
  moiety6/8 if they finish. Check each model's steady state first (see the memory rule).
- Store one JSON per model in `psctb/tests/data/symca_reference/`: common denominator,
  numerators, `internal_fixed` blocks, values, maxima runtime. Store the models in
  `psctb/tests/data/models/`.
- This is the ground truth for 1.2–1.4 and for task 4.

### 1.1 Fix the sympy ≥ 1.13 Float comparison (issue #9)
- `symca_toolbox.py`: add a helper `_rationalise(matrix)` that applies
  `nsimplify(e, rational=True)` to every element. Use it in `get_nmatrix()`; use it in the
  `kmatrix`/`lmatrix` properties in `_symca.py`.
- Check that the comparisons in `substitute_fluxes`, the `det_bareis` pivot and `get_fix_denom`
  behave correctly with Rational inputs.
- Symca then works correctly on sympy ≥ 1.13, still with maxima. Verify: the JoesModel
  `ccS3_V1` numerator is `J_V1*ecV3_S1*ecV4_S2`; results match the 1.0 references.

### 1.2 Research: scalable inversion (timeboxed, scratch only, no commit)
Goal: an exact symbolic inversion whose cost stays reasonable up to about 20 reactions, without
simplifying huge raw expressions afterwards. Candidates, all benchmarked against the 1.0
references and maxima:
1. **Polynomial E:** the ratios come from the scaling `D_J⁻¹ K D_Ji` and `D_S⁻¹ L D_Si`. Rewrite
   the system so the matrix to invert has polynomial entries, e.g. invert the unscaled
   `[K | −ε_u L]` with integer K, L and polynomial unscaled elasticities `ε_u = D_J ε D_S⁻¹`, or
   clear the denominators with row/column diagonal scalings. Then rescale the result back into
   the scaled-elasticity form symca uses.
2. **Inverting it:** `DomainMatrix(...).adj_det()` over `ZZ[…]`, versus a fraction-free Bareiss
   with exact polynomial division at each step (via `Poly`/DomainMatrix elements).
3. Check that the final `fraction`/`expand` form (numerator and denominator groupings, control
   patterns) is **string-identical** to the references, including after `fix_expressions` and
   `internal_fixed`.
- Deliverable: a short findings report (timings table up to chain20/branched10/moiety14,
  correctness, recommended approach). **Then decide:** remove maxima, or keep it as an optional
  backend. 1.3/1.4 below are written for the "remove" outcome and get adjusted otherwise.

**Outcome (2026-12-14, user decisions):** report in `research_symca/FINDINGS_1.2.md`.
Maxima is **removed**. 1.3 implements **`laplace_f3`** (row-clear, memoised sparse Laplace,
map_back and solve_dep in the polynomial ring with single-term denominators, factor-once
internals with cancel()'s normalisation without GCD). Further improvements (keep ring pairs
through make_internals_dict; cheaper handling of the common denominator) come later as a
separate subpoint. The `.value` speed fix becomes subpoint 1.6. **branched6 becomes the 14th
reference**: full expressions (gzipped JSON, ~374 KB), converted from the session-1 maxima
benchmark output `research_symca/old_bench/maxima_res/branched6.maxima.res`, with a `stress`
test marker (outside the normal levels) because of its run time. File size is no concern;
no checksums. Whether `stress` stays separate from `slow` is reconsidered after the 1.6
benchmarks.

### 1.3 Implement the chosen inversion; replace/demote maxima — DONE (`042fd78`)
- Replace `invert`/`det_bareis`/`adjugate_matrix`/`maxima_factor` with the chosen approach. Add
  `simplify_expression()` (sympy, elementwise) where any clean-up is still needed. Remove the
  `path_to` arguments, `subprocess` and the temp files.
- `_symca.py:do_symca`: add a helper that normalises the sign (negate the denominator and
  numerators if the denominator evaluates negative), used for both `cc_results` and the
  `internal_fixed` blocks.
- Verify: all 1.0 references match as strings; issue #9 script; timings recorded.

### 1.4 Remove maxima config & docs (if maxima is removed) — DONE (`fc79930`)
- `psctb/utils/config.py`: remove `maxima_path`, the maxima lookup and `PathFinder` (check for
  other users). Keep `platform`/`stdout` (used at `_misc.py:714`). Old ini files with
  `maxima_path` must load without a warning. Drop `ConfigReader.get_config()` in
  `_symca.py:44` if it is no longer needed.
- Remove the maxima sections from `README.md`, `README.rst` and
  `documentation/source/installation.rst`. Set `sympy>=1.13` in `requirements.txt` and
  `packaging/conda/meta.yaml` (`setup.py` belongs to task 3).
- Verify: symca runs with maxima hidden from PATH, with no warnings.

### 1.5 Multi-moiety `fix_expressions` (investigation, then fix) — DONE (`282910f` code, `f7461d8` refs)
Outcome: option (A) polynomial throughout (`research_symca/FINDINGS_1.5.md`).
- Symptom: in moiety2 (ATP/ADP and NAD/NADH), the common denominator still holds species in
  denominators (`…/(ATP*NADH) − …/(ATP*NAD)`). `get_fix_denom` builds one product over all
  dependent rows, which seems to assume a single moiety. `get_fix_denom_jannie` is an unused
  alternative and lacks `@staticmethod`.
- Present the analysis before changing code; this may come for free with 1.2's polynomial
  formulation. Verify: single- and no-moiety references are unchanged; moiety2 gets a polynomial
  denominator and matching values.

### 1.6 Fast `.value` evaluation of CC objects — DONE (`b9e9dfc`)
- `ccobjects.py`: every `CPattern` holds the full common denominator, and `_calc_value`
  does `str()` + `eval` of the whole expression per pattern (about 25 min on branched6).
  Profile first, then evaluate the denominator once per block and each pattern's numerator
  on its own (possibly via `lambdify`). Values must stay identical within float tolerance.
- Outcome: 96% of the time was `str()` of each pattern's full expression. Patterns now
  evaluate numerator and shared denominator separately; legacy scans evaluate the
  denominator once per point. branched5 `.value` 194 s → 1.1 s, branched6 ~25 min → 3.5 s.

### 1.7 Further improvements
- **Cheaper handling of the common denominator D** (priority): avoid the full
  `factor_list(D)` in `make_internals_dict`. branched10 ran out of memory (15.6 GB) after
  ~4 h there, while everything before it took < 9 min (`research_symca/FINDINGS_1.2.md`).
- Keep (numerator, denominator) ring pairs through `make_internals_dict` instead of
  converting to SymPy expressions first (branched10: `to_sympy` 321 s).
- Sub-stage logging inside the internals step (polynomial check / from_expr / factoring),
  so a long run shows where it is.
- Targets: branched10 and moiety14 (no references; values checked against pysces).
- **`is_linear()`** (`psctb/utils/misc/_misc.py:333`) compares the first and last step with
  exact float equality, so e.g. `np.linspace(1, 6, 12)` is classified as a log range and the
  fast parameter scan (`CCoef._valscan`/`_perscan`) silently runs log-spaced points. Compare
  the steps with a relative tolerance; check other users of `scanner_range_setup`.
- `slow`/`stress` test markers: **DECIDED 2026-12-15**: branched5 → `slow`, branched6 →
  `stress` (after 1.6: branched5 do_symca ~16 s, branched6 ~55 s; `.value` no longer
  matters). Implemented in task 4 only, nothing in 1.7.
- **Commit split (user, 2026-12-15):** items D handling + ring pairs + sub-stage logging =
  one commit; branched10/moiety14 targets = own commit; `is_linear` = own commit.
- **After 1.7:** merge `fix/symca-sympy` into `development` (user does remote steps), then
  task 2.

## Test layout decision (prepares task 4)
- Tests go inside the package: `psctb/tests/` (`__init__.py`, `conftest.py`), with data in
  `psctb/tests/data/{models,symca_reference}/`, so the tests run against an installed package.
- Task 4 adds `psctb/test.py` modelled on `pysces/PyscesTest.py`:
  `psctb.test(lvl=2, std2file=False, args=None)` with marker levels (e.g. `basic`, `model`,
  `slow` for the large models), calling `pytest.main`. It raises RuntimeError on failure; pytest
  goes in an optional `test` extra.
- Task 3 must ship `psctb/tests/data/**` as package data. Tests write output to a `tmp_path`
  output dir, never into the installed package. A fixture asserts steady state and nonzero fluxes.

## Critical files
- `psctb/analyse/_symca/symca_toolbox.py`: `get_nmatrix`, `det_bareis`, `adjugate_matrix`, `invert`, `maxima_factor`, `solve_dep`, `make_internals_dict`, `fix_expressions`, `get_fix_denom`
- `psctb/analyse/_symca/_symca.py`: `kmatrix`/`lmatrix`, `do_symca`
- `psctb/utils/config.py`, `README.md`, `README.rst`, `documentation/source/installation.rst`, `requirements.txt`, `packaging/conda/meta.yaml`

## Verification (each subpoint)
- A comparison script against the 1.0 reference JSONs: string equality of the expressions,
  `CCoef.value` against pysces `mod.cc*`, and the sum of the control patterns.
- The issue #9 script: expected numerator `J_V1*ecV3_S1*ecV4_S2`.
- `ruff check`/`ruff format` on changed code (line-length 90, single quotes).
- Python is `~/.virtualenvs/pydev314/bin/python` in the sandbox. Long benchmarks run in parallel
  (8 cores), each with a timeout.
