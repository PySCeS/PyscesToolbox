# 1.7 commit A: cheaper handling of the common denominator D

Probe: `d_probe.py [--no-factor] MODEL…` (patches `polynomial_inverse._reduce_over`).
Raw results: `logs/err.dprobe_small.txt`, `results/dprobe_{mid,b6,b10}.jsonl`.

## Method

1. **Irreducibility certificate.** Restrict D to a random line x_i = a_i + b_i t (integers up
   to 1e6), get the univariate D(t) by exact evaluation at deg+1 points and Newton
   interpolation, factor it over Q. If deg D(t) = deg D and D(t) is irreducible, D is
   irreducible (any D = A·B restricts to A(t)·B(t) with the full degrees). Not certified →
   fall back to `factor_list(D)`.
2. **If D is irreducible**, N/D reduces only if D | N. Cheap filter first: total degree and
   the degree in every variable must be ≥ D's; only then exact `divmod`.

## Results (all string-identical to the current `_reduce_over`)

| model | D terms/deg/gens | factor_list(D) | line test | old reduce | new reduce |
|---|---|---|---|---|---|
| chain12 | 13/11/23 | 0.26 s | 0.01 s | 6.1 s | 0.05 s |
| branched4 | 63/7/22 | 0.66 s | 0.00 s | 13.0 s | 0.17 s |
| moiety8 | 32/10/36 | 1.6 s | 0.01 s | 29.9 s | 0.18 s |
| branched5 | 296/10/31 | 11.6 s | 0.01 s | 11.9 s | 1.0 s |
| chain20 | 21/19/39 | 2.6 s | 0.06 s | 11.5 s | 0.35 s |
| moiety14 | 56/16/60 | 19.8 s | 0.02 s | 75.7 s | 0.53 s |
| branched6 | 703/11/35 | 46.9 s | 0.01 s | 47.0 s | 4.8 s |
| branched10 | 12 544/19/51 | > 4 h, OOM 15.6 GB | 0.24 s | — | 601.9 s |

- D irreducible in 15 of 16 models; only **moiety2** is reducible (10 terms deg 5 × 4 terms
  deg 2; factor_list 0.09 s), where the line test correctly says "not irreducible".
- In every irreducible case the degree filter rejects **every** numerator: no division is
  ever needed. In the old code most of the time went into failing `divmod`s, not
  `factor_list` (moiety14: 75.7 s vs 19.8 s).
- **branched10:** the factorisation problem is gone (0.24 s), but the 601.9 s are entirely
  the conversion back to sympy (`num.as_expr().expand() / den.as_expr().expand()` × 551).
  Peak RSS 2.3 GB. Next: measure the conversion (ring pairs, no `.expand()`, cheaper
  expression building).

## Conversion between the ring and sympy (2026-12-16)

Probe: `conv_probe.py [--sample K] MODEL…`. It wraps `polynomial_inverse._to_expr` (used by
`invert` and `solve_dep`) to time `as_expr()` and `expand()` separately, times
`fix_expressions`, and replaces `_reduce_over` with a probe that receives exactly what
`make_internals_dict` passes, then aborts `do_symca`. Raw results:
`results/conv_{small,mid,b10}.jsonl`, logs `logs/err.conv_*.txt`.

Variants of the reduced expression num/D, compared by `str()` with the current code:

- **V0** (current): `num.as_expr().expand() / den.as_expr().expand()`, per numerator.
- **V1**: `num.as_expr() / denominator`, no `expand()`; reuses the sympy D that was passed in.
- **V2**: `numerator / denominator`, both as passed in (valid when nothing divides out).

### Results

`to_expr` = all `_to_expr` calls in `invert` + `solve_dep`; V0/V1/V2 = the 551 (or n)
numerator/D expressions in `_reduce_over` (D already in the ring).

| model | numerators / terms | to_expr as_expr | to_expr expand | fix_expr | from_expr | V0 | V1 | V2 |
|---|---|---|---|---|---|---|---|---|
| chain12 | 276 / 838 | 0.03 s | 0.07 s | 0.00 s | 0.01 s | 0.03 s | 0.00 s | 0.00 s |
| branched4 | 117 / 1 661 | 0.04 s | 0.11 s | 0.05 s | 0.02 s | 0.07 s | 0.01 s | 0.00 s |
| moiety2 | 98 / 800 | 0.02 s | 0.04 s | 0.01 s | 0.01 s | 0.02 s | 0.00 s | 0.00 s |
| moiety8 | 162 / 1 328 | 0.05 s | 0.10 s | 0.01 s | 0.03 s | 0.09 s | 0.01 s | 0.00 s |
| branched5 | 204 / 11 388 | 0.45 s | 1.03 s | 0.55 s | 0.19 s | 0.65 s | 0.05 s | 0.00 s |
| chain20 | 780 / 3 422 | 0.22 s | 0.50 s | 0.00 s | 0.12 s | 0.38 s | 0.03 s | 0.00 s |
| moiety14 | 450 / 6 356 | 0.34 s | 0.77 s | 0.03 s | 0.22 s | 0.52 s | 0.04 s | 0.01 s |
| branched6 | 280 / 32 212 | 1.47 s | 3.31 s | 1.45 s | 0.67 s | 3.53 s | 0.22 s | 0.01 s |
| branched10 | 551 / 1 044 776 | 74.0 s | 217.8 s | 102.2 s | 41.0 s | 46.1 s | 6.4 s | 0.07 s |

branched10: V0/V1/V2 measured on the first 50 numerators only (all 50 string-identical);
extrapolated to 551: V0 ≈ 508 s (cf. 601.9 s in the d_probe run), V1 ≈ 70 s, V2 ≈ 0.8 s.
`den.as_expr()` takes 0.78 s, so rebuilding D per numerator alone is ≈ 430 s. Numerator
`as_expr` 65.6 s, `expand` 77.1 s in total. Peak RSS 2.4 GB; probe total 947 s.

**branched10 time budget after commit A (estimate):** `_to_expr` 292 → 74 s (A1),
`fix_expressions` 102 → 0 s (skip), reduce ≈ 600 → 41 s `from_expr` + ~1 s (A3).
Remaining conversion ≈ 115 s; ring pairs (A5) could save at most `from_expr` (41 s) plus
possibly part of the 74 s, at the cost of a refactor across `_symca.py`. Recommendation:
defer A5.

(example_model: everything 0.00 s.)

Correctness, in every model above:

- `num.as_expr()` already **equals** the numerator that was passed in (`==`), for every
  numerator; `den.as_expr()` equals the passed-in D. So the `expand()` after `as_expr()` never
  changes anything: `expand()` is ~2/3 of `_to_expr`'s time, for nothing.
- V1 and V2 are **string-identical** to V0 for every numerator.

### Interpretation

- The current code converts D (a 12 544-term polynomial on branched10) from the ring back to
  sympy and expands it **once per numerator**, 551 times, although the result equals the D it
  was given. Together with the redundant `expand()` of each numerator, this explains the
  conversion cost; V2 does no conversion at all.
- Valid for V2: no numerator is divided by D or a factor of it. After the content/sign
  normalisation, the expression only changes if the integer content of num and D shares a
  factor or D's leading coefficient is negative; that is checked in the ring (cheap) and only
  then does the code fall back to converting.
- "Keep ring pairs through `make_internals_dict`": with V2 the only cost left of the round
  trip sympy → ring is `from_expr` (needed for the degree filter and the content check), at
  most 0.67 s outside branched10. Ring pairs would remove that and the conversion in
  `solve_dep`, but the CCoef objects need sympy expressions anyway, so one conversion per
  numerator stays. See branched10 for whether the larger refactor pays off.

## Commit A design (DRAFT, not implemented)

All changes in `psctb/analyse/_symca/polynomial_inverse.py` unless stated. The public
interface (`invert`, `solve_dep`, `make_internals_dict` and their return values) stays the
same; output must stay string-identical to all references.

### A1. `_to_expr`: no `expand()`

`num.as_expr() / den.as_expr()`. A ring element's `as_expr()` is a sum of
coefficient × power products, i.e. already expanded; the probe found `expand()` never changed a
numerator. Saves ~2/3 of the conversion time in `invert`/`solve_dep`.

### A2. Irreducibility certificate for D (`_line_irreducible(den)`)

Port of `d_probe.line_irreducible`: restrict D to a line x_i = a_i + b_i t with integer
a_i, b_i from a **fixed-seed** `random.Random` (results reproducible), evaluate exactly at
deg D + 1 points, Newton-interpolate, `factor_list` the univariate polynomial over QQ.
Returns True only if deg D(t) = deg D and D(t) is irreducible and square-free; otherwise
None after 2 tries ("not certified"). Sound in one direction only, which is the one we
need: D = A·B (both non-constant) restricts to A(t)·B(t) with full degrees whenever the line
keeps the total degree, so "True" is never wrong; "None" just means the fallback.
Integer content is not a factor here; it is handled by the content normalisation as now.

### A3. `_reduce_over` restructured

```
ring, den, nums = to ring (as now; non-polynomial or symbol-free → _canon fallback as now)
factors = [(den, 1)] if _line_irreducible(den) else den.factor_list()[1]
for each (numerator_expr, num):
    if num == 0:                      keep current result: 0 (grouped under denominator 1)
    divided = False
    for factor, multiplicity in factors:
        repeat multiplicity times:
            if not _may_divide(num, factor): break    # per-variable + total degree filter
            q, r = divmod(num, factor); if r: break
            num, d = q, d.exquo(factor); divided = True
    c = gcd(content(num), content(d)); sign = d.LC < 0
    if not divided and c == 1 and not sign:
        expr = numerator_expr / denominator          # V2: no conversion at all
    else:
        normalise as now; expr = num.as_expr() / (denominator if d == den else d.as_expr())
```

- The irreducible path is the common case (15 of 16 models); there every numerator is
  rejected by the degree filter, so the loop costs only `from_expr` + the filter.
- The reducible path (moiety2) uses `factor_list` as now, plus the degree filter per
  factor (avoids the failing `divmod`s that dominated the old cost).
- `make_internals_dict` keeps building `expr` and taking `fraction(expr)` exactly as now, so
  sympy's own auto-simplification of `n / D` is unchanged (V2 was string-identical
  including that step; the `fraction` cost is negligible).
- D's sympy form is never rebuilt per numerator (the main branched10 cost).

### A4. Sub-stage logging

`logger = logging.getLogger(__name__)` in `polynomial_inverse.py`; one message per stage
with time and sizes: row clearing, Laplace expansion (n, cached minors, det terms), map
back, `solve_dep` (dependent rows), reduce (from_expr time, D terms/degree/gens, line test
result and time, `factor_list` if used, number of divisions). Silent by default (no
handler is installed by psctb); a user sees it with
`logging.basicConfig(level=logging.INFO)`. **Open: INFO or DEBUG level?**

### A5. Ring pairs through `make_internals_dict`

**Deferred, decide after branched10.** It would remove `from_expr` in `_reduce_over` and let
`fix_expressions` work in the ring, but needs `fix_expressions` and `_positive_denominator`
in `_symca.py` to accept pairs, and CCoef still needs one sympy expression per numerator.
Worth it only if, after A1, `to_expr` + `fix_expressions` + `from_expr` are still a large
share of branched10's time.

### Small optional extra

`fix_expressions` (`symca_toolbox.py`) multiplies every numerator by `den(cd)` and
expands, also when `den(cd) == 1` (all models without moieties): skip the loop then
(branched6 1.45 s; branched10 see table). Output unchanged.

### Verification

- `run_verify.sh` on all references except branched5/6: IDENTICAL (blocks up to sign) +
  values; then branched5 and branched6 once before commit (memory rule: they are slow).
- `d_probe.py` / `conv_probe.py` style check that the line test agrees with
  `factor_list` on all 16 models (already done for the probe version; repeat with the
  library version).
- A constructed reducible D with a numerator that IS divisible (no model has one), to test
  the division and fallback-conversion branch, e.g. via a unit call of `_reduce_over`.
- branched10 end-to-end `do_symca` time and peak RSS (values against pysces = commit B).

Commit A committed as `8ab280c`; `__all__` typo fix `5841f3d`.

# 1.7 commit B: branched10/moiety14 targets and the time outside polynomial_inverse

Scripts: `b_profile.py [--cprofile N] MODEL` (timers around every SymcaToolBox step called
by do_symca, object counts, optional cProfile), `fix_probe.py MODEL…` (what
`fix_expressions` receives), `b_proto.py [--ring] [--lazy] [--no-values] MODEL…`
(prototypes as monkeypatches + `verify_module.verify`). Logs `logs/err.bprof_*`,
`logs/err.bproto_*`.

## Where the time goes (after commit A)

branched10, `b_profile.py` (no cProfile):

| step | time |
|---|---|
| invert | 7.3 s |
| solve_dep (incl. 74 s ring → sympy) | 76.8 s |
| **fix_expressions** | **258.0 s** |
| _positive_denominator (2 calls) | 2.4 s |
| **spawn_cc_objects** (2 calls: cc_results + 1 block; 1 102 CCoef, **2 089 552 CPattern**) | **166.1 s** |
| make_internals_dict (incl. 43 s sympy → ring) | 51.9 s |
| total do_symca | 562.8 s, peak RSS 2.4 GB |

1. **fix_expressions.** Commit A's early return ("nothing to clear") only applies to the
   linear chains (chain8/10/12/20, lin4_fb, lin5_hill). In all branched and moiety models
   D and the entries carry single-term denominators (`fix_probe.py`): products of fluxes
   (branched: `J_R0*J_R1*J_R2*J_R3*J_R4`) and/or moiety species (`ADP*NADH`), with numeric
   factors (`2*ADP*J_R5`). Every entry is then multiplied and `expand`ed in sympy.
   **Commit A's message and comment ("no moieties") are inaccurate**: correct in commit B.
2. **CPattern creation.** `CCoef._set_control_patterns` makes one CPattern per numerator
   term, and each builds `term / D` as a sympy expression in `__init__` (Mul flatten with
   the full D). That expression is only used for `latex_expression`, `__repr__` and
   arithmetic; values use numerator and D separately since 1.6.

## Prototypes (`b_proto.py`)

- **--ring**: clear the denominators in the ring, inside `solve_dep`, before the
  conversion to sympy. Each entry is a pair (num, single-term den); den(cd) is a single
  term (from `fraction` of the cd expression, so identical to what fix_expressions uses);
  num · den(cd) / den is `num.mul_term(q)` when den divides den(cd) (exponents and integer
  coefficient), otherwise fall back to the sympy expand for that entry. fix_expressions
  then just returns the stored expanded num(cd).
- **--lazy**: `CPattern.expression` becomes a property built on first access.

Results (both flags): **all 14 references IDENTICAL** (blocks up to sign), values OK,
**0 fallbacks** in every model.

| model | do_symca now | prototypes | fix_expressions | spawn_cc_objects |
|---|---|---|---|---|
| branched5 | 3.6 s | 1.15 s | 1.5 → 0 s | 1.05 → 0.14 s |
| branched6 | 11.2 s | 3.0 s | 4.6 → 0 s | 3.6 → 0.12 s |
| branched10 | 562.8 s | **152.6 s** | 258 → 0 s | 166 → 7.6 s |

**branched10: all 551 control coefficient values match pysces** (`numeric_bad` 0; first
value check of branched10 ever). moiety14 values were checked in 1.5 (21.4 s then).

Remaining branched10 time with the prototypes (~153 s): ring → sympy in solve_dep ~74 s,
sympy → ring in make_internals_dict ~43 s; both are the "ring pairs" item (A5).

## New finding: `.value` of all CCs on branched10 takes 235 s

`CCoef.value` sums the values of its control patterns, each evaluated with `eval` of its own
numerator string (1.6 design: numerator and D separately). With ~1 M patterns that is
235 s for all 551 values (branched6: 3.6 s). Options: evaluate the CC's numerator as one
string (one eval per CC; pattern values only on demand), or compile/lambdify. Floating
point sums would then differ in the last digits from the pattern sums. Not part of the
1.7 plan; for the user to decide.

## Commit B design (DRAFT, not implemented)

- **B1. Clear denominators in the ring.** `polynomial_inverse.invert` keeps det(E) as a
  pair in `PolynomialInverse` (new field); `solve_dep` multiplies every entry by den(cd)
  in the ring (sympy fallback per entry if not divisible) and returns the cleared
  numerators and the cleared common denominator. `_symca.do_symca` no longer calls
  `fix_expressions`; `SymcaToolBox.fix_expressions` is removed (its docstring's moiety
  explanation moves to `polynomial_inverse`). **Semantic change:** `Symca.CC_i_num`
  becomes the independent rows *after* clearing, i.e. the same numerators as in
  `cc_results` (undocumented attribute, only assigned; keeping the old form would cost a
  second conversion of most rows).
- **B2. Lazy `CPattern.expression`.**
- **B3. Targets:** branched10 and moiety14 values against pysces (done for branched10 in
  the prototype). Open: add `branched10.psc`/`moiety14.psc` to `psctb/tests/data/models`
  for task 4 (value-only checks, `stress` marker)?
- Commit message corrects commit A's "no moieties" wording.
- Not in B unless decided: A5 ring pairs (~117 s on branched10), `.value` speed (235 s).
