# 1.5 Findings: `fix_expressions` and moiety models (2026-12-15)

Scripts: `moiety_probe.py` (where species sit in denominators, before/after the fix),
`moiety_fix.py` (prototype: patched `fix_expressions`, compared with the references).
Runner: `sh run_py.sh MEM_GB LOGNAME SCRIPT.py MODELS…`.

## What happens now

- After `solve_dep`, the only species in any denominator are the **dependent** species
  (moiety6/8: ADP; moiety2: ADP and NADH), each to the first power. The denominator of the
  common denominator is exactly their product (times flux symbols and integers), so
  multiplying by it alone makes every numerator and the common denominator polynomial
  (lcm of all denominators == den(common denominator) on every model probed).
- `fix_expressions` then divides everything by `get_fix_denom` = the product of all
  independent species in the dependent rows of L times all dependent species (ADP·ATP,
  or ADP·ATP·NAD·NADH). Nothing is divisible by it, so this **puts species back into the
  denominators**: `…/ATP` (moiety6/8), `…/(ATP*NADH)` and others (moiety2). This happens
  in **every** model with a moiety, not only with several moieties. It is not a
  mathematical error but a presentation choice (`ε/S` form, see the moiety1 section below);
  the maxima references have exactly this form.
- `do_symca` calls `fix_expressions` again per `internal_fixed` block. The blocks are
  polynomial before that call, and the division makes them non-polynomial again.
- The results are still correct numerically (values match pysces), but
  `make_internals_dict` gets non-polynomial input and takes the slow `cancel` fallback.
- Models without a moiety: `fix_denom = 1`, so only the multiplication runs; unaffected.
- `get_fix_denom_jannie` is unused (and lacks `@staticmethod`).

## Prototype: multiply by den(common denominator) only, no division

| model | species in dens | vs reference | blocks | values | do_symca now → prototype |
|---|---|---|---|---|---|
| moiety2 | none | strings differ, **algebraically equal (all 98)** | 4 = 4, same members | OK | 1.71 → 0.57 s |
| moiety6 | none | strings differ, algebraically equal (98) | 1 = 1 | OK | 1.74 → 1.10 s |
| moiety8 | none | strings differ, algebraically equal (162) | 1 = 1 | OK | 4.70 → 2.98 s |
| moiety14 | none | no reference | 1 | OK | 50.9 → 28.5 s |
| JoesModel, branch_cycle, chain8, lin4_fb | none | **string-identical** | same | OK | unchanged |

"Algebraically equal": `new_num*ref_den - ref_num*new_den` expands to 0 for every CC.

**Why the moiety references are not string-identical to the prototype:** the maxima
references themselves have species in their denominators, in the same form as the current
code (moiety6: `…*ecR5_S5/ATP - …`; moiety2: in the common denominator, the numerators and
3 of the 4 `internal_fixed` blocks; checked with `ref_dens.py`). In 1.3 the current code
reproduced maxima exactly, `/ATP` included. maxima's `factor()` left the `get_fix_denom`
division as it was. The prototype differs only because it no longer divides.

## Small example: `moiety1`

Model `models/moiety1.psc` (research only), mass action, R1 and R2 reversible:

    R1: X0 + S1 = S2 + S3
    R2: X4 + S2 = S1 + X5
    R3: S3 = X6

Moiety S1 + S2 (S1 dependent, `L` row for S1 = `[0, -1]`). Steady state OK: J = 0.8226 for
all three reactions, S1 = 1.166, S2 = 0.8343, S3 = 0.8226. All 18 CC values match pysces
with both the current code and the prototype. Script: `moiety_explain.py moiety1`; LaTeX:
`moiety_latex.py moiety1 results/moiety1_latex.md`.

**Step by step**

1. The scaled `L` row for S1 is `-S2/S1`. The S2 column of the elasticity matrix therefore
   becomes `(S2·ε_S1 − S1·ε_S2)/S1` (both moiety elasticities, each weighted by the other
   species).
2. After `invert` + `solve_dep`, every term carries exactly one of S1 or S2, and the
   common denominator is `(polynomial)/S1`. `get_fix_denom` = S1·S2.
3. **Prototype (option A):** multiply by S1 only. The result is polynomial; the moiety
   species appear as factors (`S1*ecR2_S2*ecR3_S3`).
4. **Current code:** after the multiplication, numerator and common denominator are also
   divided by S1·S2. Because every term carries exactly one moiety species, every term
   becomes `ε/S` of its own moiety species. For example, the flux control coefficient of
   R1 reads as R2's sensitivity to the moiety, `ε^{R2}_{S2}/S2 − ε^{R2}_{S1}/S1`, times
   `ε^{R3}_{S3}`. This looks like a deliberate presentation.

### LaTeX: current code

$$
\Sigma = - \frac{\varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} - \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2}}{S_{2}} + \frac{\varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} + \frac{\varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3}}{S_{1}} + \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1}}{S_{1}} - \frac{\varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}}{S_{1}}
$$

$$
\begin{aligned}
C^{JR1}_{R1} = C^{JR2}_{R1} = C^{JR3}_{R1} &= \frac{\frac{\varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} - \frac{\varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{JR1}_{R2} = C^{JR2}_{R2} = C^{JR3}_{R2} &= \frac{- \frac{\varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3}}{S_{2}} + \frac{\varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{JR1}_{R3} = C^{JR2}_{R3} = C^{JR3}_{R3} &= \frac{- \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2}}{S_{2}} + \frac{\varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1}}{S_{1}}}{\Sigma} \\
C^{S1}_{R1} &= \frac{- \frac{\varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{S1}_{R2} &= \frac{- \frac{\varepsilon^{R1}_{S3}}{S_{1}} + \frac{\varepsilon^{R3}_{S3}}{S_{1}}}{\Sigma} \\
C^{S1}_{R3} &= \frac{\frac{\varepsilon^{R1}_{S3}}{S_{1}}}{\Sigma} \\
C^{S2}_{R1} &= \frac{\frac{\varepsilon^{R3}_{S3}}{S_{2}}}{\Sigma} \\
C^{S2}_{R2} &= \frac{\frac{\varepsilon^{R1}_{S3}}{S_{2}} - \frac{\varepsilon^{R3}_{S3}}{S_{2}}}{\Sigma} \\
C^{S2}_{R3} &= \frac{- \frac{\varepsilon^{R1}_{S3}}{S_{2}}}{\Sigma} \\
C^{S3}_{R1} &= \frac{\frac{\varepsilon^{R2}_{S2}}{S_{2}} - \frac{\varepsilon^{R2}_{S1}}{S_{1}}}{\Sigma} \\
C^{S3}_{R2} &= \frac{- \frac{\varepsilon^{R1}_{S2}}{S_{2}} + \frac{\varepsilon^{R1}_{S1}}{S_{1}}}{\Sigma} \\
C^{S3}_{R3} &= \frac{\frac{\varepsilon^{R1}_{S2}}{S_{2}} - \frac{\varepsilon^{R2}_{S2}}{S_{2}} - \frac{\varepsilon^{R1}_{S1}}{S_{1}} + \frac{\varepsilon^{R2}_{S1}}{S_{1}}}{\Sigma}
\end{aligned}
$$

### LaTeX: prototype (option A)

$$
\Sigma = - S_{1} \varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3} - S_{1} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2} + S_{1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3} + S_{2} \varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3} + S_{2} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1} - S_{2} \varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}
$$

$$
\begin{aligned}
C^{JR1}_{R1} = C^{JR2}_{R1} = C^{JR3}_{R1} &= \frac{S_{1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{S3} - S_{2} \varepsilon^{R2}_{S1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{JR1}_{R2} = C^{JR2}_{R2} = C^{JR3}_{R2} &= \frac{- S_{1} \varepsilon^{R1}_{S2} \varepsilon^{R3}_{S3} + S_{2} \varepsilon^{R1}_{S1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{JR1}_{R3} = C^{JR2}_{R3} = C^{JR3}_{R3} &= \frac{- S_{1} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S2} + S_{2} \varepsilon^{R1}_{S3} \varepsilon^{R2}_{S1}}{\Sigma} \\
C^{S1}_{R1} &= \frac{- S_{2} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S1}_{R2} &= \frac{- S_{2} \varepsilon^{R1}_{S3} + S_{2} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S1}_{R3} &= \frac{S_{2} \varepsilon^{R1}_{S3}}{\Sigma} \\
C^{S2}_{R1} &= \frac{S_{1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S2}_{R2} &= \frac{S_{1} \varepsilon^{R1}_{S3} - S_{1} \varepsilon^{R3}_{S3}}{\Sigma} \\
C^{S2}_{R3} &= \frac{- S_{1} \varepsilon^{R1}_{S3}}{\Sigma} \\
C^{S3}_{R1} &= \frac{S_{1} \varepsilon^{R2}_{S2} - S_{2} \varepsilon^{R2}_{S1}}{\Sigma} \\
C^{S3}_{R2} &= \frac{- S_{1} \varepsilon^{R1}_{S2} + S_{2} \varepsilon^{R1}_{S1}}{\Sigma} \\
C^{S3}_{R3} &= \frac{S_{1} \varepsilon^{R1}_{S2} - S_{1} \varepsilon^{R2}_{S2} - S_{2} \varepsilon^{R1}_{S1} + S_{2} \varepsilon^{R2}_{S1}}{\Sigma}
\end{aligned}
$$

Both are the same CCs: the current form is the prototype's numerator and Σ each divided by
S1·S2.

## Where the `ε/S` presentation breaks down

1. **Blocks and several moieties.** In the full moiety2 result it still works (each term
   has one species of each moiety, giving `/(ATP*NADH)`). But `make_internals_dict`
   cancels factors per block, so a block's terms need no longer contain one species of
   each moiety, and dividing by the fixed product over-divides. moiety2 block 3:
   `-ecR6_ATP/(ATP*NAD*NADH) + ecR7_ATP/(ATP*NAD*NADH) + ecR6_ADP/(ADP*NAD*NADH) - …`.
   Whether the division gives a clean form depends on the term structure, and nothing
   checks it.
2. **Speed.** Non-polynomial input sends `make_internals_dict` down the slow `cancel`
   path (moiety14: 50.9 s vs 28.5 s). On the large models the factoring step already
   dominates the run time.

## Options (decision pending; C ruled out by the user, 2026-12-15)

- **(A) Polynomial throughout** (the prototype). Simple, fast, consistent for any number
  of moieties and in blocks. Moiety species appear as factors (`S1*ecR2_S2*ecR3_S3`);
  control patterns are plain products.
- **(B) Polynomial internally, `ε/S` form only for display.** All algebra in polynomial
  form; at the end, divide by the moiety species, per moiety, and only where every term
  carries exactly one species of that moiety. Keeps the old look and the speed, but
  needs more code and a rule for blocks where the condition fails.
- ~~(C) Keep the current behaviour.~~ Correct, but slow and inconsistent in blocks and
  with several moieties.

Already decided: the moiety2/6/8 references are regenerated from the new output and
committed with 1.5 (option 2a), with a note that they were checked as algebraically equal
to the maxima originals (kept in git history).

## Several moieties: (A) vs (B) on `moiety2`

moiety2 has two moieties, ATP + ADP and NAD + NADH (ADP and NADH dependent). Script:
`moiety_optb.py moiety2 results/moiety2_optb.md ccNADH_R1 ccNAD_R6 ccJR1_R1` (text output in
`results/moiety2_optb.txt`, full LaTeX including Σ in `results/moiety2_optb.md`). The
factored forms below were written by hand to make the expressions easier to read; all
three were checked against the generated (A), (B) and current output by
`moiety2_check_factored.py` (expand(difference) == 0).

**How (B) was built:** start from (A). Then, per moiety and per expression group (the full
result, or one `internal_fixed` block), divide numerators and denominator by the product
of the moiety's species, but only if every term of every expression in the group has
degree exactly 1 in that moiety's species.

**Result:** on the full result both moieties qualify, so (B) divides by ADP·ATP·NAD·NADH,
which is exactly `get_fix_denom`. **(B) is string-identical to the current code for all 98
CCs and Σ.** The two differ only in blocks 0 and 3 (see below). 78 of the 98 (A)
numerators contain products of species from both moieties.

Σ has 40 terms in all three forms (Σ_A = ADP·ATP·NAD·NADH · Σ_B). In (B) every term
has one of the denominators ATP·NADH, ATP·NAD, ADP·NADH or ADP·NAD. It is not repeated
here (see `results/moiety2_optb.md`).

Shorthand: $P = \varepsilon^{R2}_{S1}\varepsilon^{R3}_{S2}\varepsilon^{R4}_{S3}$.

### Example 1: $C^{JR1}_{R1}$ (8 terms; both moieties appear with elasticities)

(A) as generated:

$$
C^{JR1}_{R1} = \frac{ADP\, NAD\, P\, \varepsilon^{R5}_{NADH} \varepsilon^{R6}_{ATP} - ADP\, NAD\, P\, \varepsilon^{R5}_{NADH} \varepsilon^{R7}_{ATP} - ADP\, NADH\, P\, \varepsilon^{R5}_{NAD} \varepsilon^{R6}_{ATP} + ADP\, NADH\, P\, \varepsilon^{R5}_{NAD} \varepsilon^{R7}_{ATP} - ATP\, NAD\, P\, \varepsilon^{R5}_{NADH} \varepsilon^{R6}_{ADP} + ATP\, NAD\, P\, \varepsilon^{R5}_{NADH} \varepsilon^{R7}_{ADP} + ATP\, NADH\, P\, \varepsilon^{R5}_{NAD} \varepsilon^{R6}_{ADP} - ATP\, NADH\, P\, \varepsilon^{R5}_{NAD} \varepsilon^{R7}_{ADP}}{\Sigma_A}
$$

(B) = current code, as generated:

$$
C^{JR1}_{R1} = \frac{\frac{P\, \varepsilon^{R5}_{NADH} \varepsilon^{R6}_{ATP}}{ATP\, NADH} - \frac{P\, \varepsilon^{R5}_{NADH} \varepsilon^{R7}_{ATP}}{ATP\, NADH} - \frac{P\, \varepsilon^{R5}_{NAD} \varepsilon^{R6}_{ATP}}{ATP\, NAD} + \frac{P\, \varepsilon^{R5}_{NAD} \varepsilon^{R7}_{ATP}}{ATP\, NAD} - \frac{P\, \varepsilon^{R5}_{NADH} \varepsilon^{R6}_{ADP}}{ADP\, NADH} + \frac{P\, \varepsilon^{R5}_{NADH} \varepsilon^{R7}_{ADP}}{ADP\, NADH} + \frac{P\, \varepsilon^{R5}_{NAD} \varepsilon^{R6}_{ADP}}{ADP\, NAD} - \frac{P\, \varepsilon^{R5}_{NAD} \varepsilon^{R7}_{ADP}}{ADP\, NAD}}{\Sigma_B}
$$

Factored by hand, the numerator is one factor per moiety:

$$
\begin{aligned}
\text{(A)}:&\quad P\,\left(NAD\,\varepsilon^{R5}_{NADH} - NADH\,\varepsilon^{R5}_{NAD}\right)\left(ADP\,(\varepsilon^{R6}_{ATP}-\varepsilon^{R7}_{ATP}) - ATP\,(\varepsilon^{R6}_{ADP}-\varepsilon^{R7}_{ADP})\right) \\
\text{(B)}:&\quad P\,\left(\frac{\varepsilon^{R5}_{NADH}}{NADH} - \frac{\varepsilon^{R5}_{NAD}}{NAD}\right)\left(\frac{\varepsilon^{R6}_{ATP}-\varepsilon^{R7}_{ATP}}{ATP} - \frac{\varepsilon^{R6}_{ADP}-\varepsilon^{R7}_{ADP}}{ADP}\right)
\end{aligned}
$$

Here (B) works as intended: each moiety contributes an `ε/S` difference, i.e. the
sensitivity of R5 (or R6 − R7) to the moiety. In (A) the same factor appears with each
elasticity weighted by the *other* species of its moiety.

### Example 2: $C^{NADH}_{R1}$ (4 terms; NAD moiety without an elasticity)

$$
\begin{aligned}
\text{(A)}:&\quad C^{NADH}_{R1} = \frac{ADP\, NAD\, P\, \varepsilon^{R6}_{ATP} - ADP\, NAD\, P\, \varepsilon^{R7}_{ATP} - ATP\, NAD\, P\, \varepsilon^{R6}_{ADP} + ATP\, NAD\, P\, \varepsilon^{R7}_{ADP}}{\Sigma_A}
 = \frac{NAD\, P\left(ADP\,(\varepsilon^{R6}_{ATP}-\varepsilon^{R7}_{ATP}) - ATP\,(\varepsilon^{R6}_{ADP}-\varepsilon^{R7}_{ADP})\right)}{\Sigma_A} \\
\text{(B)}:&\quad C^{NADH}_{R1} = \frac{\frac{P\, \varepsilon^{R6}_{ATP}}{ATP\, NADH} - \frac{P\, \varepsilon^{R7}_{ATP}}{ATP\, NADH} - \frac{P\, \varepsilon^{R6}_{ADP}}{ADP\, NADH} + \frac{P\, \varepsilon^{R7}_{ADP}}{ADP\, NADH}}{\Sigma_B}
 = \frac{\frac{P}{NADH}\left(\frac{\varepsilon^{R6}_{ATP}-\varepsilon^{R7}_{ATP}}{ATP} - \frac{\varepsilon^{R6}_{ADP}-\varepsilon^{R7}_{ADP}}{ADP}\right)}{\Sigma_B}
\end{aligned}
$$

The ATP moiety gives the `ε/S` difference as in example 1. For the NAD moiety the term has
**no NAD/NADH elasticity**, so (B) leaves a bare $1/NADH$, and (A) a bare factor NAD. The
`ε/S` pairing seen in moiety1 does not hold term by term here.

### Example 3: $C^{NAD}_{R6}$ (4 terms; the same with the roles of NAD and NADH swapped)

$$
\begin{aligned}
\text{(A)}:&\quad C^{NAD}_{R6} = \frac{ADP\, NADH\, \varepsilon^{R1}_{ATP} P + ADP\, NADH\, \varepsilon^{R1}_{S1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{ATP} \varepsilon^{R4}_{S3} - ATP\, NADH\, \varepsilon^{R1}_{ADP} P - ATP\, NADH\, \varepsilon^{R1}_{S1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{ADP} \varepsilon^{R4}_{S3}}{\Sigma_A} \\
&\quad\phantom{C^{NAD}_{R6}} = \frac{NADH\,\varepsilon^{R4}_{S3}\left(ADP\,(\varepsilon^{R1}_{ATP}\varepsilon^{R2}_{S1}\varepsilon^{R3}_{S2} + \varepsilon^{R1}_{S1}\varepsilon^{R2}_{S2}\varepsilon^{R3}_{ATP}) - ATP\,(\varepsilon^{R1}_{ADP}\varepsilon^{R2}_{S1}\varepsilon^{R3}_{S2} + \varepsilon^{R1}_{S1}\varepsilon^{R2}_{S2}\varepsilon^{R3}_{ADP})\right)}{\Sigma_A} \\
\text{(B)}:&\quad C^{NAD}_{R6} = \frac{\frac{\varepsilon^{R1}_{ATP} P}{ATP\, NAD} + \frac{\varepsilon^{R1}_{S1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{ATP} \varepsilon^{R4}_{S3}}{ATP\, NAD} - \frac{\varepsilon^{R1}_{ADP} P}{ADP\, NAD} - \frac{\varepsilon^{R1}_{S1} \varepsilon^{R2}_{S2} \varepsilon^{R3}_{ADP} \varepsilon^{R4}_{S3}}{ADP\, NAD}}{\Sigma_B} \\
&\quad\phantom{C^{NAD}_{R6}} = \frac{\frac{\varepsilon^{R4}_{S3}}{NAD}\left(\frac{\varepsilon^{R1}_{ATP}\varepsilon^{R2}_{S1}\varepsilon^{R3}_{S2} + \varepsilon^{R1}_{S1}\varepsilon^{R2}_{S2}\varepsilon^{R3}_{ATP}}{ATP} - \frac{\varepsilon^{R1}_{ADP}\varepsilon^{R2}_{S1}\varepsilon^{R3}_{S2} + \varepsilon^{R1}_{S1}\varepsilon^{R2}_{S2}\varepsilon^{R3}_{ADP}}{ADP}\right)}{\Sigma_B}
\end{aligned}
$$

### Blocks: where (B) and the current code differ

The current code always divides by the full `get_fix_denom` (ADP·ATP·NAD·NADH). (B) divides
per moiety, and only by moieties whose species actually occur in the block's terms:

| block | CCs | moieties qualifying for (B) | (B) vs current |
|---|---|---|---|
| 0 | 50 | NAD + NADH | differ: current over-divides by ADP·ATP |
| 1 | 20 | both | string-identical |
| 2 | 20 | none | string-identical (no division in either) |
| 3 | 8 | ATP + ADP | differ: current over-divides by NAD·NADH |

Block 3 denominator (the ATP-moiety factor that also appears in examples 1 and 2):

$$
\begin{aligned}
\Sigma_{3,\text{A}} &= ADP\,\varepsilon^{R6}_{ATP} - ADP\,\varepsilon^{R7}_{ATP} - ATP\,\varepsilon^{R6}_{ADP} + ATP\,\varepsilon^{R7}_{ADP} \\
\Sigma_{3,\text{B}} &= \frac{\varepsilon^{R6}_{ATP}}{ATP} - \frac{\varepsilon^{R7}_{ATP}}{ATP} - \frac{\varepsilon^{R6}_{ADP}}{ADP} + \frac{\varepsilon^{R7}_{ADP}}{ADP} \\
\Sigma_{3,\text{current}} &= \frac{\varepsilon^{R6}_{ATP}}{ATP\, NAD\, NADH} - \frac{\varepsilon^{R7}_{ATP}}{ATP\, NAD\, NADH} - \frac{\varepsilon^{R6}_{ADP}}{ADP\, NAD\, NADH} + \frac{\varepsilon^{R7}_{ADP}}{ADP\, NAD\, NADH}
\end{aligned}
$$

Block 0 is the same, the other way round: (B) gives terms over NAD or NADH, while the current
code gives terms over ADP·ATP·NADH or ADP·ATP·NAD (full LaTeX in `results/moiety2_optb.md`).
The block CC values are the same in all three forms. Only the presentation differs.

### Summary for the A/B decision

- On the full result, (B) **is** the current presentation (string-identical), but it is
  computed from the fast polynomial form. In blocks it fixes the over-division.
- With several moieties, (B) reads well where the moiety's elasticities appear (example 1:
  one `ε/S` difference per moiety). Where they don't (examples 2 and 3), it leaves a bare
  `1/S` and the `ε/S` reading no longer holds term by term.
- (A) shows the same structure with each elasticity weighted by the other species of its
  moiety, and needs no extra rule.
- Cost of (B): a per-group, per-moiety degree check plus division after all the algebra
  (`option_b` in `moiety_optb.py`, about 15 lines). It must run after
  `make_internals_dict` and only on the results shown to the user, so that internal
  computations stay polynomial.
