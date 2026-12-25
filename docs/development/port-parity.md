# kimiya port parity — measured baselines

Measurements that set the parity classes (port plan §5). The oracle is Rust 1.2.0 on
**glibc 2.44** (Rust std f64 methods call the host libm); the port is Cyrius 6.7.18 with
ganita 1.2.15 up to §32, and 6.7.24 with ganita 1.5.1 in §33. Since M3c (§9, §10; ADR 0006) a class-C row's reference is the corrected oracle — the
oracle's operations with every primitive result correctly rounded — and every class-C function is on
correctly rounded primitives and gated at 0 ulp; §2–§8 are the history of the glibc-relative bounds.

## 1. Semantics probe (M0 step 4, 2026-11-08, x86_64 Linux ELF)

A compiled probe of each Cyrius counterpart against the glibc value (via Python's `math`,
which is glibc). Bit patterns shown where they differ.

| Rust (std) | Cyrius | Result | Consequence |
|---|---|---|---|
| `f64::min(NaN, 1.0)`, `min(1.0, NaN)` → `1.0` both | `f64_min` | `min(NaN, 1)` = 1, but **`min(1, NaN)` = NaN** | asymmetric: Rust semantics need `_km_min` / `_km_max` (20 call sites) |
| `f64::max` | `f64_max` | same asymmetry | `_km_max` |
| `f64::round(2.5)` = 3, `round(-2.5)` = −3 (half away from zero) | `f64_round` | 2, −2 (**ties to even**) | `_km_round_half_away` (4 sites) |
| `f64::signum(0.0)` = 1.0, `signum(NaN)` = NaN | `f64_sign` | 0.0 and 0.0 | `_km_signum` |
| `log10`, `exp_m1` | — | no builtin, no ganita fn | `_km_log10`, `_km_expm1` (class C or transcribed) |
| `cbrt(2)` | `ganita_f64_cbrt` | **bit-identical** (`0x3ff428a2f98d728b`) | class A candidate |
| `atan2(1, 2)` | `ganita_f64_atan2` | **bit-identical** (`0x3fddac670561bb4f`) at this point; 1 ulp on 203 of 1,000 grid rows (§2) | class C |
| `ln(2)` | `f64_ln` and `_f64_ln_polyfill` | **bit-identical** (`0x3fe62e42fefa39ef`) | class C, measure |
| `exp(1)` | `f64_exp` (x87 on x86_64) | **bit-identical** (`0x4005bf0a8b145769`) at this point; 1 ulp on 45 of 1,125 grid rows (§2) | class C, per target |
| `exp(1)` | `_f64_exp_polyfill` (same bits on every target) | `…576a`, **1 ulp** | — |
| `acos(0.5)` | `ganita_f64_acos` | `…7365` vs glibc `…7366`, **1 ulp** | class C |
| `powf(2, 0.5)` | `ganita_f64_pow` | `…3bcc` vs glibc `…3bcd` (correctly rounded √2), **1 ulp** | class C |

## 2. Corpus baselines (M0 step 8, 2026-11-08)

`tests/golden/math.tsv` (18,647 rows, 24 functions, glibc 2.44 x86_64 with FMA) replayed by
`tests/parity.tcyr` through each Cyrius counterpart. Histogram = ulp distance from the oracle.

| Rust → Cyrius | Rows | x86_64 ELF | x86_64 PE (wine) | aarch64 (qemu) |
|---|---|---|---|---|
| exp → `f64_exp` | 1,125 | 0: 1,080 · 1: 45 | = ELF | 0: 1,026 · 1: 99 (the polyfill) |
| ln → `f64_ln` | 1,357 | 0: 1,357 | = ELF | 0: 1,341 · 1: 16 (the polyfill) |
| powf → `ganita_f64_pow` | 750 | 0: 697 · 1: 52 · ∞: 1 (ADR 0004) | = ELF | = ELF |
| powf, base 10 | 571 | 0: 506 · 1: 65 | = ELF | = ELF |
| powf, base 2 (glibc `exp2`, see §3) | 369 | 0: 339 · 1: 30 | = ELF | = ELF |
| cos → `f64_cos` | 910 | 0: 892 · 1: 18 | = ELF | = ELF |
| sin → `f64_sin` | 710 | 0: 690 · 1: 20 | = ELF | = ELF |
| acos → `ganita_f64_acos` | 620 | 0: 463 · 1: 157 | = ELF | = ELF |
| atan2 → `ganita_f64_atan2` | 1,000 | 0: 797 · 1: 203 | = ELF | 0: 798 · 1: 202 |
| sqrt, abs, floor, trunc, cbrt, clamp (class A) | 5,915 | all 0 | all 0 | all 0 |

- **Class-C bound for the math primitives: K = 2 ulp** on every target (each side documents
  < 1 ulp; the observed maximum is 1). Set in `_par_c_bound`; gated from now on.
- **One accepted row:** `powf(-1, DBL_MAX)`, ganita's |x| == 1 defect (ADR 0004).
- **Pending until the M1 helpers:** `round`, `min`, `max`, `signum`, `total_cmp`, `is_finite`,
  `powi`, `exp_m1`, `log10` (5,320 rows) and the 31 module-data constants. Done in M1 (§4).
- **Result, all three targets (M0):** 13,340 ok, 0 failed, 0 measured, 5,351 pending, 1 accepted.
- **glibc vs correct rounding** (validate.py, 60-digit `decimal` reference): glibc is correctly
  rounded on every row except exp_m1 (34 rows), log10 (48), powf (1), exp2 (1) and sin (2), all
  1 ulp. Where the Cyrius result is 1 ulp off on the other rows, the Cyrius side is the one off.
- **Polyfill shadows** (reported, never gated): `_f64_exp_polyfill` 99/1,125 at 1 ulp,
  `_f64_ln_polyfill` 16/1,357 at 1 ulp on x86_64 — the "same bits on every target" variants are
  not closer to glibc than the builtins.

Rule for kimiya's own class-C functions (from M2): K_F = 2 · S · (class-C calls on F's path) + 2,
where S is F's measured sensitivity, set before F's first comparison. If K_F > 64, make the
primitive exact instead (transcribe it, as tanmatra did for sin/cos/log). glibc can't be transcribed,
so M2a made four primitives correctly rounded instead, and S counts only the calls whose result can
differ between the port and the oracle ([ADR 0005](../adr/0005-correctly-rounded-primitives-for-ill-conditioned-functions.md), §5).

## 3. Oracle provenance findings (M0 step 5)

- **Not every f64 method is glibc.** With rustc 1.99.1, `cbrt`, `floor`, `trunc`, `round` and
  `powi` come from Rust's own statically linked math (cbrt is correctly rounded). Only exp,
  exp2, expm1, log, log10, pow, sin, cos, acos and atan2 call glibc.
- **The oracle is the release build.** In release, LLVM rewrites `2.0_f64.powf(y)` into glibc
  `exp2(y)` (the generator binary imports `exp2`); in debug, where the Rust tests ran, it stays
  `pow`. kimiya calls `2.0_f64.powf` in `nuclear::atoms_after_half_lives` and
  `potential::lj_equilibrium_distance`. The corpus records release values (what consumers ship),
  and keeps the literal-base forms as separate functions (`powf_base10`, `powf_base2`).
- **Platform pin.** Every TSV header records `libm: glibc 2.44 x86_64 fma`; `--check` refuses a
  different glibc or CPU class, since glibc selects FMA code paths per CPU.

## 4. M1: the local math helpers, element and molecule (2026-11-09)

`src/mathx.cyr` closes the 5,320 pending `math` rows (port plan §6.4). Histogram = ulp distance
from the oracle; identical on x86_64 ELF, x86_64 PE (wine) and aarch64 (qemu).

| Rust → Cyrius | Rows | Class | Result, all three targets |
|---|---|---|---|
| round → `_km_round_half_away` (`trunc(x + copysign(0.5 − ε/4, x))`, Rust's libm generic round) | 661 | A | 661 bit-identical |
| max / min → `_km_max` / `_km_min` (NaN operand ignored; equal operands, ±0 included, give the second) | 500 / 500 | A | all bit-identical |
| signum → `_km_signum` | 374 | A | 374 bit-identical |
| total_cmp → `_km_total_cmp` | 256 | A | 256 equal |
| is_finite → `_km_is_finite` | 33 | A | 33 equal |
| powi → `_km_powi` (compiler-builtins `__powidf2` loop) | 890 | B | 890 at 0 ulp |
| exp_m1 → `_km_expm1` (Rust libm 0.2.16 `expm1.rs`, FreeBSD s_expm1.c) | 810 | C, K = 2 | 0: 810 |
| log10 → `_km_log10` (Rust libm 0.2.16 `log10.rs`, FreeBSD e_log10.c) | 1,296 | C, K = 2 | 0: 1,248 · 1: 48 |

- **K = 2 for exp_m1 and log10**, the math-primitive rule of §2 (each side documents < 1 ulp; log10's
  glibc bound is 2), set after the rows were first replayed as *measured* and seen to stay within 1 ulp
  on every target. Not widened: the observed maximum is 1.
- **The 48 log10 rows are glibc's.** A Python transcription of the same libm code reproduces the 48
  differing rows, and on all 48 the transcription is the correctly rounded result (60-digit `decimal`
  reference); they are exactly the 48 rows where `validate.py` finds glibc 1 ulp off. glibc's expm1 is
  bit-identical to fdlibm's on every row, including the 34 where both are 1 ulp off correct rounding.
- The transcriptions use only + − × ÷, bit manipulation and `f64_trunc` / `f64_from` / `f64_to`, so the
  same bits come out on every target (no x87, no polyfill).
- **math: 0 pending.** The `f64_round` / `f64_min` / `f64_max` / `f64_sign` shadow lines stay, as the
  record of why the helpers exist.

| Module | Rows | Class | Result, all three targets |
|---|---|---|---|
| `element` (`lookup_by_number` 256, `lookup_by_symbol` 463, `lookup_properties` 256) | 975 | A | 975 ok, 0 ulp |
| `molecule` (presets, `new`, `molecular_weight`, `formula`, `total_atoms`) | 2,472 | A, B | 2,472 ok; `molecular_weight` 0 ulp on all 507 Ok rows |
| `constants` (the 14 physical) | 14 of 45 | A | 14 ok; 31 module-data rows pending (M2–M4) |
| `math` | 18,647 | A, B, C | 18,646 ok, 1 accepted (ADR 0004) |

Summary, every target: **4 modules, 0 failing; 22,107 ok, 0 failed, 0 measured, 31 pending, 1 accepted.**

## 5. M2a: reaction, thermo, phase, gas (2026-11-09)

Golden rows: `reaction` 1,188, `thermo` 1,107, `phase` 3,276, `gas` 19,717 (`m_reaction.rs`, `m_thermo.rs`,
`m_phase.rs`, `m_gas.rs`). Every class-A and class-B row (the arithmetic functions, the tables, the presets,
`phase_rule`, `peng_robinson_pressure`) is **0 ulp on all three targets**. `validate.py` recomputes all
25,288 rows from Rust's code transcribed in Python (Python's `math` is glibc, so the class-C rows too)
and finds the corpus's bits on every one.

### Setting the class-C bounds

> **Superseded by [ADR 0006](../adr/0006-correct-rounding-is-the-accuracy-target.md) (M3c-3, §10).** Every class-C function here
> is now on correctly rounded primitives and gated at 0 ulp against the corrected oracle. The S, c and K below are the
> history of the M2a rule; `--sensitivity` still prints S, now as a diagnostic of conditioning.

S was measured by the rule's perturbation method before the first gated comparison:
`python3 -I scripts/oracle/validate.py . --sensitivity` re-evaluates every golden row of each class-C
function with one primitive result nudged one ulp up, then down, one call at a time, and reports the largest
change of any output. (The rows were first replayed unbounded, as *measured*.)

**With the oracle's primitives, four functions were past K = 64** (S per primitive kind, every row):

| Function | S | Primitive | Cause |
|---|---|---|---|
| `peng_robinson_z_roots` | 2²⁶, 14 root-count flips | cos, acos | near a double root (a spinodal) the two close roots are conditioned like √ε; the flips are acos(−1) at P = DBL_MIN, where a double root at 0 sits on Z = B |
| `fugacity_coefficient_pr` / `fugacity_pr` | 318 / 492 | ln | φ = exp(ln φ), so a 1-ulp change in ln(Z − B) moves φ by about \|ln φ\| ulp (N₂ at 2 K) |
| `redlich_kwong_pressure` | 64 | pow(Tc, 2.5) | RT/(V − b) − a/(√T V(V + b)) cancels near P = 0 |
| `peng_robinson_z` | 2 | cos | the vapour-like root is well-conditioned |

glibc 2.44 can't be transcribed (no source in the oracle's dependency graph; FMA ifunc variants), and it is
not correctly rounded (20,000-argument sweeps: acos 0.07 %, cos 0.16 %, ln 0.04 %, pow(x, 2.5) 0.08 % of
arguments 1 ulp off). **ADR 0005**: the port's acos, cos (|x| ≤ 8), ln and x^2.5 are correctly rounded
(`_km_acos`, `_km_cos`, `_km_ln`, `_km_pow_2_5` in `src/mathx.cyr`, double-double, + − × ÷ and sqrt only), so
they return glibc's bits wherever glibc's are correctly rounded, and S counts only the calls that can differ:
every exp and 10^x result (stdlib counterparts), and the acos / cos / ln / x^2.5 results where glibc is not
correctly rounded (`validate.py` decides each golden argument against its 60-digit reference; 5 cos and 5 ln
calls in the grid). Results that are 0, ±∞ or NaN, and acos(±1), are exact on both sides and never nudged.

| Function | S (primitive) | c | K_F | x86_64 ELF and PE | aarch64 |
|---|---|---|---|---|---|
| `reaction::equilibrium_constant` | 1 (exp: K is the exp result) | 1 | **4** | 0: 629 · 1: 31 | 0: 601 · 1: 59 |
| `phase::clausius_clapeyron` | 2 (exp, through P₁·e) | 1 | **6** | 0: 445 | 0: 420 · 1: 22 · 2: 3 |
| `phase::antoine_pressure_mmhg` | 1 (pow: P is the pow result) | 1 | **4** | 0: 304 · 1: 34 | = x86_64 |
| `phase::antoine_pressure_pa` | 2 (pow, through × PA_PER_MMHG) | 1 | **6** | 0: 304 · 1: 33 · 2: 1 | = x86_64 |
| `gas::peng_robinson_z` | 0 (the 5 differing cos calls don't reach the largest root) | 1 | **2** | 0: 4,259 | = x86_64 |
| `gas::peng_robinson_z_roots` | 2 (cos, CO₂ at 280 K, 2.2 MPa) | 1 | **6** | 0: 5,189 roots | = x86_64 |
| `gas::fugacity_coefficient_pr` | 1 (exp) | 2 | **6** | 0: 4,241 · 1: 7 | 0: 4,008 · 1: 240 |
| `gas::fugacity_pr` | 2 (exp, through φ·P) | 2 | **10** | 0: 4,242 · 1: 5 · 2: 1 | 0: 4,035 · 1: 184 · 2: 29 |
| `gas::redlich_kwong_pressure` | 0 (glibc's Tc^2.5 is correctly rounded on every grid Tc) | 0 | **2** | 0: 547 | = x86_64 |

(Histograms count float outputs; Err rows have none. c is the most differing calls in one row.)

- **The Peng–Robinson roots and Redlich–Kwong pressures are bit-identical on every target**, the
  ill-conditioned rows included: the ill-conditioning is real, but both sides now evaluate the same
  correctly rounded primitives in the same order. The fugacities differ only through exp (x87 on x86_64, the
  fdlibm polyfill on aarch64), as do the equilibrium constant and Clausius–Clapeyron.
- **The four primitives against glibc** (shadow lines on the `math` corpus, never gated; identical on all
  three targets): `_km_cos` 2,660 rows with |x| ≤ 8 (4 differ), `_km_acos` 2,620 (1), `_km_ln` 3,857 (3),
  `_km_pow_2_5` 1,100 rows with y = 2.5 (2). Those are exactly the counts of rows where `validate.py` finds
  glibc 1 ulp off correct rounding.
- **The `math` corpus grew by 7,500 rows** (cos on [−2.2, 3.2], acos on [−1, 1] and toward ±1, ln on (0, 4],
  near 1 and wide, powf(x, 2.5) for x 0.1–2000): 26,147 rows. The stdlib counterparts stay within K = 2:
  `f64_cos` 0: 2,830 · 1: 80; `ganita_f64_acos` 0: 1,893 · 1: 726 · **2: 1** (aarch64 0: 1,876 · 1: 742 ·
  2: 2 — ganita's acos is not target-independent); `f64_ln` 0: 3,854 · 1: 3 (aarch64 polyfill 1: 153);
  `ganita_f64_pow` 0: 1,597 · 1: 152 and the ADR 0004 row.

### The Antoine mapping (ADR 0002 #4)

The port's `antoine_pressure_mmhg` / `_pa` return `Err` outside a set's `t_min_c ..= t_max_c`, at or below the
pole and for non-finite input. Of the 1,116 Antoine rows: 676 (338 per function) are in range with a finite
oracle value and are compared as values (class C; the unit set's two rows class A); 174 where the oracle is
NaN (the pole, non-finite fields or T) and 266 where T is out of range (the oracle extrapolated, or a range end
is infinite) are **mapped**: the port must return `Err`, and does, and they count as accepted under ADR 2.
An `Ok` on a mapped row, or an `Err` on an in-range row, would fail.

Summary, every target: **8 modules, 0 failing; 54,466 ok, 0 failed, 0 measured, 20 pending (the M3–M4
module-data constants), 441 accepted (ADR 0004's row and 440 ADR 0002 #4 mapped rows).**

## 6. M2b: thermochem (2026-11-09)

Golden rows: `thermochem` 9,487 (`m_thermochem.rs`). Every class-A and class-B row is **0 ulp on all three
targets**; `validate.py` recomputes all 9,487 from Rust's code transcribed in Python (the tables parsed from the
`thermochem.rs` literals; the flame solver with hisab 1.4.0's loops) and finds the corpus's bits on every one, and
`probe_tables.py` compiles the 654 `thermochem_data.cyr` cells.

| Function | Rows | Class | Result, all three targets |
|---|---|---|---|
| `THERMOCHEM_DATA` / `[]`, `SHOMATE_DATA` / `[]` | 1 + 76, 1 + 34 | A | all bit-identical |
| `lookup_thermochem`, `lookup_shomate`, `lookup_shomate_at` (shared boundaries: the lower segment) | 489, 489, 511 | A | all equal |
| `Shomate::cp`, `Shomate::enthalpy_antiderivative` (every segment; extrapolation, T = 0, ±∞, NaN) | 1,188 each | B | 0 ulp |
| `reaction_enthalpy`, `reaction_gibbs_energy` (J/mol, ADR 0002 #1), `reaction_entropy` | 429 each (422 Ok) | B | 0 ulp |
| `enthalpy_change_cp` (within and across segments, reversed, range ends ± 1 ulp) | 1,601 (619 Ok) | B | 0 ulp |
| `adiabatic_flame_temperature` | 1,937 (1,836 Ok) | B | 0 ulp |
| `vant_hoff_k` | 685 (649 Ok) | C, **K = 6** | x86_64 ELF and PE 0: 649 · aarch64 0: 606 · 1: 36 · 2: 7 |

**ADR 0002 #1.** The reaction-enthalpy and Gibbs-energy rows hold J/mol: the generator multiplies the oracle's
kJ/mol result by 1000.0 (the row note says so), and the port computes Rust's kJ difference then the same one
multiply, so the rows are compared directly as class B — 844 Ok rows at 0 ulp, 14 Err rows. The harness reports the
count after the module (`ADR 0002 #1 kJ -> J`); no row is mapped or accepted.

**vant_hoff_k's bound** (superseded by ADR 0006, §10: bound 0 on `_km_cr_exp`). One exp: K₂ = K₁·exp(−(ΔH/R)(1/T₂ − 1/T₁)). Measured before its first gated comparison
(the 649 Ok rows were replayed as *measured* first, 0 ulp on x86_64 ELF): `validate.py --sensitivity` gives
**S = 2** (the exp result, through K₁·e, as `clausius_clapeyron`), c = 1, so **K = 2·2·1 + 2 = 6**. Observed max 0
(x86_64) and 2 (aarch64, the exp polyfill).

**The flame solver** (ADR 0003, amendment M2b): hisab 1.4.0's `newton_raphson` and `bisection`, transcribed, so the
path is + − × ÷ and the rows class B. The generator rebuilds the solver from the public API (`flame_replica`), must
reproduce the oracle's bits on every row, and writes the solver path into each row's note; `validate.py` recomputes
the path independently and checks the note.

| Path | Rows |
|---|---|
| Newton (0 / 1 / 2 / 3 / 4 / 5 / 6 updates) | 1,682 (32 / 26 / 553 / 954 / 91 / 22 / 4) |
| Bisection after Newton's 50 iterations failed to reach \|f\| < 10⁻³ J/mol (each 33 halvings) | 154 |
| `Err` (66 not bracketable, 20 T₀, 11 input, 4 unknown product) | 101 |

The bisection rows are the mixtures with ΔH and moles scaled by 10⁶ … 10³⁰⁰: at |f| ~ 10¹⁵ J/mol the closest
representable T leaves |f| far above 10⁻³, so Newton exhausts its iterations unless f happens to round to near zero
(about half the scaled rows do; both paths are covered at every scale). The tiny scales (10⁻²⁰⁰ … 10⁻⁶) cover Newton
accepting its first guess and the bracket product underflowing to −0 (`ComputationError`, as Rust). No golden row
reaches Newton's "root outside the range" or "derivative is zero" exits (both replicas report only "no
convergence"): f decreases on the bracket and Newton starts inside it from the clamped guess, and where |f| ≥ 10⁻³
the products total ≳ 10⁻⁹ mol, so |f′| = Σn·Cp ≳ 10⁻⁸ ≫ 10⁻¹² (Cp > 20 J/(mol·K) in every segment's range).
`tests/thermochem.tcyr` drives the private Newton helper into the derivative exit directly.

**Typed constants pinned.** Each of Rust's inline constants changes golden bits when perturbed (`validate.py`): the
Newton tolerance 10⁻³ × ½ or × 2 changes 98 / 104 of the 1,836 Ok rows, the bisection tolerance 10⁻⁶ × ½ or × 2 all
154 bisection rows, the 40 J/(mol·K) guess as 39 or 41 changes 1,209 / 1,199. `tests/thermochem.tcyr` pins 10⁻³ and
10⁻⁶ exactly and the 10⁻¹² derivative threshold within 1 %.

Summary, every target: **9 modules, 0 failing; 63,953 ok, 0 failed, 0 measured, 20 pending (the M3–M4
module-data constants), 441 accepted (ADR 0004's row and the 440 ADR 0002 #4 mapped Antoine rows).**

## 7. M3a: solution, electrochemistry (2026-11-09)

Golden rows: `solution` 28,566, `electrochemistry` 18,574 (`m_solution.rs`, `m_electrochemistry.rs`), and 10 more
`constants` rows (K_w, the Debye–Hückel A and B, the seven Λ°, now in `src/constants.cyr`): 35 of 45, the other 10 (the
inorganic Madelung and Born constants) pending until M4. Every class-A and class-B row is **0 ulp on all three
targets**. `validate.py` recomputes all 47,140 rows from Rust's code transcribed in Python (the potentials parsed from
the `electrochemistry.rs` literal; the weak acid / base Newton with its exit path) and finds the corpus's bits on every
one, and `probe_tables.py` compiles the 197 `electrochemistry_data.cyr` cells (the UTF-8 equations byte for byte) and
the 10 new constants.

| Function | Rows | Class | Result, all three targets |
|---|---|---|---|
| `molarity`, `molality`, `dilution`, `ph_from_poh` | 191, 191, 208, 176 | B | 0 ulp |
| `ionic_strength` (`v:n` + `f:c i:z` pairs; the empty list's −0.0, i32::MIN / MAX charges) | 320 | B | 0 ulp |
| `kohlrausch_molar_conductivity`, `limiting_molar_conductivity`, `solution_conductivity` | 258, 270, 186 | B | 0 ulp |
| `STANDARD_POTENTIALS` / `[]` (49 rows: equation, couple, electrons, E°) | 1 + 49 | A | all bit-identical |
| `lookup_half_reaction` (every couple, case / space variants, every prefix, the equations, `""`) | 529 | A | all equal |
| `standard_cell_potential`, `cell_potential_from_couples` (all 49 × 49 ordered pairs, unknown couples) | 2,509, 2,408 | B | 0 ulp |
| `is_spontaneous_cell` | 74 | A | all equal |
| `cell_gibbs_energy`, `faraday_mass_deposited`, `faraday_charge_required`, `faraday_mass_ratio` | 339, 3,975, 2,168, 2,199 | B | 0 ulp |
| `charge_to_moles_electrons`, `moles_electrons_to_charge` | 853 each | B | 0 ulp |

### Setting the class-C bounds

> **Superseded by [ADR 0006](../adr/0006-correct-rounding-is-the-accuracy-target.md) (M3c-3, §10).** The K column below is the M3a
> rule's; `_km_log10`, `_km_log10_ln` and ADR 0005's amendment M3a are retired (`_km_cr_log10`, `_km_cr_exp10` and
> `_km_cr_ln` now, every row at 0 ulp against the corrected oracle).

Every class-C row was replayed unbounded (*measured*) first; then `validate.py --sensitivity` measured S, the rule set
K = 2·S·c + 2, and the rows were gated. Three functions cancel by construction, and the grids include
**near-cancellation rows on purpose** (pKa = −log₁₀(base/acid), E° = (RT/nF)·ln Q, each to within a few ulp and placed
without a transcendental): `henderson_hasselbalch` 398 of its 831 value rows (90 exactly zero, 152 positive, 156
negative), `nernst_potential` 401 of 1,430 (81, 150, 170), `nernst_potential_25c` 201 of 1,106 (41, 80, 80). With the
stdlib-like primitive their K was far past 64, so ADR 0005's remedy applies (its **amendment M3a**):

| Function | S before (primitive) | Primitive in the port | S | c | K_F | x86_64 ELF, PE and aarch64 |
|---|---|---|---|---|---|---|
| `solution::ph_from_h_concentration` | 1 | `_km_log10` (fdlibm) | 1 | 1 | **4** | 0: 2,836 · 1: 2 |
| `solution::poh_from_oh_concentration` | 1 | `_km_log10` | 1 | 1 | **4** | 0: 2,836 · 1: 2 |
| `solution::henderson_hasselbalch` | 4.4 × 10¹⁸ (`_km_log10`) | `_km_log10_ln`: glibc's log10 composition over `_km_ln` | 0 | 0 | **2** | 0: 831 |
| `solution::h_concentration_from_ph` | 1 | ganita pow(10, ·) | 1 | 1 | **4** | 0: 392 · 1: 47 |
| `solution::weak_acid_ph` | 1 | the Newton root (bit-exact), `_km_log10` | 1 | 1 | **4** | 0: 8,865 · 1: 183 |
| `solution::weak_base_ph` | 1 | the Newton root, `_km_log10`, 14 − pOH | 1 | 1 | **4** | 0: 9,009 · 1: 39 |
| `solution::debye_huckel_limiting` | 1 | ganita pow(10, ·) | 1 | 1 | **4** | 0: 453 · 1: 35 |
| `solution::debye_huckel_extended` | 1 | ganita pow(10, ·) | 1 | 1 | **4** | 0: 475 · 1: 30 |
| `solution::davies_activity` | 1 | ganita pow(10, ·) | 1 | 1 | **4** | 0: 460 · 1: 28 |
| `electrochemistry::nernst_potential` | 8.8 × 10¹⁸ (`f64_ln`) | `_km_ln` (correctly rounded, M2a) | 0 | 0 | **2** | 0: 1,430 |
| `electrochemistry::nernst_potential_25c` | 8.7 × 10¹⁸ (`f64_ln`) | `_km_ln` | 0 | 0 | **2** | 0: 1,106 |

(Histograms count float outputs; Err rows have none. "S before" nudges every result of the primitive the remedy
replaced; S nudges only the calls whose result can differ between port and oracle, ADR 0005: every `_km_log10` and
pow(10, ·) result, and the `_km_ln` results where glibc's log is not correctly rounded — none on these grids.)

- **The Nernst and Henderson–Hasselbalch values are bit-identical to the oracle on every target**, the
  near-cancellation rows included. Before the remedy the replay showed the problem: Nernst through `f64_ln` was 0 ulp
  on x86_64 (x87) but had 6 rows up to 4.3 × 10¹⁸ ulp off on aarch64 (the polyfill).
- **A correctly rounded log10 was tried for `henderson_hasselbalch` first** (`_km_log10_cr`, double-double over
  `_km_ln`): 6 near-cancellation rows ended up to 4.4 × 10¹⁸ ulp off, because glibc's log10 is not correctly rounded at
  base/acid = 0.8068…/2.6858… — and is not on 0.3–29 % of arguments, depending on the range (29 % in [½, 1)). glibc's
  log10 is Sun's e_log10.c composition over glibc's log (bit-identical on 500,000 seeded arguments and every golden one),
  so the port composes it the same way over the correctly rounded `_km_ln`: `_km_log10_ln` matches glibc except where
  glibc's log at the reduced argument is not correctly rounded (13 of 23,710 seeded arguments, none golden; identical
  bits on all three targets). The `math` shadow line `f64::log10 ~ _km_log10_ln` is 0 ulp on all 1,296 rows.
- **`_km_log10` stays** on the four S = 1 functions (and the benched `ph_from_h`): `_km_log10_ln` costs 1.85 µs a
  call, `_km_log10` 59 ns.
- The weak-acid / base and activity rows differ from glibc only through `_km_log10` and ganita's pow (1 ulp at most),
  the same on every target (both are + − × ÷ transcriptions); the Newton root itself is + − × ÷ and √.

### The weak acid / base Newton

Rust's private `charge_balance_root` / `checked_root` are transcribed operation for operation
(`_km_charge_balance_root` / `_km_checked_root`). The generator rebuilds the loop (`root_replica`), must reproduce the
oracle's pH bits or error on every row, and writes each row's exit into its note; `validate.py` recomputes the path
independently and checks the note. Over the 18,222 weak acid and base rows (Ka × C every decade 10⁻⁴⁰ … 10⁴⁰ ×
10⁻⁴⁰ … 10²⁰, seeded pairs over that box and over Ka 10⁻¹⁴ … 10, C 10⁻¹² … 10, the overflow cases, the edges and the
Rust tests' cases):

| Exit | Rows |
|---|---|
| `f(x) ≤ 0` (the iterates met the root; 9,327 of them at the starting bound, 0 updates) | 11,740 |
| relative step `step ≤ 10⁻¹²·x` | 6,356 |
| non-finite step (K·C or x³ overflows) → `ComputationError` | 74 |
| 50 iterations without acceptance | 0 |
| `checked_root` rejection | 0 |
| guard `Err` before the iteration (Ka or C not positive and finite) | 52 |

Updates per row: 0: 9,327 · 1: 3,432 · 2: 2,264 · 3: 1,547 · 4: 824 · 5: 483 · 6: 247 · 7: 46 — **at most 7 updates,
7 iterations entered**, as Rust's comment says. The private constants are typed inline: `CHARGE_BALANCE_REL_TOL`
(10⁻¹²) × ½ changes 11 of the 18,096 Ok rows and × 2 changes 8 (the seeded sweep over the realistic box was added so
that the corpus pins the tolerance from above too: before it, × 2 changed none; the change is one ulp, from accepting
one step earlier); `tests/solution.tcyr` pins it from both sides on the private helper with two of those decade rows.
**`CHARGE_BALANCE_MAX_ITER` (50) is not observable**: no row enters more than 7 iterations, so any cap ≥ 7 gives the
same corpus (a cap of 6 changes 88 rows); it is transcribed, as the flame solver's limits are (ADR 0003 amendment).
No golden row reaches `checked_root`'s rejection either (the start is a positive bound and the iterates decrease onto
the positive root); `tests/solution.tcyr` checks the helper directly.

Summary, every target: **11 modules, 0 failing; 111,103 ok, 0 failed, 0 measured, 10 pending (the M4 inorganic
constants), 441 accepted (ADR 0004's row and the 440 ADR 0002 #4 mapped Antoine rows).**

## 8. M3b: kinetics (2026-11-09)

Golden rows: `kinetics` 30,146 (`m_kinetics.rs`). Every class-B row is **0 ulp on all three targets**. `validate.py`
recomputes all 30,146 rows from Rust's code transcribed in Python (glibc's exp, expm1 and pow through Python's `math`)
and finds the corpus's bits on every one.

| Function | Rows | Class | Result, all three targets |
|---|---|---|---|
| `half_life_first_order` (every decade of k from the smallest subnormal to DBL_MAX; k = 1 is LN_2 exactly) | 1,491 | B | 0 ulp |
| `second_order_concentration`, `zero_order_concentration` (NaN propagates, −0.0 kept), `zero_order_half_life` | 987, 502, 262 | B | 0 ulp |
| `steady_state_intermediate`, `steady_state_rate`, `pre_equilibrium_rate`, `michaelis_menten` | 264, 190, 283, 370 | B | 0 ulp |
| `lineweaver_burk` (output `f:slope f:intercept`, the port's caller buffer, port plan §6.4) | 244 | B | 0 ulp |

**Typed constants pinned.** Rust's `std::f64::consts::LN_2` and private `FIRST_ORDER_TOLERANCE` (10⁻¹²) are typed inline
in `src/kinetics.cyr` (port plan §6.4), and `validate.py` requires each to change golden rows when perturbed: LN_2 ± 1 ulp
changes 1,355 / 1,327 of the 1,491 `half_life_first_order` rows and 2,511 / 3,239 of the 7,822 `nth_order_half_life` rows;
the tolerance × ½ / × 2 changes 20 / 26 rows (the orders 1 ± 10⁻¹² and the ulps either side). The tolerance ± 1 ulp changes
none: near 1 ± 10⁻¹², |n − 1| is a multiple of 2⁻⁵² (above 1) or 2⁻⁵³ (below), so only a change across a multiple can
show; `tests/kinetics.tcyr` pins the four boundary orders (1 + 4503·2⁻⁵² rejected, 4504·2⁻⁵² accepted; 1 − 9007·2⁻⁵³ /
9008·2⁻⁵³).

### The class-C functions: measured, not gated

> **Superseded by [ADR 0006](../adr/0006-correct-rounding-is-the-accuracy-target.md) (M3c-3, §10).** The six functions moved to
> `_km_cr_exp`, `_km_cr_expm1` and `_km_cr_pow` and are gated at 0 ulp against the corrected oracle; nothing is measured.
> The S and K tables below are the conditioning that made the rule fail, and the histograms the stdlib primitives'
> distances, kept as history.

The six class-C functions take exp (`f64_exp`), exp_m1 (`_km_expm1`) and powf (`ganita_f64_pow`), as briefed. Their rows
were replayed unbounded (*measured*), then `validate.py --sensitivity` measured S by the rule (every exp, exp_m1 and pow
result nudged ±1 ulp, one call at a time). The grids include **on purpose the rows where an exp or pow result is subnormal
and a prefactor scales it back into the normal range**: A·e^x with x between −745.2 and −708 and A up to DBL_MAX,
[A]₀·e^(−kt), Z·p·e^x, Eyring at low T, either Eyring factor subnormal and the other one huge, and [A]₀^(n−1) in the
nth-order denominator. There one ulp of the subnormal is a large relative change (all of it at 2⁻¹⁰⁷⁴), and S goes far
past the rule's limit:

| Function | Float rows | S (c) | K by the rule | Rows past K = 64 (with a subnormal exp / pow result) | S without those (no subnormal result, no flip) |
|---|---|---|---|---|---|
| `arrhenius_rate` | 9,232 | 4.4 × 10¹⁸ (1) | 8.8 × 10¹⁸ | 858 (858) | 2 (K 6, 8,128 rows) |
| `first_order_concentration` | 2,529 | 4.4 × 10¹⁸ (1) | 8.8 × 10¹⁸ | 855 (855) | 2 (K 6, 1,378 rows) |
| `nth_order_half_life` | 4,605 of 7,822 | 4.5 × 10¹⁵ (2), 10 branch flips | 1.8 × 10¹⁶ | 384 (382; 10 flips) | 4 (K 18, 7,294 rows) |
| `collision_theory_rate` | 2,228 | 4.4 × 10¹⁸ (1) | 8.8 × 10¹⁸ | 391 (391) | 2 (K 6, 1,669 rows) |
| `eyring_rate` | 1,556 | 1.0 × 10¹⁴ (1) | 2.1 × 10¹⁴ | 334 (334) | 2 (K 6, 1,183 rows) |
| `eyring_rate_from_activation` | 2,055 | ∞ (2): 5·10⁻³²⁴ nudged to 0 turns ∞·0 into NaN | ∞ | 676 (676) | 3 (K 14, 1,213 rows) |

(Worst rows: `arrhenius_rate(DBL_MAX, 6195.3555…, 1)` — e^−745.13 = 2⁻¹⁰⁷⁴ times DBL_MAX; `eyring_rate(30976777.65…,
5000)`; `nth_order_half_life(1.409…e−132, 7.381…e268, 3.451…)`, whose [A]₀^(n−1) ≈ 10⁻³²³. `validate.py --sensitivity`
lists them under "functions past K = 64". "Rows past K = 64" are those whose own S puts 2·S·c + 2 past 64; the 2 of
`nth_order_half_life`'s flips without a subnormal result are pow(DBL_MAX, 1) and pow(1, 1)·DBL_MAX at the overflow edge,
exact on both sides.)

**Decision (the user, 2026-11-09): functional parity, correctly rounded primitives.** The port's goal is the oracle's
results, errors and branches, with the best accuracy available — never glibc's rounding errors. So no primitive is built
to reproduce glibc's bits, and **these six functions stay measured, not gated**: the rule forbids a wider K and a thinner
grid, and their bound waits for a later step (ADR 0006) that makes the primitives correctly rounded and compares such rows
against the oracle's formula evaluated with correctly rounded results. The other kinetics functions are gated as usual.
Measured histograms (float outputs; Err rows have none):

| Function | x86_64 ELF and PE | aarch64 |
|---|---|---|
| `arrhenius_rate` | 0: 9,218 · 1: 13 · 2: 1 | 0: 8,922 · 1: 274 · 2: 34 · 3–16: 2 (max 5) |
| `first_order_concentration` | 0: 2,525 · 1: 2 · 2: 1 · 3–16: 1 (max 7) | 0: 2,429 · 1: 80 · 2: 11 · 3–16: 7 · >16: 2 (max 39) |
| `nth_order_half_life` | 0: 4,221 · 1: 308 · 2: 67 · 3–16: 7 · >16: 2 (max 4.9 × 10¹³) | = x86_64 |
| `collision_theory_rate` | 0: 2,223 · 1: 4 · 2: 1 | 0: 2,137 · 1: 75 · 2: 14 · 3–16: 1 · >16: 1 (max 23) |
| `eyring_rate` | 0: 1,551 · 1: 3 · 2: 1 · 3–16: 1 (max 5) | 0: 1,484 · 1: 59 · 2: 10 · 3–16: 3 (max 11) |
| `eyring_rate_from_activation` | 0: 2,006 · 1: 41 · 2: 6 · 3–16: 2 (max 4) | 0: 1,877 · 1: 136 · 2: 36 · 3–16: 6 (max 4) |

- The large distances are the subnormal rows: x87's exp (x86_64) is close to correctly rounded on subnormal results, the
  aarch64 polyfill rounds twice (`y·2^(k+1000)` then `× 2⁻¹⁰⁰⁰`), so aarch64 has more of them. `ganita_f64_pow` and
  `_km_expm1` are + − × ÷ transcriptions, so `nth_order_half_life` is the same on every target.
- **The two `nth_order_half_life` rows past 10¹³ ulp are exact half-way cases, and there the port is right and the oracle
  is not.** (3·2⁻²¹⁵)⁵ and (9·2⁻⁴³⁰)^2.5 are exactly 121.5·2⁻¹⁰⁷⁴: glibc 2.44's pow returns 121·2⁻¹⁰⁷⁴, ganita's the
  correctly rounded (ties-to-even) 122·2⁻¹⁰⁷⁴, and the half-life divides by it. (2⁻¹⁰⁷⁵ from pow(2, −1075), also a tie,
  rounds to 0 on both sides: Err.) A 60-digit decimal reference misjudges exact ties (it rounds pow(0.5, 1075) up to
  2⁻¹⁰⁷⁴); ADR 0006's reference needs exact rational arithmetic there.
- glibc 2.44's exp is correctly rounded on all 6,801 golden calls with x < −708 (2,118 distinct arguments) and on all but
  2 of 200,000 seeded arguments between −745.2 and −708.39; its pow on all 1,845 golden calls with a result under 2⁻¹⁰²¹.
  Recorded for ADR 0006; under the decision above it decides nothing. (MPFR corrects the pow figure, §9: the two exact
  ties are misrounded.)

Summary, every target: **12 modules, 0 failing; 119,044 ok, 0 failed, 22,205 measured (the six kinetics class-C
functions), 10 pending (the M4 inorganic constants), 441 accepted (ADR 0004's row and the 440 ADR 0002 #4 mapped Antoine
rows).**

## 9. M3c-1, ADR 0006: the corrected oracle (2026-11-09)

[ADR 0006](../adr/0006-correct-rounding-is-the-accuracy-target.md) makes correct rounding the accuracy target. A golden
row's reference is now the **corrected oracle**: Rust 1.2.0's operations as `validate.py` transcribes them, evaluated with
every transcendental primitive result correctly rounded by MPFR 4.2.2 (`scripts/oracle/mpfr_ref.py`: 53 bits, binary64's
exponent range, subnormalized, so exact ties and subnormal results are exact). Where glibc rounded every call of a row
correctly, that is the golden value. Where it didn't and the outputs change, `validate.py . --write-corrections` writes
the corrected outputs to `tests/golden/<module>.cr.tsv` (format: `scripts/oracle/README.md`), and the harness compares the
port against them. This step changes the reference and the harness only: the modules still call the primitives of §2–§8.
The correctly rounded primitives and the switch to them are M3c-2 / M3c-3.

**The harness rule** (`tests/parity_core.cyr`), for a row with a correction, under its class and its current bound:
- it passes against the corrected outputs: **accepted (ADR 6)**, counted quietly;
- it fails there but passes against the golden (misrounded) outputs: **measured, glibc-matching**. Transitional, M3c-1
  only: the port still uses a glibc-like primitive on that path, and M3c-3 makes this a failure;
- it matches neither: FAIL. A correction that no golden row takes fails its module too.

Rows without a correction are compared as before. The histograms are the distance from each row's reference (the corrected
outputs where there are some), and so are the shadow lines.

**The report format.** A function line gains `N accepted (ADR 6: a)`, `N measured (g match glibc's misrounding)` and, at
its end, `| ADR 6 rows: n, port = corrected c, = glibc's g` (the rows bit-identical to the corrected outputs and to the
golden ones). A module with a `.cr.tsv` gains a line `ADR 0006 corrected oracle, tests/golden/<m>.cr.tsv: n rows: …`
with every outcome. The summary line keeps its prefix and appends the two counts:

```text
=== parity summary: M modules, F failing | rows: O ok, X failed, Me measured, P pending, A accepted (ADR 6: a), g glibc-matching (measured) ===
```

`A` includes the `a` ADR 6 rows and `Me` the `g` glibc-matching rows, so a reader of the old line still gets the totals.
(Since M3c-3, §10, a glibc-matching row is a failure: the line ends `g glibc-matching (failed)` and `X` includes `g`.)

### The corrections on the current corpus

665 rows have a correction: `gas` 11, `kinetics` 323, `math` 96, `phase` 4, `reaction` 2, `solution` 229. None changes
shape (Ok ↔ Err, the Err variant, the root count); `validate.py` would follow and report such a row. The outcome is the
same on x86_64 ELF, x86_64 PE and aarch64. Where the bit-identical counts differ, aarch64's follow the `·`.

| Function | Rows | glibc misrounded | Outcome | Port = corrected | Port = glibc's |
|---|---|---|---|---|---|
| `f64::exp_m1` (`_km_expm1`) | 34 | expm1 | accepted (ADR 6) | 0 | 34 |
| `f64::log10` (`_km_log10`) | 48 | log10 | accepted | 48 | 0 |
| `f64::cos` (`f64_cos`) | 4 | cos | accepted | 1 | 3 |
| `f64::ln` (`f64_ln`) | 3 | log | accepted | 3 · 2 | 0 · 1 |
| `f64::powf` (`ganita_f64_pow`) | 3 | pow (2 of them x^2.5) | accepted | 1 | 2 |
| `f64::sin` (`f64_sin`) | 2 | sin | accepted | 1 | 1 |
| `f64::acos` (`ganita_f64_acos`) | 1 | acos | accepted | 0 | 1 |
| `f64::powf_base2` (`ganita_f64_pow(2, ·)`) | 1 | exp2 | accepted | 0 | 1 |
| `reaction::equilibrium_constant` | 2 | exp | accepted | 1 | 1 |
| `phase::antoine_pressure_mmhg`, `_pa` | 2 + 2 | pow(10, ·) | accepted | 1 + 1 | 1 + 1 |
| `gas::fugacity_coefficient_pr` | 6 | exp 5, log 1 | accepted | 6 · 5 | 0 · 1 |
| `gas::fugacity_pr` | 5 | exp 4, log 1 | accepted | 5 · 4 | 0 · 1 |
| `solution::ph_from_h_concentration`, `poh_from_oh_concentration` | 2 + 2 | log10 | accepted | 2 + 2 | 0 |
| `solution::weak_acid_ph` | 178 | log10 | accepted | 178 | 0 |
| `solution::weak_base_ph` | 39 | log10 | accepted | 39 | 0 |
| `solution::debye_huckel_extended` | 1 | pow(10, ·) | accepted | 1 | 0 |
| `solution::henderson_hasselbalch` | 7 | log10 | **glibc-matching (measured)** | 0 | 7 |
| `kinetics::nth_order_half_life` | 320 | expm1 318, pow 1, both 1 | measured (no bound) | 3 | 270 |
| `kinetics::eyring_rate` | 1 | exp | measured | 1 · 0 | 0 · 1 |
| `kinetics::eyring_rate_from_activation` | 2 | exp | measured | 1 · 0 | 1 · 2 |

So **335 rows are accepted under ADR 6, 7 are glibc-matching, and the 323 kinetics rows stay measured** (with the rest of
those six functions' rows, §8). 389 more rows make a misrounded call whose error doesn't reach the outputs:
`peng_robinson_z` 5, `peng_robinson_z_roots` 5, `fugacity_coefficient_pr` 9, `fugacity_pr` 10, `henderson_hasselbalch`
18, `weak_base_ph` 111 (14 − pOH absorbs it), `nth_order_half_life` 231.

- **"Accepted" is within the row's current bound, not bit-identical.** Where the port's primitive is glibc-like it
  passes with glibc's misrounded value: `f64::exp_m1` on all 34 rows (`_km_expm1` is fdlibm, which glibc's expm1 equals bit
  for bit), and 1–3 rows each of cos, ln (aarch64), powf, sin, acos, exp2, the equilibrium constant, Antoine and the
  fugacities on aarch64. At ADR 0006 §3's bound of 0 (M3c-3) these would fail; they are what M3c-2's primitives must fix.
- **ADR 0005's correctly rounded primitives.** glibc's cos misrounds 5 distinct golden arguments (20 calls), and the
  Peng–Robinson Newton polish absorbs every one: no root changes. Its log misrounds 5 (10 calls), and one of them (ln of
  1.0198…) changes both of that state's fugacity rows (accepted, ADR 6); acos and x^2.5 are correctly rounded on every
  golden call. The other 9 fugacity corrections are glibc's exp (1 ulp), where the port's exp (x87) is correctly rounded on
  x86_64; the aarch64 polyfill keeps glibc's value on one row of each function.
- **`henderson_hasselbalch`'s 7 rows** are where glibc's log10 misrounds base/acid: at 0.3004… under 5 near-cancellation
  rows (pKa = −log₁₀(base/acid) to within 2 ulp), and at 0.0660… and 8.3 × 10⁻⁶. The correctly rounded log10 is one ulp
  lower, so the 5 pH values each move down one step of 2⁻⁵³ (the exactly-zero row becomes −2⁻⁵³, the +2⁻⁵³ row 0).
  `_km_log10_ln` reproduces glibc's log10, so the port is the oracle's value there: up to 4.4 × 10¹⁸ ulp from the
  corrected one (0 against −2⁻⁵³). ADR 0006 replaces it with a correctly rounded log10 in M3c-3.
- **`nth_order_half_life`'s two exact half-way rows** ((3·2⁻²¹⁵)⁵ and (9·2⁻⁴³⁰)^2.5, §8), 4.9 × 10¹³ ulp from the oracle,
  are 0 ulp from the corrected oracle: the function's histogram maximum falls from 4.9 × 10¹³ to 13 ulp on every target.
- **The shadow lines** now show the correctly rounded primitives at 0 ulp on every `math` row (`_km_cos` 2,660,
  `_km_acos` 2,620, `_km_ln` 3,857, `_km_pow_2_5` 1,100) and `_km_log10_ln` 1 ulp off on exactly glibc's 48 log10 rows.
- **cbrt**: the oracle's (Rust's compiler-builtins, CORE-MATH) is correctly rounded on all 4,877 distinct golden arguments
  (the `math` rows and the Peng–Robinson cubic), so cbrt corrects nothing. glibc's own cbrt, which the oracle never calls,
  misrounds 2,445 of them (up to 3 ulp; about 45 % of random arguments, cbrt(2) included). ganita's is bit-identical to
  the oracle on every `math` row (class A).

**glibc 2.44's misroundings over the golden calls** (`validate.py`'s report; a call of the M2–M3b replicas is one
primitive evaluation inside a function's row, and the `math` rows are the primitives themselves):

| Primitive | `math` rows (misrounded) | Replica calls (distinct arguments) | Misrounded calls (distinct) |
|---|---|---|---|
| exp | 1,125 (0) | 29,966 (11,257) | 15 (10) |
| expm1 | 810 (34) | 7,741 (1,267) | 550 (109) |
| log | 3,857 (3) | 19,572 (8,877) | 10 (5) |
| log10 | 1,296 (48) | 24,603 (11,027) | 357 (215) |
| pow(x, y) | 1,750 (3) | 7,364 (1,757) | 2 (2: the exact ties) |
| pow(10, y) | 571 (0) | 3,239 (1,906) | 5 (3) |
| pow(x, 2.5) | (in pow's 1,750: 1,100 rows, 2 misrounded) | 593 (13) | 0 |
| exp2 (`powf_base2`) | 369 (1) | — | — |
| cos | 2,910 (4) | 18,444 (4,209) | 20 (5) |
| acos | 2,620 (1) | 6,148 (1,403) | 0 |
| sin | 710 (2) | — | — |
| atan2 | 1,000 (0) | — | — |

Every misrounding is 1 ulp. The `math` counts are the 60-digit `decimal` references' (§2, §4, §5), now decided by MPFR.
One earlier figure changes: §8's "glibc's pow is correctly rounded on all 1,845 golden calls with a result under 2⁻¹⁰²¹"
used the decimal reference, which misjudges ties. With MPFR it misrounds 2 of the 662 distinct arguments (1,851 calls),
the two ties above. Its exp is correctly rounded on all 6,802 calls with x < −708 (2,115 distinct arguments), as §8
says.

**`--sensitivity`** now decides "glibc is not correctly rounded here" with MPFR. Every S, c, K, worst row and count it
prints is unchanged, so no gated K moves.

Summary, every target: **12 modules, 0 failing; 118,702 ok, 0 failed, 22,212 measured (the six kinetics class-C functions
and 7 glibc-matching rows), 10 pending (the M4 inorganic constants), 776 accepted (335 under ADR 6, ADR 0004's row and the
440 ADR 0002 #4 mapped Antoine rows).**

## 10. M3c: every class-C row exact (2026-11-09)

[ADR 0006](../adr/0006-correct-rounding-is-the-accuracy-target.md), completed. M3c-1 made the reference the corrected oracle
(§9); M3c-2 built the correctly rounded primitives of `src/mathx.cyr` — `_km_cr_exp`, `_km_cr_expm1`, `_km_cr_exp10`,
`_km_cr_ln`, `_km_cr_log10` and `_km_cr_pow`, two-phase (Ziv: a fast path with a proven error bound and a rounding test,
a triple-double accurate path), on the MPFR-generated tables of `src/mathx_data.cyr` (`scripts/oracle/mathx_tables.py`),
verified against MPFR by `scripts/oracle/cr_verify.py` and `tests/mathx.tcyr`; M3c-3 moved every module onto them and
compares every class-C row exactly. **Every class-C function the port has is at bound 0, and every row is at 0 ulp from
its reference, on x86_64 ELF, x86_64 PE and aarch64.** Nothing is measured; no row is glibc-matching.

### The switch

Rust's operation order is kept everywhere; only the primitive changed.

| Module (functions) | Rust | Until M3c-3 | Now |
|---|---|---|---|
| `reaction::equilibrium_constant`, `phase::clausius_clapeyron`, `thermochem::vant_hoff_k`, `gas::fugacity_coefficient_pr` / `fugacity_pr`, the five exp functions of `kinetics` | `exp` | `f64_exp` (x87 on x86_64, the fdlibm polyfill on aarch64) | `_km_cr_exp` |
| `kinetics::nth_order_half_life` | `exp_m1`, `powf` | `_km_expm1` (fdlibm), `ganita_f64_pow` | `_km_cr_expm1`, `_km_cr_pow` |
| `phase::antoine_pressure_mmhg` / `_pa`, `solution::h_concentration_from_ph`, `debye_huckel_limiting`, `debye_huckel_extended`, `davies_activity` | `10.0_f64.powf(x)` | `ganita_f64_pow(10, x)` | `_km_cr_exp10(x)` (the same value as a correctly rounded pow(10, x)) |
| `solution::ph_from_h_concentration`, `poh_from_oh_concentration`, `weak_acid_ph`, `weak_base_ph` | `log10` | `_km_log10` (fdlibm) | `_km_cr_log10` |
| `solution::henderson_hasselbalch` | `log10` | `_km_log10_ln` (glibc's composition, ADR 0005 amendment M3a) | `_km_cr_log10` |
| `electrochemistry::nernst_potential` / `_25c`, `gas::fugacity_coefficient_pr` / `fugacity_pr` | `ln` | `_km_ln` (since M3c-2a a wrapper of `_km_cr_ln`) | `_km_cr_ln` |
| `gas::redlich_kwong_pressure` | `tc.powf(2.5)` | `_km_pow_2_5` (double-double, ADR 0005) | `_km_cr_pow(tc, 2.5)` |
| `gas::peng_robinson_z` / `_roots` (and the fugacities' cubic) | `acos`, `cos` | `_km_acos`, `_km_cos` (ADR 0005) | unchanged |

- **x^2.5.** `_km_pow_2_5` was correctly rounded only from 2⁻³⁸⁷ (below, its double-double product's error term underflows)
  and had no rounding test. Measured per call: `_km_pow_2_5` 85 ns, `_km_cr_pow(x, 2.5)` 130 ns (x = 126.2 and 647.1;
  `ganita_f64_pow` 185 ns). `redlich_kwong_pressure` now calls `_km_cr_pow(tc, 2.5)` on its whole range — one primitive
  with a proven bound, a rounding test and the exact / midpoint cases — and `_km_pow_2_5` is gone; the function is not
  benched in Rust, and its 45 ns are the price.
- **Removed, nothing calls them:** `_km_log10` and `_km_expm1` (M1's Rust libm transcriptions), `_km_log10_ln` (M3a), the
  `_km_ln` wrapper, `_km_pow_2_5` and the unused `_km_dd_div`. `phase`, `solution` and `kinetics` no longer include
  `lib/ganita.cyr`; `gas` does, for `ganita_f64_cbrt` (the oracle's cbrt, compiler-builtins', and ganita's are both
  correctly rounded on every golden argument, §9). `dist/kimiya.deps` is unchanged (math, string, vec, str, ganita,
  tagged): `mathx.cyr` keeps `lib/math.cyr` for `_km_cos`'s fallback.
- The Cyrius-only test groups that pinned glibc's bits now pin the correctly rounded ones: `tests/solution.tcyr`'s
  Henderson–Hasselbalch row (base/acid = 0.8068…/2.6858…) asserts log10 = `…69DB` (glibc `…69DA`) and the corrected
  oracle's pH −2⁻⁵³ (the oracle's +0.0). No ported Rust test changed.

### The harness

- **Bound 0** in `_par_c_bound` for all 27 kimiya class-C functions and for the `math` primitives `f64::exp`, `exp_m1`,
  `ln`, `log10`, `powf`, `powf_base10`, `powf_base2` and `acos`, each now dispatched to the port's correctly rounded
  primitive (`powf_base10` to `_km_cr_exp10`, what the modules call; `powf_base2`, glibc's exp2 in the oracle, to
  `_km_cr_pow(2, y)`); `f64::cos` goes to `_km_cos` at bound 0 where `_km_cos` is correctly rounded (|x| ≤ 8, and NaN / ±∞).
- **What stays on the stdlib, at its bound of 2:** `f64::sin` (`f64_sin`) and `f64::atan2` (`ganita_f64_atan2`), which have
  no correctly rounded port primitive yet — M4 adds them with their first callers (the dihedral, spectroscopy; ADR 0006
  item 1) — and the **247 `f64::cos` rows with a finite |x| > 8**, outside `_km_cos`'s correctly rounded range, where it is
  `f64_cos` (6 of them 1 ulp from the correctly rounded value). No kimiya function calls any of them on a golden row: the
  Peng–Robinson cos arguments are in [−2π/3, π].
- **glibc-matching is a failure.** A row whose port value fails against the corrected outputs but matches the oracle's
  misrounded ones fails its module (printed as `FAIL: (matches only the oracle's misrounded outputs, ADR 0006)`) and is
  counted on its own as well; the summary line ends `g glibc-matching (failed)` and `X failed` includes them. 0 on every
  target.
- **ADR 0004's row**, `f64::powf(−1, DBL_MAX)`, goes through `_km_cr_pow`, which gives 1: a plain ok, and its
  `_par_accepted` entry is gone. ADR 0004 stays the record of ganita's defect, and so does the new shadow line
  `f64::powf ~ ganita_f64_pow` (its one nan/inf mismatch).
- **Shadow lines** (never gated) now show the stdlib primitives the modules stopped calling, against the corrected oracle:
  `f64_exp` 45 rows at 1 ulp (aarch64: 99), `f64_ln` 0 (aarch64: 152), `ganita_f64_acos` 727 at 1 ulp and 1 at 2 (aarch64:
  743 and 2), `ganita_f64_pow` 153 at 1 ulp and ADR 0004's row; `_km_cr_pow(10, y)` is bit-identical to `_km_cr_exp10` on all
  571 `powf_base10` rows; the cos rows past 8 on their own line. The ADR 0005 shadows (`_km_cos`, `_km_acos`, `_km_ln`,
  `_km_pow_2_5`, `_km_log10_ln`) and the polyfill shadows are retired: those rows are the gated ones now.

### Every class-C row, all three targets

Bound 0 everywhere but the four `math` lines marked. "ADR 6" counts the rows compared against `tests/golden/<m>.cr.tsv`
(accepted under ADR 6); "floats" the compared float outputs (Err rows have none; the roots count each root). Every
function's histogram is the same on x86_64 ELF, x86_64 PE and aarch64, except `f64::atan2` on aarch64 (0: 798 · 1: 202).

| Function | Rows | Floats | ADR 6 | Primitives | ulp (every target) |
|---|---|---|---|---|---|
| `reaction::equilibrium_constant` | 1,083 | 1,030 | 2 | exp | 0 |
| `phase::clausius_clapeyron` | 849 | 815 | 0 | exp | 0 |
| `phase::antoine_pressure_mmhg` / `_pa` | 558 each (222 mapped, ADR 2) | 338 each | 2 each | exp10 | 0 |
| `gas::peng_robinson_z` | 4,663 | 4,603 | 0 | acos, cos | 0 |
| `gas::peng_robinson_z_roots` | 4,663 | 5,539 roots | 0 | acos, cos | 0 |
| `gas::fugacity_coefficient_pr` | 4,663 | 4,544 | 6 | acos, cos, ln, exp | 0 |
| `gas::fugacity_pr` | 4,663 | 4,544 | 5 | acos, cos, ln, exp | 0 |
| `gas::redlich_kwong_pressure` | 623 | 547 | 0 | pow(x, 2.5) | 0 |
| `thermochem::vant_hoff_k` | 1,055 | 1,019 | 0 | exp | 0 |
| `solution::ph_from_h_concentration` / `poh_from_oh_concentration` | 2,851 each | 2,838 each | 2 each | log10 | 0 |
| `solution::henderson_hasselbalch` | 859 | 831 | 7 | log10 | 0 |
| `solution::h_concentration_from_ph` | 439 | 439 | 0 | exp10 | 0 |
| `solution::weak_acid_ph` | 9,111 | 9,048 | 178 | log10 | 0 |
| `solution::weak_base_ph` | 9,111 | 9,048 | 39 | log10 | 0 |
| `solution::debye_huckel_limiting` / `davies_activity` | 503 each | 488 each | 0 | exp10 | 0 |
| `solution::debye_huckel_extended` | 538 | 505 | 1 | exp10 | 0 |
| `electrochemistry::nernst_potential` | 1,485 | 1,430 | 0 | ln | 0 |
| `electrochemistry::nernst_potential_25c` | 1,132 | 1,106 | 0 | ln | 0 |
| `kinetics::arrhenius_rate` | 9,256 | 9,232 | 0 | exp | 0 |
| `kinetics::first_order_concentration` | 2,529 | 2,529 | 0 | exp | 0 |
| `kinetics::nth_order_half_life` | 7,822 | 4,605 | 320 | expm1, pow | 0 |
| `kinetics::collision_theory_rate` | 2,297 | 2,228 | 0 | exp | 0 |
| `kinetics::eyring_rate` | 1,573 | 1,556 | 1 | exp | 0 |
| `kinetics::eyring_rate_from_activation` | 2,076 | 2,055 | 2 | exp ×2 | 0 |
| `f64::exp` | 1,125 | 1,125 | 0 | `_km_cr_exp` | 0 |
| `f64::exp_m1` | 810 | 810 | 34 | `_km_cr_expm1` | 0 |
| `f64::ln` | 3,857 | 3,857 | 3 | `_km_cr_ln` | 0 |
| `f64::log10` | 1,296 | 1,296 | 48 | `_km_cr_log10` | 0 |
| `f64::powf` | 1,750 | 1,750 | 3 | `_km_cr_pow` (ADR 0004's row ok) | 0 |
| `f64::powf_base10` | 571 | 571 | 0 | `_km_cr_exp10` | 0 |
| `f64::powf_base2` | 369 | 369 | 1 | `_km_cr_pow(2, y)` | 0 |
| `f64::acos` | 2,620 | 2,620 | 1 | `_km_acos` | 0 |
| `f64::cos`, \|x\| ≤ 8 or non-finite | 2,663 | 2,663 | 4 | `_km_cos` | 0 |
| `f64::cos`, finite \|x\| > 8 (**bound 2**) | 247 | 247 | 0 | `f64_cos` | 0: 241 · 1: 6 |
| `f64::sin` (**bound 2**) | 710 | 710 | 2 | `f64_sin` | 0: 690 · 1: 20 |
| `f64::atan2` (**bound 2**) | 1,000 | 1,000 | 0 | `ganita_f64_atan2` | 0: 797 · 1: 203 |

The 665 ADR 6 rows are the corrected rows of §9 (no new correction, below); on every one the port is bit-identical to the
corrected outputs except `f64::sin`'s, where `f64_sin` keeps glibc's value on 1 of its 2 rows (within its bound 2).

### The hard rows (ADR 0006 item 6)

The M2 functions gain the subnormal-exp-times-prefactor inputs M3b found outside their grids, hand-picked on targets
plus a seeded sweep (`scripts/oracle/src/m_*.rs`, fresh seeds, so no existing row moved; `grids::EXP_SUBNORMAL_X`, 14
exponents from −745.2 to −708.39, and `grids::subnormal_prefactors`, DBL_MAX, 10³⁰⁰, 2¹⁰⁰⁰, 10²⁵⁰ and 1; the exponent placed
with + − × ÷ only):

| Function | New rows | Hand-picked | Seeded | New outputs: normal · subnormal · 0 · Err |
|---|---|---|---|---|
| `reaction::equilibrium_constant` (K is the exp result) | 370 | 70: 14 exponents at T = 2, 298.15, 1500, 5000 and 10⁻³ K | 300: x in [−745.2, −708], T 10⁻¹ … 10⁴ K | 13 · 347 · 10 · 0 |
| `thermochem::vant_hoff_k` | 370 | 70: 14 exponents × 5 K₁ at 300 → 299 K | 300: K₁ 10²⁰⁰ … 10³⁰⁸, T₁, T₂ 100–2000 K | 348 · 11 · 11 · 0 |
| `phase::clausius_clapeyron` | 370 | 70: 14 exponents × 5 P₁ at 373.15 → 363.15 K | 300: P₁ 10²⁰⁰ … 10³⁰⁸, T₁, T₂ 150–700 K | 349 · 11 · 10 · 0 |
| `gas::fugacity_coefficient_pr` / `fugacity_pr` (and the state's Z and roots rows) | 344 states × 4 | 44: water 9.76–10.25 K, CO₂ 3.9–4.05 K, methane 1.7–1.75 K, P 10³ … 10⁷ Pa (water at 10.25 K and 5·10⁵ Pa: φ ≈ 2.4·10⁻³⁰⁹) | 300: 100 per gas over the same boxes, P 10³ … 10^7.5 Pa | φ: 51 · 245 · 0 · 48; f = φ·P: 133 · 163 · 0 · 48 |

(The 48 Err rows are states with ln φ below −745.13, where φ rounds to 0: `ComputationError`, on both sides.)

- `validate.py` recomputes every new row bit for bit from the transcription and through the corrected oracle. **None needs
  a correction**: glibc's exp and log are correctly rounded on every new call (exp: 31,764 golden calls now, 12,506
  distinct arguments, still the same 15 misrounded calls at 10 arguments; log 20,948 calls, 9,565 arguments, the same 10 at
  5). So these rows test the port's primitive, not glibc's: they are where a double-rounding exp shows.
- **What they showed.** With the stdlib's `f64_exp` in place of `_km_cr_exp` in the four modules (a scratch build, not
  committed), the functions are at most 1 ulp from the oracle on x86_64 (x87's exp is close to correctly rounded on
  subnormal results), but on aarch64 the polyfill rounds twice (`y·2^(k+1000)`, then `× 2⁻¹⁰⁰⁰`) and they reach
  **27 ulp** (`vant_hoff_k`), **15** (`fugacity_pr`) and **9** (`clausius_clapeyron`); `equilibrium_constant`, whose output
  is the exp result itself, at most 1. With `_km_cr_exp` every row is 0 ulp on every target.
- **Their conditioning** (`--sensitivity`, below): `vant_hoff_k` and `clausius_clapeyron` gain 306 and 303 rows past
  K = 64 (S up to 4.4 × 10¹⁸, all with a subnormal exp result), `fugacity_pr` 245 (S up to 1.6 × 10⁷) and
  `fugacity_coefficient_pr` S = 1,539 at the low-temperature states, where |ln φ| is about 700. Under the old rule none of
  them could have been gated; under ADR 0006 they are gated at 0.

### validate.py and `--sensitivity`

- The port model is the oracle's own code with correctly rounded primitives, which is the corrected oracle, so
  `SENS_RULES` (the `_km_log10_ln` model), the "S before" mode and the e_log10.c composition check are gone.
- `--sensitivity` is a diagnostic of conditioning (ADR 0006 item 3): it nudges **every** primitive result (but 0, ±∞, NaN
  and acos(±1)) one ulp, and prints S, c, the retired rule's K for comparison, and the calls where glibc is not correctly
  rounded. It reproduces the conditioning §5 and §7 measured "before": `peng_robinson_z_roots` S = 2²⁶,
  `redlich_kwong_pressure` 64, `nernst_potential` 8.8 × 10¹⁸, `henderson_hasselbalch` 4.4 × 10¹⁸, and §8's kinetics values.

### The corpus and the summary

Golden rows: `gas` 21,093 (+1,376), `phase` 3,646 (+370), `reaction` 1,558 (+370), `thermochem` 9,857 (+370); the
corrections are unchanged (665 rows: `gas` 11, `kinetics` 323, `math` 96, `phase` 4, `reaction` 2, `solution` 229), and a
second `--write-corrections` is byte-identical.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **12 modules, 0 failing; 143,071 ok, 0 failed, 0 measured,
10 pending (the M4 inorganic constants), 1,105 accepted (665 under ADR 6 and the 440 ADR 0002 #4 mapped Antoine rows),
0 glibc-matching.**

```text
=== parity summary: 12 modules, 0 failing | rows: 143071 ok, 0 failed, 0 measured, 10 pending, 1105 accepted (ADR 6: 665), 0 glibc-matching (failed) ===
```

## 11. M4b: organic, inorganic (2026-11-09)

Two new golden modules, every row 0 ulp from its reference on x86_64 ELF, x86_64 PE and aarch64 (the oracle's value, or
for 13 CFSE rows the exact value of ADR 0002 #12); neither module calls a
transcendental (inorganic's one primitive is √, IEEE), so no row has an ADR 0006 correction (`validate.py
--write-corrections` writes no new `.cr.tsv`, and the six existing ones are byte-identical).

| Function | Class | Rows | Grid | ulp (every target) |
|---|---|---|---|---|
| `BondType::energy_kj` | A | 45 | every variant | 0 |
| `Geometry::ideal_bond_angle` | A | 12 | every variant (`TShapedThreeLonePairs` → `KM_GEOMETRY_T_SHAPED`, ADR 0002 #6) | 0 |
| `FunctionalGroup::pattern` / `is_polar` / `hydrogen_bonding` | A | 16 each | every variant (`hydrogen_bonding` → `functional_group_is_hydrogen_bond_donor`, ADR 0002 #6) | — (text, flags) |
| `organic::predict_geometry` | A | 7,491 | the 0 … 15 square and every u8 of each argument against the other's edges (0 … 8, 15, 16, 127, 128, 254, 255) | — (`e:` / `n:`) |
| `organic::enthalpy_from_bonds` | B | 1,508 | empty lists, the Rust and integration tests' lists, every bond alone on each side × 9 counts to u32::MAX, self-cancellation, all 45 at once, 600 seeded lists | 0 |
| `inorganic::cfse_octahedral` | A | 512 | every u8 × both spins (Ok 0 … 10, Err beyond); **ADR 0002 #12**: 499 ok, 13 accepted (ADR 2) by name, where the port's exact (3·e_g − 2·t₂g)/5 differs from the oracle's | 0 from the exact value |
| `inorganic::unpaired_electrons_oct` | A | 512 | every u8 × both spins | — (integers) |
| `inorganic::delta_tet_from_oct` | B | 1,644 | the edges, two mantissas over every decade, DBL_MAX / 4 ± 1 ulp, 300 seeded; since M4c's follow-up 2¹⁰²² and its neighbours and 50 seeded Δ in [2¹⁰²², 2¹⁰²⁴) (**ADR 0002 #15**: 59 rows where Rust's Δ·4 overflows, mapped to the port's correctly rounded 4Δ/9 and accepted (ADR 2) by name) | 0 from CR(4Δ/9) |
| `Ligand::field_strength` / `is_strong_field` | A | 11 each | every variant | — |
| `inorganic::spin_only_moment` | B | 256 | every u8 | 0 |
| `inorganic::born_lande_lattice_energy` | B | 3,369 | each argument over the edges, both charges over 11 u32 probes, the Born exponent at 1 and the ulps above, every Madelung constant × Born exponent and mean × charges 1–3 × r₀ 1.5–4 Å, r₀ and M over every tenth decade (−∞ overflow, −0.0 underflow), 600 seeded salts | 0 |
| `inorganic::born_haber_lattice_energy` | B | 496 | each argument over the edges, the Rust tests' NaCl cycle, ∞ − ∞, signed zeros, 400 seeded | 0 |
| `inorganic::IONIC_RADII` / `IONIC_RADII[]` | A | 1 + 30 | every row | 0 |
| `inorganic::lookup_ionic_radius` | A | 8,320 | every table symbol × every i8; case, space and prefix variants, invalid symbols × −4 … 4 | 0 |

- **The constants resolved.** The ten `MADELUNG_*` / `BORN_EXP_*` are generated into `src/inorganic_data.cyr`, so the last
  10 pending `constants` rows are compared (class A, bit-identical): **0 pending** for the first time.
- **Class B on integers.** Every bond energy is an integer and every count a u32, so `enthalpy_from_bonds`'s terms and
  sums are exact (below 2⁵³): its rows pin the record handling, the −0.0 folds and broken − formed, not rounding.
- **ADR 0002 #12, the exact CFSE.** Rust's `t2g·(−0.4) + eg·0.6` is not exact: high-spin d⁵ is 3·(−0.4) + 2·0.6 = −2⁻⁵²
  (3 × 0.4 is a tie that rounds up), d¹⁰ −2⁻⁵¹, and 11 more cases miss the double nearest k/5 by 1–4 ulp. The port returns
  CR((3·e_g − 2·t₂g)/5), one division of an exact integer. The 13 rows keep the oracle's value in the corpus, with the
  exact value in their note; the harness recovers q = round(5 × oracle) (within 10⁻⁹), requires the port's value to be
  q/5 bit for bit, and prints each row as `accepted (ADR 2)`; the rows are class A, so no tolerance lets a wrong value
  through (a port computing q × 0.2 fails 5 of them, tried). The 9 rows where Rust's value is already exact are plain ok.
  The mapped rows' 0-ulp distance from the exact value is kept out of the histogram, which shows the 9.
- **Other formulas, reviewed under the same policy** (port plan §6.4): `delta_tet_from_oct` is already correctly rounded
  wherever its result is finite (Δ·4 is exact; 1,580 rows checked against exact rational arithmetic), and differs from
  CR(4Δ/9) only on the 5 rows where Δ·4 overflows — decided in M4c's follow-up: ADR 0002 #15 takes (Δ/9)·4 there, the
  correctly rounded 4Δ/9 (`validate.py` proves the port's value on all 1,644 rows and 40,000 seeded ones with `Fraction`;
  §12); Born–Landé's (1 − 1/n) differs from CR((n − 1)/n) on 332 of the 3,263 Ok
  rows (n = 7 among them), but the energy is a product of rounded constants with no exact value; it is left as Rust's,
  pending the user's call. The spin-only moment is correctly rounded already (n(n + 2) is an exact integer).
- **ADR 0002 #6.** The harness compares the renamed items' rows under the Rust names (16 `hydrogen_bonding` rows through
  the donor function, 2 rows naming `Geometry.TShapedThreeLonePairs` through `KM_GEOMETRY_T_SHAPED`) as plain class A
  and prints the count after the organic module. The new acceptor property (IUPAC 2011's criterion, weak acceptors
  included: every group but the alkane) has no golden rows (reference tests only); `validate.py` recomputes its column
  from the stated rule and `probe_tables.py` compiles it against the same rule.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **14 modules, 0 failing; 167,279 ok, 0 failed, 0 measured,
0 pending, 1,118 accepted (665 under ADR 6; under ADR 2, the 440 ADR 0002 #4 mapped Antoine rows and the 13 ADR 0002 #12
CFSE rows), 0 glibc-matching.**

```text
=== parity summary: 14 modules, 0 failing | rows: 167279 ok, 0 failed, 0 measured, 0 pending, 1118 accepted (ADR 6: 665), 0 glibc-matching (failed) ===
```

## 12. M4c: nuclear (2026-11-09)

One new golden module, 54,057 rows, every row 0 ulp from its reference on x86_64 ELF, x86_64 PE and aarch64: the oracle's
value, the corrected oracle's on 23 rows (ADR 6), the port's `Err` on 23 SEMF rows where the oracle returns NaN (ADR 0002
#3), or the exact value the note names on 1,812 `atoms_after_half_lives` and 208 `is_secular_equilibrium` rows (ADR 0002
#13, #14; with inorganic's 59 `delta_tet_from_oct` rows of #15, the user's decision of 2026-11-09 on M4c's review). The four class-C functions are on correctly rounded primitives (exp, expm1, ln and pow(2, ·)), in Rust's
operation order, at **bound 0**; the class-B ones use + − × ÷, √ and cbrt only.

| Function | Class | Rows | Grid | ADR | ulp (every target) |
|---|---|---|---|---|---|
| `nuclear::decay_constant` | B | 2,237 | the edges, every isotope, every decade from the smallest subnormal to DBL_MAX (× 1, 3, ln 2), t½ = 1 (LN_2 exactly), +∞ (λ = 0), seeded | — | 0 |
| `nuclear::atoms_remaining` | C (exp) | 1,575 | each argument over the edges, every isotope over 0.5–1000 half-lives, λt on 28 targets across exp's range × 8 N₀, **e^(−λt) subnormal × N₀ up to DBL_MAX** (`EXP_SUBNORMAL_X` × the prefactors; 300 seeded), realistic and wide sweeps | — | 0 |
| `nuclear::activity` | B | 543 | the edges against each other, every isotope, seeded | — | 0 |
| `nuclear::atoms_after_half_lives` | C (pow(2, ·)) | 3,350 | the edges, integer n over −1100 … −1000, −40 … 40, 1000 … 1100 and every 30th between, fractional n, **2⁻ⁿ subnormal × N₀ up to DBL_MAX** (n = 1022 … 1075.5 in quarters × 5 prefactors; 300 seeded), the tie at n = 1075, 2⁻ⁿ's over / underflow, seeded; for #13 N₀ = ±2^j, ±0, ±∞, NaN, exact subnormal ties, and 900 seeded n past both ends | **#13**: 1,812 rows mapped to the noted N₀/2ⁿ (564 integer n and 173 N₀ = ±2^j correctly rounded, 1,069 faithful, 6 scaleB) | 0 (from the oracle or the note) |
| `nuclear::time_for_fraction` | C (ln) | 5,693 | the edges, the Rust tests' Err paths in order, fractions at 1 and its ulps below, every 4th decade from 10⁻³²³ × λ over every 25th decade 10⁻³⁰⁰ … 10³⁰⁰, every isotope, 1 − 10⁻¹⁶ … 1 − 10⁻¹, seeded | — | 0 |
| `nuclear::mass_defect` | B | 594 | 16 u32 probes (0 … u32::MAX) on each side, the edges of the mass, the AME2020 He-4 and Fe-56 rows, seeded nuclei | — | 0 |
| `nuclear::binding_energy_mev` | B | 641 | the edges, every 3rd decade, seeded | — | 0 |
| `nuclear::binding_energy_per_nucleon` | B | 618 | the u32 probes on each side (the `checked_add` overflow, A = 0), the edges of the mass with A = 0 and the overflow first, seeded | — | 0 |
| `nuclear::semi_empirical_binding_energy` | B (cbrt, √) | 30,351 | **every Z ≤ A ≤ 3Z with A ≤ 300** (30,300 pairs, port plan §4), Z = 0, the u32 extremes, the Err region (z > a, a = 0) | **#3**: 23 rows, oracle NaN ↔ `Err(InvalidInput)`, accepted (ADR 2) and printed by name | 0 (30,328 finite rows) |
| `nuclear::q_value` | B | 386 | empty slices and the −0.0 folds, the Rust tests' D–T fusion both ways, each edge alone, ∞ − ∞, overflow, cancellation, U-235 fission, 300 seeded lists of 0–6 masses | — | 0 |
| `nuclear::decay_chain_two_step` | C (exp ×2, expm1 ×1–2) | 6,171 | each argument over the edges, every Err path in Rust's order, 16 λ × 16 λ × 12 t, N₀ over 6 values, λ₂ = λ₁(1 ± r) for r = 10⁻¹⁵ … 10⁻⁶ either side of 10⁻¹², **pairs on the threshold to the ulp of 10⁻¹²**, **e^(−λ₁t) and e^(−λ_min·t) subnormal × N₀ and N₀·λ₁**, every isotope pair at the parent's t½ and a day, realistic and wide sweeps | **ADR 6: 23** (glibc's expm1) | 0 |
| `nuclear::is_secular_equilibrium` | A | 1,698 | the edges against each other, λ_p at 0.01·λ_d and ± 1–2 ulp for 11 λ_d, the Rust tests' values, seeded; for #14 λ_p at RN(λ_d/100) ± 1 ulp over 300 signed magnitudes, the underflow of 0.01·λ_d, the overflow end | **#14**: 208 rows mapped to the exact λ_p < λ_d/100 | — (bool) |
| `nuclear::ISOTOPES` / `ISOTOPES[]` | A | 1 + 18 | every row | — | 0 |
| `nuclear::lookup_isotope` | A | 181 | every label; its lower- / upper-case forms, a leading / trailing space, without the hyphen, every proper prefix; `""`, `Xx-999`, `C-12`, `Tc-99`, `Tc-99M`, `Carbon-14`, … | — | 0 |

By class: A 1,898, B 35,370, C 16,789 rows.

- **The corrected oracle.** glibc's expm1 misrounds 31 of the module's calls; 23 rows change (all `decay_chain_two_step`,
  through N_C = −N₀·expm1(−λ₁t) − N_B or the Bateman growth term) and go to `tests/golden/nuclear.cr.tsv`; 8 absorb the
  error. glibc's exp, log and exp2 are correctly rounded on every nuclear call (exp2: 2,421 calls, 1,458 distinct
  arguments), so the hard rows below test the port's primitives, not glibc's. A second `--write-corrections` leaves the
  six existing `.cr.tsv` files byte-identical. On all 23 the port is bit-identical to the corrected outputs; 0 match
  glibc's.
- **The hard rows** (ADR 0006 item 6): 370 `atoms_remaining` rows, 1,105 `atoms_after_half_lives` rows and 554
  `decay_chain_two_step` rows have a subnormal primitive result scaled back by a prefactor (`--sensitivity`: S up to
  4.4 × 10¹⁸; without them `atoms_remaining` and `atoms_after_half_lives` have S = 2, K = 6 under the retired rule).
  `decay_chain_two_step` has 2,538 rows past K = 64, the 554 subnormal ones and rows where a nudged result overflows
  N₀·λ₁·e^(−λ_min·t) to ∞ (S = ∞), and S = 6 over the other 3,588. All are gated at 0 like every other row; since
  ADR 0002 #13 the `atoms_after_half_lives` ones are compared with the noted N₀/2ⁿ (the port no longer multiplies by a
  subnormal 2⁻ⁿ there), so the subnormal pow they exercised is tested by the `math` rows, `nth_order_half_life` and
  `cr_verify.py`.
- **ADR 0002 #3.** The 23 Err-region rows keep the oracle's NaN with the port's `Err(InvalidInput)` in their note; the
  harness maps NaN ↔ that `Err` (an `Ok` or another code fails), prints each row as `accepted (ADR 2)` and then
  `ADR 0002 #3 SEMF Result: 23 … rows …, 30328 finite rows compared as values (class B)`. `validate.py` checks that the
  note sits on exactly the NaN rows and that those are exactly z > a or a = 0.
- **The equal-rate threshold.** 946 Ok chain rows take Rust's limit branch (360 with λ₁ = λ₂ exactly) and 5,180 the
  Bateman form; on 738 the branch moves when 10⁻¹² moves one ulp either way, so the typed tolerance is pinned to the ulp
  (`validate.py`: 108 and 158 rows change for ± 1 ulp, 198 and 148 for × ½ and × 2).
- **The typed constants** (`validate.py`'s pinning): LN_2 ± 1 ulp changes 2,044 / 2,005 `decay_constant` rows; the SEMF
  coefficients 8,116 – 19,404 rows each (the pairing δ 35 / 39), the asymmetry's 4 16,798. (The secular 0.01 left with
  ADR 0002 #14.)
- **ADR 0002's inexact-formula policy** (port plan §6.4, "Decided in M4c"). The review found `atoms_after_half_lives`
  missing the exact N₀/2ⁿ on 20 rows of the first corpus (all where 2⁻ⁿ over- or underflows), `is_secular_equilibrium`
  disagreeing with the exact λ_p < λ_d/100 on 66, and M4b's Δ_tet overflow; the user decided "fix exactly" (ADR 0002
  #13–#15). `decay_constant`'s LN_2/t½ (1 ulp from CR(ln 2/t½) on 476 of 2,175 rows) keeps Rust's operations: ln 2/t½ is
  irrational.
- **ADR 0002 #13, #14, #15 — the mapping.** A row where the port's value differs from the oracle's keeps the oracle's,
  and its note names the port's (`[ADR 0002 #13: the port returns <how> = <x> (f:<bits>)]`, `… #14 … (i:1)]`), written by
  the generator in integer arithmetic. `validate.py` proves every note with `Fraction` (and MPFR for CR(2⁻ᶠ) and
  CR(2^(j − n))) and checks that the notes sit exactly where the values differ; the harness reads the value from the note,
  requires the port's bit for bit (anything else fails) and prints the row by name as `accepted (ADR 2)`. On every target
  all 1,812 + 208 + 59 match. Integer-n and power-of-two rows are correctly rounded; the 1,069 noted faithful-path rows (of
  1,121 on that path) are within one ulp of N₀/2ⁿ, correctly rounded on 743 and nearer it than Rust's value on 1,087, as
  near on 28, farther on 6 (by one ulp: N₀·CR(2⁻ⁿ) with a 51–52-bit subnormal 2⁻ⁿ landing right by chance, at n = 1022.25 …
  1023.5); a 4,000-pair sweep beyond the corpus is correctly rounded on 82 % and faithful on all. (M4d made this path
  correctly rounded too, `_km_cr_exp2_scaled`: §14. The figures here are M4c's.) #14's comparison is
  replayed against `Fraction` on 99,940 seeded boundary pairs, #15's (Δ/9)·4 on 20,000 Δ in [2¹⁰²², 2¹⁰²⁴), with
  Rust's form checked on 20,000 more below.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **15 modules, 0 failing; 219,266 ok, 0 failed, 0 measured,
0 pending, 3,243 accepted (688 under ADR 6; under ADR 2, the 440 ADR 0002 #4 Antoine rows, the 13 #12 CFSE rows, the 23 #3
SEMF rows, and the 1,812 #13, 208 #14 and 59 #15 exact-value rows), 0 glibc-matching.** (Before the follow-up:
219,444 ok and 1,164 accepted, on 52,211 nuclear and 15,107 inorganic rows.)

```text
=== parity summary: 15 modules, 0 failing | rows: 219266 ok, 0 failed, 0 measured, 0 pending, 3243 accepted (ADR 6: 688), 0 glibc-matching (failed) ===
```

## 13. M4a: correctly rounded sin, cos, atan2 and acos (2026-11-09)

ADR 0006 item 1's trigonometry, built and verified as M3c-2's primitives were: `_km_cr_sin`, `_km_cr_cos`, `_km_cr_sincos`,
`_km_cr_atan2` and `_km_cr_acos` in `src/mathx.cyr`, each two-phase (Ziv: a fast path with a proven error bound and a
rounding test, a triple-double accurate path), + − × ÷, √ and integer bit operations only, on tables `mathx_tables.py`
generates from MPFR. No module called them in M4a; M4d moved gas.cyr and the `math` corpus onto them (§14).

- **sin, cos, sincos** — the whole double range. |x| < 2²⁰: Cody–Waite reduction by π/2 = P1 + … + P5 (P1, P2 at 33 bits, so
  k·P1 and k·P2 are exact); |x| ≥ 2²⁰: Payne–Hanek, the 288 bits of 2/π from x's exponent on (1,344 bits generated from
  MPFR and checked against Machin's formula in integers) multiplied by the significand in exact 32-bit columns, the
  fraction centred and summed into a triple-double. The reduced r is split at i/256 and sin/cos(i/256) read from a
  four-word table; the fast path's short polynomials leave |hi + lo − f| < 2⁻⁶⁸·|U_A| + 2⁻⁶⁹·|hi| + the reduction's error
  (measured at most 0.17 of the bound over 750,000 arguments against 400-bit MPFR); the accurate path is a triple-double
  Taylor series and the table's four words (below 2⁻¹⁴⁸ relative by the operation count, 2⁻¹³⁸ at worst through the
  reduction; measured 2⁻¹⁵⁶·⁷). The reduction rests on `mathx_tables.py`'s continued-fraction bound: no double is within
  4.687 × 10⁻¹⁹ of a nonzero multiple of π/2, attained by Lefèvre and Muller's 6381956970095103·2⁷⁹⁷. Lefèvre and Muller's
  worst cases (sin on [2⁻²⁴, 2 + 4675/8192], cos on [2⁻²⁵, 12867/8192]) and Hanrot et al.'s large-argument ones are well
  inside the accurate path's bound.
- **atan2** — never rounds y/x: with c = j/256 near n/d, atan(n/d) = atan(c) + atan(δ), δ = (n − c·d)/(d + c·n) from exact
  partial products (c has 8 bits, the inputs are split on a 2⁻⁴⁴ grid); atan(j/256) is a triple-double table, and the octant
  offsets 0, π, π/2 triple-doubles. Fast path: δ by Dekker's division and a degree-9 odd polynomial (2⁻⁶⁹·⁴⁴ relative;
  measured 2⁻⁷⁰·⁸); accurate path: a triple-double long division and the series to δ¹⁹ (2⁻¹⁴⁹; measured 2⁻¹⁵⁶·⁹). A quotient
  below 2⁻⁵⁹ is rounded directly (π/2, π, or the quotient itself, its exact subnormal midpoints broken toward zero), and C99
  Annex F's special values are glibc's and MPFR's on all 361 special pairs.
- **acos** — atan2(√(1 − x²), x): 1 − x² as a double-double ((1 − |x|)·(1 + |x|) above ½, exact by Sterbenz) on the fast path,
  an exact four-term sum on the accurate one, √ by one and two Newton steps; acos(±1), acos(±0) and the tiny |x| exact.
- **`_km_td_norm`** — the accurate atan and acos paths divide, and take the square root of, triple-doubles formed after a
  cancellation (n − c·d; the residual w − s²). `_km_td_add`'s last renormalisation does not see its rounded third-order term,
  so after a cancellation its leading word can be far from the sum, while each correction of the long division and the
  Newton step is q = r₀/b₀ from the leading word and assumes it is the sum to 2⁻⁵². `_km_td_norm` (two bottom-up TwoSum
  passes, exact) renormalises before each division and correction: it is what makes `_km_td_div`'s 2⁻¹⁵¹ and
  `_km_td_sqrt`'s 2⁻¹⁵⁰ hold, and with it the accurate paths agree with MPFR on every argument below.

**Verification** (`scripts/oracle/cr_verify.py`, every result bit for bit against MPFR 4.2.2; the same run in M4d):

| Function | Arguments | Accurate path forced | Mismatches (ELF · PE · aarch64) | Fast path falls back |
|---|---|---|---|---|
| sin | 1,129,805 | 100,225 | 0 · 0 · 0 | 79 (7.0 × 10⁻⁵) |
| cos | 1,129,805 | 100,225 | 0 · 0 · 0 | 98 (8.7 × 10⁻⁵) |
| sincos (both, against sin and cos) | 1,129,805 | 100,000 | 0 · 0 · 0 | 177 (1.6 × 10⁻⁴) |
| atan2 | 1,014,417 pairs | 100,411 | 0 · 0 · 0 | 19 (1.9 × 10⁻⁵) |
| acos | 1,026,077 | 100,065 | 0 · 0 · 0 | 14 (1.4 × 10⁻⁵) |

The arguments: every binade up to 2¹⁰²³, the Peng–Robinson range [−2.2, 3.2], RN(kπ/2) ± ulps for k < 2⁴⁰ and in every
binade the doubles nearest a multiple of π/2 (from the continued fraction of 2^(e − 52)·2/π), the FFT angles −2π/n, the
Cody–Waite / Payne–Hanek edge, the table edges, tiny |x|; atan2 over every quadrant and exponent difference, results near
±π and ±π/2, subnormal and midpoint quotients, |y/x| near the table points and 1, bond and dihedral angles at Å and metre
scale; acos dense near ±1 and 0, over every binade and at the branch points ½ and 1/√2; the published hard cases. The three
targets give the same bits and fast-path flags on every argument. `tests/mathx.tcyr` holds the special values, hard cases,
Payne–Hanek arguments, sincos, atan2's sign and zero matrix and acos values (MPFR's bits), and seeded fast / accurate
agreement.

**Cost** (`tests/kimiya.bcyr`, M4a): `cr_sin` 74 ns (`f64_sin` 37), `cr_cos` 82 (`f64_cos` 40), `cr_sincos` 115, `cr_atan2`
113 (`ganita_f64_atan2` 53), `cr_acos` 140 — against ADR 0005's double-double `_km_acos` 5.8 µs and `_km_cos` 1.68 µs, which
gave the same bits as the new functions on all 1,026,077 acos and 494,663 cos (|x| ≤ 8) arguments.

## 14. M4d: potential, the trig switch, ADR 0002 #13 completed, #16–#18 (2026-11-09)

### The trig switch

gas.cyr's Peng–Robinson cubic calls `_km_cr_acos` and `_km_cr_cos` (ADR 0005's `_km_acos` and `_km_cos` before): **every gas
row keeps its bits** — `peng_robinson_z` 4,603 values, `peng_robinson_z_roots` 5,539 roots, `fugacity_coefficient_pr` and
`fugacity_pr` 4,544 values each (6 and 5 of them ADR 6 rows), all 0 ulp on every target, as before. `_km_cos`, `_km_acos`
and their helpers (`_km_dd_cos_sin`, `_km_dd_asin`, `_km_dd_add`, `_km_dd_mul`, `_km_dd_div_d`, `_km_dd_sqrt`) are removed;
`src/mathx.cyr` no longer includes `lib/math.cyr`.

The `math` corpus's trigonometry is gated on the correctly rounded primitives at bound 0:

| Row | Port primitive | Rows | ADR 6 | ulp (every target) | Shadow (never gated), against the corrected oracle |
|---|---|---|---|---|---|
| `f64::sin` | `_km_cr_sin` | 710 | 2 (both = corrected) | 0 | `f64_sin`: 0: 690 · 1: 20 |
| `f64::cos` (\|x\| > 8 included) | `_km_cr_cos` | 2,910 | 4 | 0 | `f64_cos`: 0: 2,828 · 1: 82 |
| `f64::acos` | `_km_cr_acos` | 2,620 | 1 | 0 | `ganita_f64_acos`: 0: 1,892 · 1: 727 · 2: 1 (aarch64 1,875 · 743 · 2) |
| `f64::atan2` | `_km_cr_atan2` | 1,000 | 0 | 0 | `ganita_f64_atan2`: 0: 797 · 1: 203 (aarch64 798 · 202) |

Until M4d `f64_sin` (20 rows at 1 ulp), `ganita_f64_atan2` (203) and `f64_cos` past \|x\| = 8 (6) were gated at the stdlib's
2 ulp. **No golden transcendental row is on the stdlib any more.** What still is: `f64::cbrt` (`ganita_f64_cbrt`, class A:
correctly rounded, as the oracle's is on every golden argument, §9), and the exact operations `sqrt` (IEEE), `abs`,
`floor`, `trunc` and `clamp` (`f64_clamp`), which need no port version.

### potential

One new golden module, 26,938 rows, every row 0 ulp from its reference on x86_64 ELF, x86_64 PE and aarch64:

| Function | Class | Rows | Grid | ADR | ulp |
|---|---|---|---|---|---|
| `potential::lennard_jones` | B | 2,105 | each argument over the edges (Ar's values, unit values), the Rust tests' values, r/σ 0.5–100 at Å and metre scale, σ/r at (σ/r)⁶'s and (σ/r)¹²'s over- and underflow, 600 seeded; ε ≥ 2¹⁰²² (6 edges × 10 ratios × 2 scales, 300 seeded) | **#17**: 180 rows | 0 |
| `potential::lj_equilibrium_distance` | C (Rust's powf) | 6,961 | the edges, every decade × 1 and 3.4, every power of two 2⁻¹⁰⁷⁴ … 2¹⁰²³, the 81 doubles around DBL_MAX/2^(1/6), 3,000 seeded over every binade (both signs), 500 Å-scale σ | **#16**: 1,041 rows | 0 |
| `potential::morse` | C (exp) | 2,580 | each argument over the edges, the Rust tests' values, HCl at metre scale over 0.5–5 r_e, a(r − r_e) on targets across exp's range, **1,600 near-cancellation rows** (\|a(r − r_e)\| from 10⁻¹⁷ to 1, both signs), 600 seeded | — | 0 |
| `potential::morse_width_parameter` | B | 4,509 | the edges, the HCl values, every decade of each argument, 400 seeded; D_e ≥ 2¹⁰²³ (4 edges × 9 μ × 4 ω, 300 seeded) | **#18**: 181 rows | 0 |
| `potential::coulomb`, `coulomb_force` | B | 1,930 each | the edges, the Rust tests' charges, every decade of r, the intermediates' over- and underflow, 600 seeded | — | 0 |
| `potential::distance_3d` | B | 846 | the Rust tests' points, each coordinate over the edges, 12 scales from 2⁻¹⁰⁵⁰ to 10³⁰⁰ (squares over- and underflowing), 700 seeded | — | 0 |
| `potential::bond_angle` | C (atan2) | 3,156 | the Rust tests' geometries, tiny angles near 0 and π, each coordinate over the edges, 14 scales, −0.0 coordinates, **80 scans across the 10⁻¹² coincidence threshold to the ulp** (A − B = (0, 0, δ) exactly), 1,000 seeded | ADR 6: 1 | 0 |
| `potential::dihedral_angle` | C (atan2) | 2,921 | the Rust tests' geometries, trans / cis / gauche ±60° / ±90° / ±120° with ±0.0 z-terms at four scales, every sign of the 7 zero coordinates of the Rust test's trans and cis geometries (384 rows; 12 where atan2 gives −π and Rust reports π, 16 of −0.0), each coordinate over the edges, 10 scales from 2⁻¹⁰⁵⁰ to 10¹⁵⁵, consecutive atoms coinciding, **80 scans across the 10⁻²⁰ collinearity threshold to the ulp**, 1,000 seeded | — | 0 |

By class: B 11,320, C 15,618 rows.

- **The corrected oracle.** glibc's atan2 misrounds 1 of the module's 4,439 atan2 calls (2,836 distinct arguments): one
  bond-angle row changes and goes to `tests/golden/potential.cr.tsv`; the port is bit-identical to the corrected value.
  glibc's exp misrounds one Morse call without changing its row, and its exp2 at RN(1/6) is correctly rounded
  (RN(2^(1/6)) = 0x3FF1F59AC3C7D6C0, which is why #16's misses are the second rounding).
- **The hard rows** (ADR 0006 item 6). The Morse near-cancellation rows put `morse`'s S at 8.4 × 10¹⁸ on 1,844 rows
  (`--sensitivity`; S = 30 elsewhere): 1 − e^y cancels, so a 1-ulp exp result changes x = 1 − e^y in its leading bits; only
  a correctly rounded exp meets them. `dihedral_angle` has S = 9.2 × 10¹⁸ on the 12 −π → π rows (a nudged −π is no longer
  ≤ −π, and the result flips sign) and 1 elsewhere; `bond_angle` 1, `lj_equilibrium_distance` 2. All are gated at 0.
- **The tolerances** — Rust's private 10⁻¹² (squared at run time) and 10⁻²⁰, typed inline: `validate.py` changes 544 / 454
  bond-angle rows with 10⁻¹² ± 1 ulp (926 / 1,004 with × ½ / × 2) and 108 / 140 dihedral rows with 10⁻²⁰ ± 1 ulp (528 / 642),
  so the corpus pins both to the ulp; the π of the −π mapping (12 rows), Lennard-Jones' 4.0 and the width's 2.0 too.
- **ADR 0002 #16, #17, #18** (ADR 0002's M4d addition). #16: the port returns σ·2^(1/6) rounded once
  (`_km_cr_sixth_root2_mul`); Rust's σ·RN(2^(1/6)) is correctly rounded on 5,914 of the 6,955 finite nonzero σ rows and one
  ulp off on 1,041 (and on 4,117 of 20,000 seeded σ); `validate.py` proves every value exactly (x·2^(1/6) > t ⟺ 2x⁶ > t⁶,
  each candidate's midpoints compared in `Fraction`), and `mathx_tables.py`'s continued fraction of 2^(1/6) (min over
  q ≤ 2⁵⁴ of \|q·2^(1/6) − p\| = 2⁻⁵⁴·¹⁴) proves that the triple-double product, within 2⁻¹⁰²·⁶ ulp, needs no rounding test.
  #17: 180 of the 382 Ok rows with ε ≥ 2¹⁰²² differ ((ε·d)·4 = RN(4·ε·d); Rust ±∞ or NaN); Rust's (4·ε)·d is proven
  RN(4·ε·d) on every other finite row. #18: 181 of 409 Ok rows with D_e ≥ 2¹⁰²³ differ ((μ·½)/D_e = RN(μ/(2·D_e)); Rust's
  a = 0), proven on them and on 20,000 seeded pairs.
- **Reviewed and kept as Rust's** (no single exact value; reported to the user): (σ/r)⁶ and (σ/r)¹²'s over- and
  underflow, k·q₁·q₂ and r·r's, the squared coordinates' in the geometry, `morse`'s r − r_e overflow and subnormal D_e·x.
  The grids include them, so a later decision can be measured. (The geometry's: fixed in M4e-2 as ADR 0002 #20, §16.)

### ADR 0002 #13 completed

`atoms_after_half_lives` past the normal range is `_km_cr_exp2_scaled(N₀, −n)`, N₀·2⁻ⁿ rounded once for every N₀ and n:
with N₀ = s·2^j and −n = k + f (k = trunc(−n)), the exact s·2^(j + k) when f = 0, and otherwise 2^f from exp's fast core
(f·ln 2 as a double-double, within 2⁻⁹⁶·⁹), s·2^f as an exact TwoProduct plus a rounded tail (within 1.8·2⁻⁷⁰), exp's
rounding test at the final scale (normal, or the subnormal grid) with err = 2⁻⁶⁸, and the triple-double accurate path when
it fails (exp's accurate core, `_km_td_mul_d`, `_km_cr_finish`: below 2⁻¹⁵⁰). 2^f is irrational for a non-zero double f in
(−1, 1), so there are no ties to break.

| Check | Arguments | Result |
|---|---|---|
| `cr_verify.py`'s `exp2s` against `mpfr_ref.scaled_exp2` (2^f to 400 bits, bounded from both sides) | 611,518 seeded pairs (nuclear's edge 151,290, subnormal results 120,000, the overflow end 50,000, exact scalings and ties 60,000, small and near-2200 \|y\| 80,000, every binade × y in [−2300, 2300] 150,000, 228 special pairs), 100,228 through the accurate path alone | 0 mismatches on x86_64 ELF, x86_64 PE and aarch64, the same bits and flags; the fast path falls back on 10 (1.6 × 10⁻⁵) |
| `validate.py` | every one of the 2,505 golden rows where 2⁻ⁿ is not a normal double, and 4,000 seeded pairs | each CR(N₀/2ⁿ) by MPFR and by a 60-digit 2⁻ᶠ with exact rational rounding |
| the generator (`exact::cr_exp2_frac`) | every golden row with a fractional n | 2⁻ᶠ to 320 bits in integers, two-sided; agrees with the port on every row |
| `tests/mathx.tcyr` | 57 MPFR values (specials, ties, subnormal and overflow edges, eight found fast-test failures) and 4,000 seeded fast / accurate pairs | all equal |

1,810 golden rows now carry the port's value in their note (564 integer n, 173 N₀ = ±2^j, 1,067 fractional n, 6 scaleB);
1,812 did with M4c's faithful values, which were one ulp off on 378 of the 1,121 fractional-n rows. Rust's own value is
correctly rounded on 686 of the 2,505 edge rows.

### The corpus and the summary

Golden rows: `potential` 26,938 (new) and its 1 corrected row; `nuclear`'s notes rewritten (1,810 #13 rows); every other
file byte-identical, and a second `--write-corrections` leaves the eight `.cr.tsv` files unchanged.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **16 modules, 0 failing; 244,803 ok, 0 failed, 0 measured,
0 pending, 4,644 accepted (689 under ADR 6; under ADR 2, 440 #4 Antoine, 13 #12 CFSE, 23 #3 SEMF, 1,810 #13, 208 #14,
59 #15, 1,041 #16, 180 #17 and 181 #18 rows), 0 glibc-matching.**

```text
=== parity summary: 16 modules, 0 failing | rows: 244803 ok, 0 failed, 0 measured, 0 pending, 4644 accepted (ADR 6: 689), 0 glibc-matching (failed) ===
```

**A note for CI.** Two `cyrius test --win` runs at once under wine have printed a truncated parity run and still exited 0.
The harness can't tell (its exit status and output are what wine hands back), so a gate must check that the summary line
above is present; M4d's runs were made one target at a time.

## 15. M4e: spectroscopy, the FFT transcription, ADR 0002 #19 (2026-11-09)

One new golden module, 52,985 rows, every row 0 ulp from its reference on x86_64 ELF, x86_64 PE and aarch64: the oracle's
value, the corrected oracle's on 118 rows (ADR 6), or the exact value the note names on 1,654 rows (ADR 0002 #19). The
three class-C functions are on correctly rounded primitives (exp10, log10, and sin / cos for the FFT's twiddles), in
Rust's and hisab 1.4.0's operation order, at **bound 0**; the class-B ones use + − × ÷ and √ only (the Rydberg formula
and the isotope pattern included: no transcendental, §5's examples notwithstanding).

| Function | Class | Rows | Grid | ADR | ulp (every target) |
|---|---|---|---|---|---|
| `spectroscopy::absorbance` | B | 560 | each argument over the edges, the Rust tests' ε = 100, l = 1, c = 0.01, the products' over- and underflow, seeded | — | 0 |
| `spectroscopy::transmittance` | C (pow(10, ·)) | 2,587 | the edges, every integer −330 … 330 (10⁰ … 10²² exact, 10²³ a tie), A over exp10's range in steps of 0.8, **subnormal results** (A in 307.6 … 323.6), the Rust tests' values, seeded | **ADR 6: 3** (glibc's pow) | 0 |
| `spectroscopy::absorbance_from_transmittance` | C (log10) | 2,515 | the edges, every decade × 4, 1 and the 40 ulps below it (A ≈ 0), the round trips T(A) for A = −10 … 165, (0, 1] seeded uniformly and log-uniformly | **ADR 6: 115** (glibc's log10) | 0 |
| `spectroscopy::concentration_from_absorbance` | B | 564 | each argument over the edges (the guards' order), the Rust tests' values, ε·l over- and underflowing, seeded | — | 0 |
| `spectroscopy::photon_energy_from_frequency`, `photon_energy_from_wavelength`, `wavelength_from_energy`, `frequency_from_wavelength`, `joules_to_ev`, `ev_to_joules` | B | 1,890 each | the edges, every decade × 1 and 5 from 10⁻³²³ to 10³⁰⁸, the visible 380–780 nm, the Rust tests' values, seeded | — | 0 |
| `spectroscopy::bohr_energy_level` | B | 5,120 | **every u8 Z × 20 u32 n** (0 … 12, 100 … 10⁶, 2³¹, u32::MAX − 2 … u32::MAX) | — | 0 |
| `spectroscopy::bohr_transition_energy`, `rydberg_wavelength` | B | 1,816 each | 8 Z (0, 1, 2, 3, 26, 92, 118, 255) × 13 × 13 (n₁, n₂) with every Err path in Rust's order, the Rust tests' values, **close large n** (n₂ = n₁ + 1 … 7 for n₁ from 10 to 2³¹), seeded | — | 0 |
| `SpectralSeries::n_lower`, `::wavelength` | A, B | 5, 195 | every series × lines 0 … 24, 50 … 2³¹ and u32::MAX − 8 … u32::MAX (**the `checked_add` overflow**; Lyman at u32::MAX − 1 is 1/R_H, which pins R_H) | — | 0 |
| `spectroscopy::wavenumber_from_wavelength`, `wavelength_from_wavenumber` | B | 8,119 each | the edges, every decade × 1, 2.5, 5, **every power of two 2⁻¹⁰⁷⁴ … 2¹⁰²³**, the subnormal-result end (x past 2¹⁰¹⁵) and the overflow end (subnormal x), 3,000 seeded over every binade, IR and radio wavelengths | **#19: 827 each** | 0 (from the oracle or the note) |
| `spectroscopy::reduced_mass` | B | 966 | each argument over the edges, both and **equal masses** (300 seeded m), the Rust tests' values, H³⁵Cl in u and kg, the product's and sum's over- and underflow, seeded | — | 0 |
| `spectroscopy::harmonic_oscillator_energy`, `rigid_rotor_energy` | B | 1,015 each | the 20 u32 probes × the Rust tests' ω / B, the edges, every decade, seeded | — | 0 |
| `spectroscopy::vibrational_frequency` | B | 3,047 | each argument over the edges and every decade, the Rust tests' (500, 1.66 × 10⁻²⁷) and potential's HCl (516, 1.6267 × 10⁻²⁷), k/μ over- and underflowing, seeded | — | 0 |
| `spectroscopy::rotational_constant`, `diatomic_moment_of_inertia` | B | 1,587, 440 | the edges, every decade, the Rust tests' values, HCl and CO, seeded | — | 0 |
| `spectroscopy::isotope_abundances` | A | 256 | **every u8** | — | — (32 floats, 0) |
| `spectroscopy::isotope_pattern` | B | 696 | the Rust tests' molecules (CH₄, Cl₂, H₈₈, C₁₆₈, C₁₀₀₀H₂₀₀₀O₅₀₀S₅₀Br₂₀, glucose, the unknown and data-less elements), the empty molecule, **every u8 Z alone**, every element with data × 15 counts to 2,000 and singles to 5,000 (the pruning keeps the peak count near 7.4·σ), elements without data to u32::MAX, count 0, repeated entries, H₂ … (commutative ties), the Err position in a list, 300 seeded molecules | — | 0 (12,526 floats) |
| `spectroscopy::fft_spectrum` | C (cos, sin) | 213 | **every length 0 … 16**, the Rust test's [1; 10], 2^k ± 1 for k = 5 … 9 and 2¹² + 1 (Err); **every power of two 2⁰ … 2¹³** with impulses, constants, ±0, alternating (Nyquist), sinusoids on a bin and off, random, huge (the sums overflow), subnormal, NaN and ±∞ samples (20 kinds to 2⁶, 9 to 2¹⁰, 3 to 2¹², 2 at 2¹³) | — | 0 (27,512 floats) |
| `spectroscopy::find_peaks` | A | 994 | the Rust tests' data × 16 thresholds (0, 1, −0.0, the ulps inside [0, 1] and every way out, NaN, ±∞), plateaus, flat and monotone data, NaN and ±∞ in the data, all non-finite, ±0, DBL_MAX ranges, **thresholds landing on a data value to the ulp**, 500 seeded sequences | — | — (integers) |

By class: A 1,255, B 46,415, C 5,315 rows.

- **The corrected oracle.** glibc's pow(10, ·) misrounds 3 transmittance rows (10^23, the exact midpoint, among them) and
  its log10 115 absorbance rows; they go to `tests/golden/spectroscopy.cr.tsv`, and the port is bit-identical to the
  corrected outputs on all 118 (0 match glibc's). glibc's cos and sin are correctly rounded at the 13 FFT angles
  −2π/2^k (and to k = 20), so no FFT row changes. The release oracle calls glibc's `sincos` for hisab's twiddles (LLVM
  joins `angle.cos()` and `angle.sin()`; the binary imports it once `fft_spectrum` is called): `validate.py`'s replica,
  with Python's `math.cos` and `math.sin`, gives every golden FFT row's bits, so `sincos` is glibc's sin and cos there.
- **The FFT** (ADR 0003 amendment M4e). `_km_fft` is hisab 1.4.0's `num::fft` transcribed — the bit reversal, the
  butterflies with Complex's mul / add / sub, the `w *= wn` recurrence, no FMA — with `_km_cr_sincos` twiddles; hisab
  3.4.1's `num_fft` (stdlib twiddles, reseeded every 64 steps) would differ from n = 256 on. `fft_spectrum` replays the
  rows through the heap work table up to n = 64 and in place above; `tests/spectroscopy.tcyr` checks the two paths
  bit-identical to 2¹⁴, impulses flat to 2¹⁶ and Parseval to 10⁻¹⁰. `--sensitivity`: S = 1 on 129 of the 168 rows with a
  nudged twiddle, ∞ on 39 (a nudged twiddle turns an infinite or overflowing sum into another: the huge, ±∞ and DBL_MAX
  signals); gated at 0 like every row.
- **ADR 0002 #19.** Rust's `0.01 / x` is one ulp from RN(1/(100·x)) on 827 of the 8,107 Ok rows of each function (and
  on 2,748 of 20,000 seeded x over every binade, 14 %); `validate.py` proves every note with `Fraction`, and Rust's value
  is within one ulp everywhere the result is normal. The rows differ by one ulp, inside class B, so the harness marks a
  noted row as mapped (`_par_force_map`) and counts it as accepted under ADR 2, never as a plain ok. `_km_cr_hundredth_div`
  is verified by `cr_verify.py` (`h100`, below), `tests/mathx.tcyr` (28 MPFR values, 4,000 seeded fast / exact pairs) and
  `tests/spectroscopy.tcyr` (20,000 seeded).
- **The typed constants** (`validate.py`'s pinning): the isotope thresholds × ½ / × 2 change 110 / 117 (10⁻¹²), 153 / 173
  (0.001) and 173 (0.5 × 2) of the 693 pattern rows with at most 3,000 steps, ± 1 ulp none (no peak lands on a
  threshold, no mass difference is near 0.5), so `tests/spectroscopy.tcyr` pins each to the ulp on its helper; ħ's 2.0
  + 1 ulp changes 942 oscillator rows, the 0.5 12, B's 8.0 1,331 rotational-constant rows, R_H ± 1 ulp 157 / 166 series
  rows, the FFT's −2.0 − 1 ulp 41 FFT rows; the rotor's (J + 1.0) is unobservable on every input (J + 1 + 2⁻⁵² rounds back
  for J ≥ 1, and J = 0 multiplies by 0).
- **The stable sort.** No natural molecule's scratch holds equal masses with unequal intensities (the ties from
  m₁ + m₂ = m₂ + m₁ are identical records), so reversing the ties changes no golden row; `tests/spectroscopy.tcyr` pins the
  order on `_km_isotope_sort` with −NaN, ±0, +NaN and equal masses of different intensities, and the binned mean's order.
- **Reviewed and kept as Rust's** (ADR 0002's M4e addition; reported to the user): `reduced_mass(m, m)` misses m/2 on 33 of
  the 315 equal-mass rows; `bohr_energy_level(Z, Z)` misses −R on 3 of 12; computing the Rydberg factor 1/n₁² − 1/n₂²
  exactly would move `rydberg_wavelength` by up to 38,777,186 ulp ((255, 2³¹, 2³¹ + 7)); no isotope peak sits exactly on
  RN(0.001). The grids include them, so a later decision can be measured. (The user decided the first three in M4e-3:
  ADR 0002 #21 and #22, §17.)

**Verification of `_km_cr_hundredth_div`** (`scripts/oracle/cr_verify.py`'s `h100`, against `mpfr_ref.hundredth_div`):

| Arguments | Integer path forced | Mismatches (ELF · PE · aarch64) | Fast path declines |
|---|---|---|---|
| 1,049,032 (specials; the fast path's edges 2^±900, the overflow end and the subnormal-result end, ±3,000 ulps each; the integers 1 … 150,000; 150,000 decimal wavelengths k·10⁻ʲ; 700,000 binade-uniform of both signs) | 100,018 | 0 · 0 · 0 (the same bits and flags) | 135,071 (12.9 %: outside [2⁻⁹⁰⁰, 2⁹⁰⁰], by design; inside, none of the 300,000 integers and decimals) |

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **17 modules, 0 failing; 296,016 ok, 0 failed, 0 measured,
0 pending, 6,416 accepted (807 under ADR 6; under ADR 2, 440 #4 Antoine, 13 #12 CFSE, 23 #3 SEMF, 1,810 #13, 208 #14,
59 #15, 1,041 #16, 180 #17, 181 #18 and 1,654 #19 rows), 0 glibc-matching.**

```text
=== parity summary: 17 modules, 0 failing | rows: 296016 ok, 0 failed, 0 measured, 0 pending, 6416 accepted (ADR 6: 807), 0 glibc-matching (failed) ===
```

The harness's token lists hold 8,448 tokens since M4e (`_PAR_MAX`, for the 2¹³-sample FFT rows: 8,193 input tokens).
Every target ran one at a time (§14's note for CI).

## 16. M4e-2: potential's geometry with an unbounded exponent, ADR 0002 #20 (2026-11-10)

The user's decision of 2026-11-09 ("Yes, prescale") on M4d's report: `distance_3d`, `bond_angle` and `dihedral_angle`
are Rust's own operation sequence evaluated in binary64 with an unbounded exponent range (every + − × ÷ √ rounded to 53
bits, nothing over- or underflowing, comparisons and Err checks on those values), the final √ or atan2 rounded once into
binary64 (ADR 0002's M4e-2 addition has the target, the fast-path tests and the helpers' exactness argument). Non-finite
coordinates keep Rust's results.

| Function | Class | Rows (M4d → M4e-2) | Finite coordinates | Rust's chain in the normal range | #20 noted (Err) | ulp (every target) |
|---|---|---|---|---|---|---|
| `potential::distance_3d` | B | 846 → 1,914 | 1,896 | 1,000 | 854 (0) | 0 |
| `potential::bond_angle` | C (atan2) | 3,156 → 4,838 | 4,809 | 3,172 | 1,205 (0) | 0 |
| `potential::dihedral_angle` | C (atan2) | 2,921 → 4,994 | 4,957 | 2,892 | 1,546 (91) | 0 |

- **Only edge rows change.** 314 of M4d's 26,938 rows take a note (the scales 2^±511 and beyond, subnormal and DBL_MAX
  coordinates); `validate.py` proves that no row whose f64 chain stays in the normal range (no product or sum non-finite
  or below 2⁻¹⁰²², no zero product of nonzero factors) is noted, and that every unnoted row's expected result — the
  corrected oracle's where glibc's atan2 misrounded, else the oracle's — is MPFR's unbounded evaluation.
- **The new edge grids** (4,823 rows, `m_potential.rs`'s `edges20`): each geometry family at 2^k for k in ±(230 … 1074),
  one distance at every seventh binary scale, differences that overflow (DBL_MAX against −DBL_MAX), mixed magnitudes and
  subnormal coordinates (seeded, binade-uniform), tiny angles (1, 2^t) for t down to −1500 at six scales (subnormal results,
  their midpoints, and π − t near π), the coincidence and collinearity tolerances at extreme scales with the port's and
  Rust's crossings found by bisection (Rust's squares rounded at the subnormal grid near 2⁻⁴⁸⁰ and 2⁻²⁴⁵, overflowing near
  2⁵¹² and 2²⁷⁶), b₁ tiny (2⁻⁵⁰⁰) against b₂ huge (2³⁰⁰), where Rust's threshold rounds 10⁻²⁰·|b₁|² to a few subnormal
  bits before |b₂|² scales it up (the 91 rows where the port says collinear and Rust does not), trans and cis dihedrals
  with every sign of their zeros at 2^±400 … 2^±1000, and 300 seeded geometries per function at random scales.
- **Two new ADR 6 rows** (`potential.cr.tsv`, 1 → 3): tiny bond angles whose quotient is the subnormal midpoint
  1.5·2⁻¹⁰⁷⁴; glibc's atan2 rounds it to even (2·2⁻¹⁰⁷⁴), the correctly rounded atan2 lies just below it (1·2⁻¹⁰⁷⁴). In
  both rows Rust's chain is in range, so the port's value is the corrected oracle's (no #20 note).
- **The generator** computes the port's result in exact integer arithmetic (`exact::Ux`; `exact::ux_atan2_f64`, a 400-bit
  fixed-point atan with Ziv's test) and notes a row where the unbounded chain differs from its f64 replica of Rust's
  (an Err decision or atan2's arguments) and the result from the oracle's; the replica is checked against the oracle on
  every row.
- **Scale invariance**: `validate.py` evaluates 6,853 rows again at an exact random scale 2^k through MPFR (the angles the
  same bits, distances 2^k times); `tests/potential.tcyr` checks the port bit for bit on 600 random geometries × 75 scales
  from 2⁻¹¹⁰⁰ to 2¹¹⁰⁰ (unit-scale, planar, near-coincident, near-collinear and mixed-scale ones), and the forced slow path
  against the fast one on 5,000 in-range geometries.

**Verification of the helpers and the slow path** (`scripts/oracle/cr_verify.py`, against `mpfr_ref.UX`: 53 bits at MPFR's
widest exponent range, the final operation by `mpfr_check_range` and `mpfr_subnormalize`):

| Family | Arguments | Mismatches (ELF · PE · aarch64) |
|---|---|---|
| `uxsqrt` (`_km_ux_sqrt_f64`) | 200,009 (subnormal results and exact-square ties, the overflow end, every exponent to ±5000) | 0 · 0 · 0 |
| `uxmul`, `uxdiv` | 180,006, 180,005 (subnormal results and short-significand ties, the overflow end, results below 2⁻¹¹³⁰) | 0 · 0 · 0 |
| `uxadd` | 200,011 (near the subnormal range, sticky exponent gaps 56 … 200, cancellations, midpoints and a breaking term) | 0 · 0 · 0 |
| `uxatan2` (accurate path forced on 100,008) | 280,008 (exponent differences to ±2300 at common exponents to ±5000, subnormal and exact quotients) | 0 · 0 · 0 |
| `dist`, `bond`, `dih` (public function and forced slow path) | 38,000 each (random scales 2⁻¹⁰⁷⁴ … 2¹⁰¹⁸, mixed magnitudes, subnormal coordinates, near coincidence and collinearity at scale, overflowing differences) | 0 · 0 · 0 |

`tests/mathx.tcyr` adds 48 MPFR values past binary64's range and 20,000 seeded pairs against IEEE's own operations (at the
doubles' exponents and shifted past the range and back), and atan2 against `_km_cr_atan2` at any common shift.

**Cost** (`tests/kimiya.bcyr`, same host, before → after): `potential/dihedral_angle` 131 → 133 ns (Rust 20.35), `potential/
bond_angle` 213 → 213, `potential/distance_3d` 14 → 16; the slow path on the same geometries scaled by 2⁶⁰⁰ (Rust's
squares overflow): `distance_3d_2p600` 314 ns, `bond_angle_2p600` 1.13 µs, `dihedral_angle_2p600` 1.31 µs (Rust's chain gave
+∞ or an Err there in 14, 52 and 80 ns).

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **17 modules, 0 failing; 297,232 ok, 0 failed, 0 measured,
0 pending, 10,023 accepted (809 under ADR 6; under ADR 2, 440 #4 Antoine, 13 #12 CFSE, 23 #3 SEMF, 1,810 #13, 208 #14,
59 #15, 1,041 #16, 180 #17, 181 #18, 1,654 #19 and 3,605 #20 rows), 0 glibc-matching.**

```text
=== parity summary: 17 modules, 0 failing | rows: 297232 ok, 0 failed, 0 measured, 0 pending, 10023 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 17. M4e-3: the exact Rydberg rationals and the exact reduced mass, ADR 0002 #21 and #22 (2026-11-10)

The user's decisions of 2026-11-10 ("Compute exactly", "Round once"; ADR 0002's M4e-3 addition quotes them): the Bohr
levels, the transition energy, the Rydberg formula and the series return their exact rationals with the constant as its
double, rounded once, and `reduced_mass` the correctly rounded m₁·m₂/(m₁ + m₂) for every pair of positive finite masses.
Each has a double-double fast path with a proven bound and a rounding test, and an exact slow path on `src/mathx.cyr`'s
multi-word integers (`_km_cr_ratio`, RN(p/q·2^e), ties to even, subnormal results on the 2⁻¹⁰⁷⁴ grid).

| Function | Class | Rows (M4e → M4e-3) | Ok rows | #21 / #22 noted | Exact ties | Exact values | Rust's worst (ulp) | ulp (every target) |
|---|---|---|---|---|---|---|---|---|
| `spectroscopy::bohr_energy_level` | B | 5,120 → 11,899 | 11,624 | 3,823 | 0 (none exist) | 6,869 (every n = 2^k·Z) | 2 | 0 |
| `spectroscopy::bohr_transition_energy` | B | 1,816 → 2,959 | 2,065 | 1,351 | 13 (all that exist) | 665 | 1,814,015,630 | 0 |
| `spectroscopy::rydberg_wavelength` | B | 1,816 → 2,959 | 2,065 | 1,376 | 0 (none exist) | 0 (none exist) | 90,480,107 | 0 |
| `SpectralSeries::wavelength` | B | 195 → 420 | 400 | 67 | 0 (none exist) | 0 (none exist) | 2 | 0 |
| `spectroscopy::reduced_mass` | B | 966 → 5,382 | 5,350 | 2,837 | 195 | 2,575 | 7.0·10¹⁰ (an underflowed product) | 0 |

- **Where the exact values and ties are.** R's odd significands decide (`validate.py` factors them): `KM_RYDBERG_EV`'s is
  683·11214237642539, squarefree with a prime above 2³², so a level is a double exactly when n/Z is a power of two and has
  at least 56 significant bits otherwise; `KM_RYDBERG`'s and R_H's carry a prime above 2³², so no wavelength is dyadic.
  The transition energy's domain is searched exhaustively over its structure (n₁ = g·x, n₂ = g·y, odd(x)·odd(y) | odd(Z),
  odd(g)² | 683·P·j²·w): 5,657 exact values and 13 ties, (255; 2^k·58,055, 2^k·524,544), k = 0 … 12, every one in the
  corpus, and `validate.py` repeats the search with its own factorisation. The reduced mass has tie families: m = m at odd
  multiples of 2⁻¹⁰⁷⁴, (6c, 2c)·2⁻¹⁰⁷⁴, and normal ties such as (2²⁷ − c, 2²⁷ + c) for odd c ≤ 94,906,265, (3·(3·2²⁵ ∓ c))
  and (3·(2²⁶ ∓ c)), at scales across the range and moved onto the subnormal grid.
- **The new rows** (13,706): every exact level; n₁ = n₂ − 1 at 2^k − 1, 2^k, 2^k + 1 for k = 13 … 31 and next to
  u32::MAX; the fast path's n₂ = 2¹³ edge; the 13 ties and each of the 221 exact-value families' smallest, middle and
  largest member; the series at lines 2⁵ … 2³⁰ and u32::MAX − 24 … − 9, and at n₂ = 2¹³; for the reduced mass, m = m at
  every power of two 2⁻¹⁰⁷⁴ … 2¹⁰²³ and at k·2⁻¹⁰⁷⁴, the tie families, exponent gaps 45 … 64 at eight base exponents
  around the proven 55, the 2⁻¹⁰²¹ edge, DBL_MAX pairs and 1e±300 pairs, 600 seeded pairs over every binade (their own
  seed, so every other row keeps its inputs).
- **The proofs.** `validate.py` evaluates every Ok row's exact rational with `Fraction` and checks that a row is noted
  exactly where the rounded value differs from the oracle's and that the note names it bit for bit, so every unnoted row
  is the correctly rounded value too; Rust's own replica still recomputes every row's oracle value.

**Verification** (`scripts/oracle/cr_verify.py`, against `Fraction`; the fast path's declines in brackets):

| Family | Arguments | Exact path forced | Mismatches (ELF · PE · aarch64) |
|---|---|---|---|
| `ratio` (`_km_cr_ratio`) | 320,000 (random sizes to 250 bits and exponents to ±1300; results at the subnormal and overflow ends; exact quotients and midpoints) | (no fast path) | 0 · 0 · 0 |
| `bohr` | 260,429 (every n = 2^k·Z, Z × n ≤ 200, n at 2¹³, 2²⁶ and 2³², random n of every bit length) [0] | 106,869 | 0 · 0 · 0 |
| `trans`, `ryd` | 555,944 each (the ties, the exact values with n₂ ≤ 120 and their 4^k multiples, random pairs at every scale, n₂ = n₁ + 1 at every scale, the 2¹³ edge, next to 2³²) [13: the ties; 0] | 100,013 each | 0 · 0 · 0 |
| `series` | 55,345 (every series × lines 1 … 2,000, the powers of two, the largest lines, 9,000 random) [0] | 110,690 | 0 · 0 · 0 |
| `rmass` | 502,000 (binade-uniform pairs, equal masses, subnormal pairs and ties, the tie families, gaps 45 … 64, the 2⁻¹⁰²¹ edge, the overflow end) [84,878: subnormal results by design, and the ties] | 350,000 | 0 · 0 · 0 |

`tests/spectroscopy.tcyr` checks −R at every Z = n and −R/4^k at n = 2^k·Z, the 13 ties, the exact 16R and 32R, m/2 on 10,000
seeded masses, the reduced mass's ties and range ends, and the fast paths against the exact ones on 6,000 seeded (Z, n₁, n₂)
and 20,000 seeded mass pairs; `tests/mathx.tcyr` checks the multi-word operations, `_km_cr_ratio` on ties, subnormal results
and the overflow threshold, and it against `_km_dd_div_cr` on 10,000 seeded quotients.

**Cost** (`tests/kimiya.bcyr`, before → after, back to back): `spectroscopy/bohr_energy_level` 9 → 49 ns (Rust 1.21),
`bohr_transition_energy` 27 → 73, `rydberg_wavelength` 24 → 73, `series_wavelength_balmer_alpha` 28 → 78,
`reduced_mass_hcl` 14 → 73; the exact path on a tie: `bohr_transition_energy_tie` 2.42 µs, `reduced_mass_tie` 2.20 µs.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **17 modules, 0 failing; 301,484 ok, 0 failed, 0 measured,
0 pending, 19,477 accepted (809 under ADR 6; under ADR 2, 440 #4 Antoine, 13 #12 CFSE, 23 #3 SEMF, 1,810 #13, 208 #14,
59 #15, 1,041 #16, 180 #17, 181 #18, 1,654 #19, 3,605 #20, 6,617 #21 and 2,837 #22 rows), 0 glibc-matching.**

```text
=== parity summary: 17 modules, 0 failing | rows: 301484 ok, 0 failed, 0 measured, 0 pending, 19477 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 18. M4e-4: the cited isotope table, ADR 0002 #23 (2026-11-10)

The user's decision of 2026-11-10 ("Upgrade the data"; ADR 0002's M4e-4 addition quotes it): `isotope_abundances` is the
AME2020 masses at full published precision and the TICE 2009 representative abundances, ³⁶S included, from the cited
records in `scripts/oracle/isotopes.tsv`; `isotope_pattern` is Rust's algorithm on that table. No other function and no
other row changes: the data, not the arithmetic, differs, so the rows whose result changes keep the oracle's values and
carry the port's result in their note, and the harness compares it bit for bit.

| Function | Class | Rows | Ok rows | #23 noted | Unnoted (port = oracle) | ulp (every target) |
|---|---|---|---|---|---|---|
| `spectroscopy::isotope_abundances` | A | 256 | 256 | 7 (H, C, N, O, S, Cl, Br) | 249 (no data) | 0 |
| `spectroscopy::isotope_pattern` | B | 696 | 515 | 347 | 349 (181 Err rows, 168 Ok rows whose only elements have no data or count 0) | 0 |

- **The note.** `[ADR 0002 #23: with the AME2020 masses and the TICE 2009 abundances, ³⁶S included, the port returns [n],
  m, i, … (v:n f:… f:… …)]`: the trailing parenthesis holds the whole result's golden tokens (#13–#22's hold one
  `f:` or `i:` token). The generator computes it with `m_spectroscopy::pattern_replica` (Rust's function, the table a
  parameter; with Rust's table it reproduces the oracle on all 696 rows, checked on every run).
- **The proofs.** `validate.py` parses `isotopes.tsv` on its own (each mass from its verbatim AME2020 line, each abundance
  from its printed TICE value) and checks it against Rust's literal: the same isotopes plus ³⁶S, the shared abundances
  equal as decimal strings, Rust's masses the AME2020 ones to five decimals, each element summing to exactly 1 (Rust's
  sulfur 0.9999); the mean masses inside CIAAW's intervals for H (1.007941 in [1.007 84, 1.008 11]) and S (32.064787 in
  [32.059, 32.076]); the generated table against the file; and every isotope row's port result (its replica `r_pattern`
  on the new table): noted exactly where it differs from the oracle's, the note's tokens it bit for bit. The isotope
  thresholds' pinning runs against the port's expected results as well (prune × ½ / × 2 change 115 / 125 of the 693
  rows of at most 3,000 steps, report × ½ / × 2 151 / 171, bin width × 2 173; against the oracle's rows 110 / 117,
  153 / 173 and 173).
- **Sulfur's fourth isotope** makes a step's scratch 4·n records for n peaks; S₈'s largest is 68 (17 peaks), cystine's
  44, both within the port's 192-record stack tables; the corpus's S₃₀₀₀ row takes the heap path, as before (its
  scratch reaches 1,276 records, 951 with Rust's table).

`tests/spectroscopy.tcyr` checks the table cell by cell and S₈'s seven peaks bit for bit against the Python replica,
with ³⁶S raising M+4 … M+6 (+1.5 %, +1.7 %, +5.2 %).

**Cost** (`tests/kimiya.bcyr`'s isotope benches, the old table against the new, interleaved): glucose 15.8 µs either way
(Rust 2.80), cystine 16.9 → 18.5 µs, S₈ 8.4 → 18.8 µs.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **17 modules, 0 failing; 301,130 ok, 0 failed, 0 measured,
0 pending, 19,831 accepted (809 under ADR 6; under ADR 2, 440 #4 Antoine, 13 #12 CFSE, 23 #3 SEMF, 1,810 #13, 208 #14,
59 #15, 1,041 #16, 180 #17, 181 #18, 1,654 #19, 3,605 #20, 6,617 #21, 2,837 #22 and 354 #23 rows), 0 glibc-matching.**

```text
=== parity summary: 17 modules, 0 failing | rows: 301130 ok, 0 failed, 0 measured, 0 pending, 19831 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 19. M4f: stoichiometry, ADR 0002 #7 realised (2026-11-10)

`src/stoichiometry.cyr` ports `rust-old/src/stoichiometry.rs` with ADR 0002 #7's two API changes: `balance_equation` on an
integer matrix and `assign_oxidation_states` with exact rational states. Rust's algorithms, checks, Err codes and order
are kept; the five float functions are Rust's arithmetic operation for operation.

| Function | Class | Rows | Oracle Ok | Oracle Err | #7 mapped | ulp (every target) |
|---|---|---|---|---|---|---|
| `stoichiometry::balance_equation` | A | 3,329 | 1,976 | 1,353 | 78 (no integer-matrix counterpart) | — |
| `stoichiometry::assign_oxidation_states` | A | 23,498 | 11,165 | 12,333 | 9,090 (the port's exact rational states) | — |
| `stoichiometry::limiting_reagent` | A | 2,897 | 2,852 | 45 | — | — |
| `stoichiometry::theoretical_yield_moles` | B | 2,965 | 2,892 | 73 | — | 0 |
| `stoichiometry::percent_yield` | B | 4,071 | 4,042 | 29 | — | 0 |
| `stoichiometry::percent_composition` | B | 1,292 | 1,279 | 13 | — | 0 (3,591 floats) |
| `stoichiometry::empirical_formula` | A | 3,383 | 2,632 | 751 | — | — |

- **The integer matrix.** The harness converts each row's f64 entries as Rust's test does (finite, within 10⁻⁹ of
  round(v), that integer an i64) and replays the integers on the port; 3,251 rows have a counterpart (41 with a
  near-integer entry rounded as Rust does), all class-A equal. 78 have none — 55 a non-integer entry, 11 a non-finite
  one, 7 an integer beyond i64, 5 ragged rows — and are the oracle's Err(InvalidInput); the generator notes them
  (`[ADR 0002 #7: no integer-matrix counterpart (…)]`), the harness requires the note and the Err and counts them as
  accepted under ADR 2. Integers past Rust's 2⁵³ bound but within i64 have a counterpart, which the port refuses with
  Rust's code (plain rows).
- **The rational states.** 9,090 rows where the oracle returns Err "non-integer average oxidation state" (every u8 Z
  alone at most counts and charges, the oxides and hydrides of every element, KO₂, KO₃, C₃H₈, Fe₃O₄, …) carry the port's
  whole result in their note, `(v:n i:z i:p i:q …)`; the harness compares it token by token. A row whose average lies
  outside i32 is the port's Err(ComputationError), the oracle's code: plain. Every other row's port result is the oracle's
  n/1 (the harness requires every denominator to be 1 there).
- **The proofs** (`validate.py` §18). Every row recomputed from Rust's semantics: the two integer functions on Python
  integers with i64 checks at every Rust `checked_*` call (and i128 in the verification), the float functions on IEEE
  doubles in Rust's order; the port's states with `Fraction`, each note exactly where Rust's Err is the non-integer one and
  the port is Ok, its tokens the port's (reduced, q > 0); every balancing row with a counterpart by exact linear algebra
  (Fraction RREF): the 1,976 Ok rows are the primitive positive vector of a one-dimensional null space; of the Err rows,
  294 have only the trivial solution, 630 a null space of dimension 2 … 6, 238 a basis vector with a zero, mixed signs or
  a coefficient past u32, and **104 a valid u32 solution that Rust's i64 elimination overflows on the way to** (the
  corpus's large-coefficient and near-2⁴⁰ rows; the overflow audit's case). Pinning: EMPIRICAL_TOLERANCE × ½ / × 2
  change 472 / 774 of the 3,383 empirical rows (± 1 ulp none: the deviation is a multiple of the ratio's ulp, at least
  2⁻⁵², and the first change is at + 6 / − 11 ulps; `tests/stoichiometry.tcyr` pins 0.1 to the ulp on
  `_km_empirical_close`); INTEGER_TOLERANCE + 1 / − 1 ulp change 4 / 7 balancing rows (the probes at 0, where the
  deviation is any double); MAX_COMPOSITION_ENTRY − 1 / + 2 change 3 / 2 rows (±2⁵³ accepted, 2⁵³ + 2 refused).
- **Measured, not fixed in M4f** (ADR 0002's M4f addition has the numbers; fixed in M4f-2 by #24–#26, §20): the float
  functions' misses of their exact values
  — `percent_yield` one ulp from RN(100a/t) on 968 of the 4,042 Ok rows (24 %; up to 50 ulp and 0 for some subnormal
  results), `theoretical_yield_moles` and `percent_composition` likewise, `limiting_reagent`'s index on near-ties and
  where both ratios over- or underflow (227 of 2,852 corpus rows), `empirical_formula`'s Ok ↔ Err on 14 rows with exact
  ratios and an exact 1/10.

`tests/stoichiometry.tcyr`: the 63 Rust tests (7 adapted for #7) and 6 Cyrius-only groups, 265 assertions.

**Cost** (`tests/kimiya.bcyr`, before → after the proven fast paths): `stoichiometry/balance_ch4_combustion` 1.20 µs →
770 ns (Rust 233.90), `oxidation_states_kmno4` 156 → 122 ns (Rust 22.38).

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 333,397 ok, 0 failed, 0 measured,
0 pending, 28,999 accepted (809 under ADR 6; under ADR 2, 440 #4 Antoine, 13 #12 CFSE, 23 #3 SEMF, 1,810 #13, 208 #14,
59 #15, 1,041 #16, 180 #17, 181 #18, 1,654 #19, 3,605 #20, 6,617 #21, 2,837 #22, 354 #23 and 9,168 #7 rows), 0
glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 333397 ok, 0 failed, 0 measured, 0 pending, 28999 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 20. M4f-2: exact stoichiometry, ADR 0002 #24, #25 and #26 (2026-11-10)

The user's decisions of 2026-11-10 (ADR 0002's M4f-2 addition quotes them): `percent_yield`, `theoretical_yield_moles`
and `percent_composition` return their exact rationals rounded once (#24), `limiting_reagent` compares its ratios exactly
(#25), and `empirical_formula` evaluates its ratios and its 1/10 tolerance exactly (#26). Rust's checks, Err codes and
order are kept. The corpus keeps the oracle's values; the rows where the port's result differs carry it in their note,
and the harness maps and counts them per function. `m_stoichiometry::emit_exact` appends 6,341 hard rows (41,435 →
47,776).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | of M4f's rows | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `stoichiometry::percent_yield` | B | 4,674 | 4,645 | 29 | 1,126 (#24) | 968 of 4,071 | 0 |
| `stoichiometry::theoretical_yield_moles` | B | 3,782 | 3,709 | 73 | 240 (#24) | 53 of 2,965 | 0 |
| `stoichiometry::percent_composition` | B | 1,292 | 1,279 | 13 | 598 (#24, the whole result) | 598 of 1,292 | 0 |
| `stoichiometry::limiting_reagent` | A | 4,538 | 4,493 | 45 | 920 (#25) | 227 of 2,897 | — |
| `stoichiometry::empirical_formula` | A | 6,663 | 5,005 | 1,658 | 270 (#26, the whole result) | 14 of 3,383 | — |

- **The noted rows.** #24's yields `(f:…)`, read by `_par_got_noted`; #24's composition and #26's empirical formula with
  their whole result `(v:n …)` or `(E:ComputationError)`, compared token by token by `_par_map_toks`; #25's index `(i:k)`
  by `_par_map_exact`. Every other row of the five is the port's result and the oracle's at once (class B at 0 ulp,
  class A equal). Of the rows M4f generated, 968 + 53 + 598 + 227 + 14 change, the measurements behind the decisions; the
  rest of the 3,154 are M4f-2's hard rows, built to change.
- **The proofs** (`validate.py` §18). Each row's port result recomputed with `Fraction` — RN(100·a/t), RN(m·p/c) at the
  exact least m/c, RN(mass·count·100/mw) with Rust's mw, the exact index, the exact formula — and each note proven to sit
  exactly where it differs from the oracle's, naming it. The port's claims checked on the corpus: the 24 rows with a ratio
  of 2³² − ½ or more are all the ComputationError, and every kept ratio lies in [1, 2³²). Rust's empirical Err paths
  against the port's results: "non-positive min" 9 → Ok, 3 → ComputationError; "ratio not finite" 5 → ComputationError
  (all); "no multiplier" 188 → Ok, 1,400 unchanged; Ok 56 → ComputationError, 17 → another Ok result, 4,932 unchanged;
  "count past u32" 21 unchanged. The hard rows counted: `percent_yield` 65 ties at RN (17 subnormal, (3·2⁻¹⁰⁷⁴, 200)
  among them), 57 at the overflow end, 252 where Rust underflows to 0; `theoretical_yield_moles` 34 and 26 rows whose m/c
  over- or underflows while m·p/c is normal, 366 midpoints; `limiting_reagent` 569 exact ties, 1,849 rows with equal
  rounded but unequal exact ratios, 407 with two ratios overflowing and 404 with two underflowing; `empirical_formula` 504
  (row, k) exactly 1/10 off. The exact 1/10 is pinned: 1/10 − 2⁻⁸⁰ changes 300 rows, and 1/10 + 2.8·10⁻¹⁸ (the nearest
  larger tolerance a row needs) one.
- **`cr_verify.py`**: `muldiv` (640,000 triples: binade-uniform, the fast path's 2^±1021 edges and past, exact quotients
  and midpoints, values within 2⁻¹⁰⁰ of a midpoint on both sides, subnormal results and ties), `pyield` (397,518),
  `tyield` (340,006), `pcomp` (223,604), `limit` (400,008), `empir` (223,899), against `Fraction`: 0 mismatches, the exact
  paths forced too, the same bits and flags on x86_64 ELF, x86_64 PE and aarch64. The fast path of RN(x·y/z) declines only
  for range reasons (a subnormal operand, an exponent past ±1021): midpoints, common with integer coefficients (6.6 % of
  `tyield`'s typical triples), are resolved exactly inside it.

`tests/stoichiometry.tcyr`: the 63 Rust tests (7 adapted for #7, none for #24–#26) and 8 Cyrius-only groups, 317
assertions.

**Cost** (`tests/kimiya.bcyr`, before → after): `stoichiometry/percent_yield` 14 → 81 ns, `theoretical_yield_moles`
46 → 115, `percent_composition_glucose` 72 → 276, `empirical_formula_glucose` 217 → 586, `limiting_reagent` 32 → 33;
`theoretical_yield_moles_tie` 133 ns, `percent_yield_subnormal` 2.15 µs, `limiting_reagent_tie` 94 ns,
`empirical_formula_edge` 7.46 µs.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 336,584 ok, 0 failed, 0 measured,
0 pending, 32,153 accepted (809 under ADR 6; under ADR 2 as §19 plus 1,964 #24, 920 #25 and 270 #26 rows), 0
glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 336584 ok, 0 failed, 0 measured, 0 pending, 32153 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 21. The overflow audit's B1: thermo's, phase's and kinetics' rationals, ADR 0002 #27 and #28 (2026-11-10)

The user's decisions (ADR 0002's B1 addition quotes them): the library-wide audit of intermediate over- and underflow
(2026-11-09), and "Round once" for formulas that are a single product or quotient of inputs (2026-11-10); a formula with
a sum inside gets #20's edge fix. B1 is the survey's F1 (#27: `heat_transfer`, `specific_heat_from_calorimetry`,
`boiling_point_elevation`, `freezing_point_depression`, `osmotic_pressure`, each rounded once) and F4 (#28:
`zero_order_half_life`, `steady_state_intermediate`, `pre_equilibrium_rate` rounded once, `second_order_concentration`
and `michaelis_menten` with an unbounded exponent). Rust's checks, Err codes and order are kept. The corpus keeps the
oracle's values; the rows where the port's value differs carry it in their note, and the harness maps and counts them per
function. `scripts/oracle/src/audit.rs` appends each module's B1 edge rows with its own seed: thermo 1,107 → 1,644,
phase 3,646 → 4,174, kinetics 30,146 → 31,210 (2,129 rows).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | of the rows before B1 | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `thermo::heat_transfer` | B | 762 | 762 | 0 | 151 (#27) | 88 of 359 | 0 |
| `thermo::specific_heat_from_calorimetry` | B | 508 | 474 | 34 | 171 (#27) | 90 of 374 | 0 |
| `phase::boiling_point_elevation` | B | 356 | 356 | 0 | 82 (#27) | 33 of 186 | 0 |
| `phase::freezing_point_depression` | B | 356 | 356 | 0 | 82 (#27) | 33 of 186 | 0 |
| `phase::osmotic_pressure` | B | 395 | 367 | 28 | 196 (#27) | 74 of 207 | 0 |
| `kinetics::second_order_concentration` | B | 1,300 | 1,265 | 35 | 89 (#28, unbounded) | 4 of 987 | 0 |
| `kinetics::zero_order_half_life` | B | 389 | 354 | 35 | 90 (#28) | 2 of 262 | 0 |
| `kinetics::steady_state_intermediate` | B | 513 | 482 | 31 | 118 (#28) | 52 of 264 | 0 |
| `kinetics::pre_equilibrium_rate` | B | 471 | 430 | 41 | 179 (#28) | 69 of 283 | 0 |
| `kinetics::michaelis_menten` | B | 557 | 521 | 36 | 160 (#28, unbounded) | 5 of 370 | 0 |

- **The noted rows** are read by `_par_got_noted` (the Result functions) and `_par_got_noted_f` (the three f64 ones):
  the port's value must be the note's bit for bit, and the row is accepted under ADR 2 even within class B's 2 ulp. Every
  other row of the ten is the port's value and the oracle's at once (0 ulp). Of the rows that existed before B1, the
  monomials change on a quarter to a third of their ordinary rows (the decision's "about a quarter … by 1–2 ulp") and at
  their edges; the two unbounded-exponent functions only at the edges (4 and 5 rows, the survey's).
- **The proofs** (`validate.py` §19). Each row's port value recomputed independently — the monomials with `Fraction`, the
  two others through `mpfr_ref.UX` — and each note proven to sit exactly where it differs from the oracle's, naming it;
  no row whose f64 chain stays normal is noted for `second_order_concentration` (1,003 rows) or `michaelis_menten` (328):
  Rust's bits; `zero_order_half_life` is noted only where 2k overflows. The hard rows: 785 where Rust's value is 0, ±∞ or NaN and the port's representable (59 `heat_transfer`, 49
  `specific_heat_from_calorimetry`, 47 + 47 colligative, 69 `osmotic_pressure`, 86 `second_order_concentration`, 90
  `zero_order_half_life`, 66 `steady_state_intermediate`, 112 `pre_equilibrium_rate`, 160 `michaelis_menten`), 323
  midpoints of the 53-bit grid, 551 subnormal results with 133 of the subnormal grid's ties; no row where Rust's NaN
  stands for an out-of-range value (none is possible in these functions: their NaNs from finite inputs are 0·∞ with an
  exact zero factor, or ∞/∞ of a value below Vmax).
- **`cr_verify.py`**: `mono` (430,010 arguments: every shape to four factors a side and five or six with short ones, both
  signs, zeros, results at the range ends, the 53-bit midpoints of the 3/0, 2/1, 3/1 and 2/2 shapes, the subnormal grid's
  ties, the domain's NaNs), `monotie` (240,000: the exact sign decision with F below, beside and exactly at the
  midpoint), and the ten functions — `heat`, `boil`, `frz` 281,000 each, `shc` 200,010, `osm` 200,008, `zhl` 185,006,
  `ssi` 220,007, `pre` 220,008, `soc` 200,010, `mm` 200,008 — the public function, the fast path where it answers and
  the slow path forced, against `Fraction` and `mpfr_ref.UX`: 0 mismatches, the same bits and flags on x86_64 ELF,
  x86_64 PE and aarch64 (a NaN word counted as one value: for a non-finite input `heat_transfer` and the colligative pair
  keep Rust's (m·c)·ΔT, whose ∞·0 is the hardware's default NaN, negative on x86_64 and positive on aarch64, as Rust's own
  result is; 552 such words in each of the three families). The monomial's fast path declines only for possibly subnormal results and near-midpoints past
  its tie shapes (32,807 of `mono`'s arguments, mostly the range-end section); the #20-style fast paths decline on the
  edge sections (`soc` 68,916, `mm` 73,148, none on the typical sections).

Tests: `tests/mathx.tcyr`'s `cr_mono_values`, `cr_mono_sign_and_tie` and `cr_mono_agrees`; `tests/thermo.tcyr`'s and
`tests/phase.tcyr`'s `cyrius_adr27_rounded_once`, `tests/kinetics.tcyr`'s `cyrius_adr28`; no Rust test changes.

**Cost** (`tests/kimiya.bcyr`, before → after, the same host; `docs/benchmarks-rust-v-cyrius.md`'s B1 section):
`thermo/heat_transfer` 5.4 → 65 ns (Rust 0.95), `specific_heat_from_calorimetry` 18 → 86, `boiling_point_elevation`
6.1 → 66, `freezing_point_depression` 6.4 → 67, `osmotic_pressure` 20 → 139, `zero_order_half_life` 16 → 16,
`steady_state_intermediate` 21 → 88, `pre_equilibrium_rate` 27 → 125, `second_order_concentration` 23 → 33,
`kinetics/michaelis_menten` 17 → 24 (Rust 2.92); the other paths `heat_transfer_tie` 365 ns, `osmotic_pressure_subnormal`
4.04 µs, `second_order_concentration_edge` 230 ns, `michaelis_menten_edge` 126 ns; stoichiometry unchanged within noise
(`percent_yield` 81 → 82, `theoretical_yield_moles` 115 → 115, `percent_composition_glucose` 278 → 266, the tie 136 → 132,
`percent_yield_subnormal` 2.19 → 1.62 µs).

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 337,395 ok, 0 failed, 0 measured,
0 pending, 33,471 accepted (809 under ADR 6; under ADR 2 as §20 plus 682 #27 and 636 #28 rows), 0 glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 337395 ok, 0 failed, 0 measured, 0 pending, 33471 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 22. The overflow audit's B2: solution, electrochemistry and spectroscopy, ADR 0002 #29 and #30 (2026-11-10)

B1's decisions unchanged (ADR 0002's B2 addition): a single product or quotient of inputs and constants rounds once, a
formula with a sum inside gets #20's edge fix. B2 is the survey's F3 (#29: `dilution`, `solution_conductivity`,
`faraday_mass_deposited`, `faraday_charge_required`, `faraday_mass_ratio` rounded once; `nernst_potential` with an
unbounded exponent, the correctly rounded ln Q its primitive) and F5 (#30: `absorbance`,
`concentration_from_absorbance`, `rigid_rotor_energy`, `rotational_constant`, `diatomic_moment_of_inertia` rounded once;
`vibrational_frequency` the correctly rounded √ of the exact k/μ). Rust's checks, Err codes and order are kept. The
corpus keeps the oracle's values; the rows where the port's value differs carry it in their note, and the harness maps
and counts them per function. `scripts/oracle/src/audit.rs` appends each module's B2 edge rows with its own seed:
solution 28,566 → 29,024, electrochemistry 18,574 → 19,397, spectroscopy 66,691 → 67,869 (2,459 rows).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | of the rows before B2 | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `solution::dilution` | B | 473 | 455 | 18 | 94 (#29) | 38 of 208 | 0 |
| `solution::solution_conductivity` | B | 379 | 379 | 0 | 148 (#29) | 50 of 186 | 0 |
| `electrochemistry::faraday_mass_deposited` | B | 4,165 | 4,137 | 28 | 904 (#29) | 870 of 3,975 | 0 |
| `electrochemistry::faraday_charge_required` | B | 2,356 | 2,328 | 28 | 644 (#29) | 565 of 2,168 | 0 |
| `electrochemistry::faraday_mass_ratio` | B | 2,388 | 2,348 | 40 | 847 (#29) | 716 of 2,199 | 0 |
| `electrochemistry::nernst_potential` | C | 1,741 | 1,686 | 55 | 119 (#29, unbounded) | 2 of 1,485 | 0 |
| `spectroscopy::absorbance` | B | 771 | 771 | 0 | 195 (#30) | 131 of 560 | 0 |
| `spectroscopy::concentration_from_absorbance` | B | 724 | 701 | 23 | 219 (#30) | 130 of 564 | 0 |
| `spectroscopy::vibrational_frequency` | B | 3,473 | 3,450 | 23 | 706 (#30, √) | 440 of 3,047 | 0 |
| `spectroscopy::rigid_rotor_energy` | B | 1,142 | 1,142 | 0 | 344 (#30) | 273 of 1,015 | 0 |
| `spectroscopy::rotational_constant` | B | 1,654 | 1,641 | 13 | 524 (#30) | 459 of 1,587 | 0 |
| `spectroscopy::diatomic_moment_of_inertia` | B | 627 | 627 | 0 | 118 (#30) | 111 of 440 | 0 |

- **The noted rows** are read by `_par_got_noted` (the Result functions) and `_par_got_noted_f` (the four f64 ones,
  `solution_conductivity`, `absorbance`, `rigid_rotor_energy`, `diatomic_moment_of_inertia`): the port's value must be
  the note's bit for bit, and the row is accepted under ADR 2 even within class B's 2 ulp. Every other row of the twelve
  is the port's value and the oracle's at once (0 ulp). Of the rows that existed before B2, the monomials change on a
  fifth to a third of their ordinary rows and at their edges, the √ on about an eighth (Rust's √ of RN(k/μ) misses one
  input in eight), and `nernst_potential` only at its two edge rows where R·T passes DBL_MAX (T = DBL_MAX and 10³⁰⁸ K).
  The 1,132 `nernst_potential_25c` rows are unchanged: T = 298.15 K keeps Rust's chain normal.
- **The proofs** (`validate.py` §20). Each row's port value recomputed independently — the monomials with `Fraction`,
  the √ with Python's `math.isqrt` and again with MPFR's √ of a 256-bit quotient (`mpfr_ref.ux_sqrt_div_final`), Nernst
  through `mpfr_ref.UX` with MPFR's log and `ux_sub_final` — and each note proven to sit exactly where it differs from
  the oracle's, naming it; no `nernst_potential` row whose f64 chain stays normal is noted (1,455 rows: Rust's bits),
  every `nernst_potential_25c` row's chain is normal, glibc's ln is correctly rounded on every Nernst row (so the
  generator's notes, from glibc's ln, are the port's), and no √ row is a rounding boundary. The hard rows: 818 where
  Rust's value is 0, ±∞ or NaN and the port's representable (56 `dilution`, 64 `solution_conductivity`, 9
  `faraday_mass_deposited`, 28 `faraday_charge_required`, 71 `faraday_mass_ratio`, 70 `nernst_potential`, 76
  `absorbance`, 79 `concentration_from_absorbance`, 336 `vibrational_frequency`, 29 `rigid_rotor_energy`), 409 midpoints
  of the 53-bit grid, 1,309 subnormal results with 60 of the subnormal grid's ties; for the √ 86 exact roots, 195
  quotients past DBL_MAX, 146 below 2⁻¹⁰⁷⁴, 168 subnormal operands, 3 subnormal results, 13 roots within 2⁻⁹⁸ of a
  53-bit midpoint (twelve from continued-fraction convergents of m², where the fast path's test fails); no row where
  Rust's NaN stands for an out-of-range value (none is possible in these functions: their NaNs from finite inputs are
  ∞·0 with an exact zero factor or 0/0 with an exact zero numerator).
- **`cr_verify.py`**: `sqrtdiv` (`_km_cr_sqrt_div` on 326,845 arguments: every binade of both operands, typical HCl
  values, k/μ past either end, subnormal operands and results, exact roots, roots within ulps and within 2⁻¹⁰⁰ of a
  53-bit midpoint, the domain) and the twelve functions — `dil` 220,008, `cond` 250,121, `fmass` 210,010, `fcharge`
  210,007, `fratio` 210,008, `nernst` 200,009, `abs` 281,000, `conc` 200,008, `vib` 266,885, `rotor` 200,009, `rot`
  200,006, `moment` 311,000 (3,085,916 in all) — the public function, the shape's fast path where it answers and the
  slow path forced, against `Fraction`, exact integer roots and `mpfr_ref.UX`: 0 mismatches, the same bits and flags on
  x86_64 ELF, x86_64 PE and aarch64. The fast paths decline on the edge, midpoint and subnormal sections only (none on
  the typical ones); the √'s on 19,779 of the 20,000 roots within 2⁻¹⁰⁰ of a midpoint, which its exact path decides.

Tests: `tests/mathx.tcyr`'s `b2_values` and `b2_agrees`; `tests/solution.tcyr`'s and `tests/electrochemistry.tcyr`'s
`cyrius_adr29`, `tests/spectroscopy.tcyr`'s ADR 0002 #30 group; no Rust test changes.

**Cost** (`tests/kimiya.bcyr`, before → after, the same host; `docs/benchmarks-rust-v-cyrius.md`'s B2 section):
`spectroscopy/absorbance` 5 → 68 ns (Rust 0.98), `electrochemistry/nernst_potential` 83 → 92 ns (Rust 6.42),
`dilution` 17 → 86, `solution_conductivity` 6 → 72, `faraday_mass_deposited` 19 → 109, `faraday_charge_required`
21 → 122, `faraday_mass_ratio` 33 → 148, `concentration_from_absorbance` 16 → 90, `vibrational_frequency` 18 → 87,
`rigid_rotor_energy` 14 → 114, `rotational_constant` 18 → 117, `diatomic_moment_of_inertia` 11 → 74; the other paths
`nernst_potential_edge` 202 ns, `vibrational_frequency_edge` 88 ns, `vibrational_frequency_subnormal` 883 ns,
`faraday_mass_ratio_tie` 402 ns.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 334,992 ok, 0 failed, 0 measured,
0 pending, 38,333 accepted (809 under ADR 6; under ADR 2 as §21 plus 2,756 #29 and 2,106 #30 rows), 0 glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 334992 ok, 0 failed, 0 measured, 0 pending, 38333 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 23. The overflow audit's B3: gas laws, potentials, Born–Landé and binding energy, ADR 0002 #31 and #32 (2026-11-11)

B1's decisions unchanged (ADR 0002's B3 addition): a single product or quotient of inputs and constants, possibly under a
final square root, rounds once; a formula with a sum inside gets #20's edge fix; Rust's NaN for an out-of-range value
becomes the correctly rounded ±∞ or 0. B3 is the survey's F2 (#31: `ideal_gas_pressure`, `ideal_gas_volume`,
`gas_density` rounded once; `van_der_waals_pressure`, `peng_robinson_pressure`, `redlich_kwong_pressure` with an
unbounded exponent, the co-volume tests on the unbounded co-volume, Tc^2.5 exactly rescaled) and F6 (#32: `coulomb`,
`coulomb_force` rounded once; `morse_width_parameter` the correctly rounded ω·√(μ/(2·D_e)); `lennard_jones`,
`born_lande_lattice_energy`, `binding_energy_per_nucleon` with an unbounded exponent), folding M4d's #17 and #18 into
#32. Rust's checks, Err codes and order are kept. The corpus keeps the oracle's values; the rows where the port's result
differs carry it in their note (its value, or for the equations of state its Err), and the harness maps and counts them
per function. `scripts/oracle/src/audit.rs` appends each module's B3 edge rows with its own seed: gas 21,093 → 22,773,
potential 31,761 → 33,464, inorganic 15,162 → 15,416, nuclear 54,057 → 54,224 (3,804 rows).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | changing, of the rows before B3 | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `gas::ideal_gas_pressure` | B | 474 | 451 | 23 | 146 (#31) | 73 of 256 | 0 |
| `gas::ideal_gas_volume` | B | 393 | 370 | 23 | 148 (#31) | 87 of 255 | 0 |
| `gas::gas_density` | B | 414 | 386 | 28 | 222 (#31) | 57 of 205 | 0 |
| `gas::van_der_waals_pressure` | B | 610 | 529 | 81 | 206 (#31, unbounded; 3 a co-volume decision) | 1 of 297 | 0 |
| `gas::peng_robinson_pressure` | B | 1,003 | 810 | 193 | 201 (#31, unbounded; 93 a co-volume decision) | 3 of 660 | 0 |
| `gas::redlich_kwong_pressure` | C | 1,082 | 921 | 161 | 234 (#31, unbounded; 82 a co-volume decision) | 0 of 623 | 0 |
| `potential::lennard_jones` | B | 2,421 | 2,358 | 63 | 582 (#32, unbounded; 244 with ε ≥ 2¹⁰²²) | 100 of 2,105 | 0 |
| `potential::morse_width_parameter` | B | 5,018 | 4,985 | 33 | 1,860 (#32, √; 340 with D_e ≥ 2¹⁰²³) | 1,552 of 4,509 | 0 |
| `potential::coulomb` | B | 2,369 | 2,355 | 14 | 730 (#32) | 519 of 1,930 | 0 |
| `potential::coulomb_force` | B | 2,369 | 2,355 | 14 | 679 (#32) | 437 of 1,930 | 0 |
| `inorganic::born_lande_lattice_energy` | B | 3,623 | 3,517 | 106 | 175 (#32, unbounded) | 23 of 3,369 | 0 |
| `nuclear::binding_energy_per_nucleon` | B | 785 | 704 | 81 | 156 (#32, unbounded) | 0 of 618 | 0 |

- **The noted rows** are read by `_par_got_noted` and, for the three equations of state, the new `_par_got_noted_r`
  (a note's value, or its `(E:InvalidInput)`): the port's result must be the note's bit for bit, and the row is accepted
  under ADR 2 even within class B's 2 ulp. Of the 1,157 #31 rows, 98 are the port's Err where Rust's rounded co-volume
  accepts and 80 the port's value where Rust's refuses. Every other row of the twelve is the port's result and the
  oracle's at once (0 ulp). "Changing" counts the rows that existed before B3 whose expected port value moves: the
  monomials on a quarter to a third of their ordinary rows and at their edges, the #20-style functions only at their
  edges (vdW's one subnormal-degraded row, Peng–Robinson's subnormal Tc rows, none of Redlich–Kwong's or the binding
  energy's), and for `lennard_jones` and `morse_width_parameter` the rows not already mapped by #17 / #18 with the same
  value: all 180 #17 rows keep theirs (now noted under #32), 128 of #18's 181 do, 42 move by one ulp, 3 by two and 8 by up
  to 1.3·10¹² ulp (a subnormal μ/(2·D_e) #18 still rounded at the subnormal grid).
- **The proofs** (`validate.py` §21). Each row's port result recomputed independently — the monomials with `Fraction`,
  the Morse width with Python's `math.isqrt` and again with MPFR's √ of a 320-bit quotient
  (`mpfr_ref.ux_mul_sqrt_div_final`), the #20-style functions through `mpfr_ref.UX` with MPFR's own pow for Tc^2.5
  (`UX.pow`) and the final operations — and each note proven to sit exactly where it differs from the oracle's, naming
  it; no row whose f64 chain stays in the normal range is noted (285 `van_der_waals_pressure`, 570
  `peng_robinson_pressure`, 540 `redlich_kwong_pressure`, 1,480 `lennard_jones`, 3,174 `born_lande_lattice_energy`, 544
  `binding_energy_per_nucleon` rows: Rust's bits); #17's (ε·d)·4 is the port's value on all 366 rows with ε ≥ 2¹⁰²² and a
  normal d chain; Tc^2.5's rescale is checked on 878 rows; glibc's pow(Tc, 2.5) is correctly rounded on every
  Redlich–Kwong row (so the notes, made against glibc's oracle, are against the corrected one). The hard rows: 2,085 where
  Rust's value is 0, ±∞ or NaN and the port's representable, 232 where Rust's NaN is the value ±∞ (`lennard_jones` past
  σ/r = 2^170.7, the equations of state), 137 where Rust's other special differs from an out-of-range value (+0 for the
  port's −0), 178 co-volume decisions, 215 midpoints of the 53-bit grid (q·R, q·k_e), 891 subnormal results with 144 of
  the subnormal grid's ties, 272 Tc^2.5 past either end; for the Morse width 18 exact roots, 122 midpoints (ties to even),
  153 quotients μ/(2·D_e) past DBL_MAX, 446 below 2⁻¹⁰⁷⁴, 169 subnormal operands, 300 subnormal results and 18 roots within
  2⁻⁹⁸ of a 53-bit midpoint.
- **`cr_verify.py`**: `wsqrt` (`_km_cr_mul_sqrt_ratio` on 316,971 arguments: every binade of each operand, e in [−4, 4]
  and far, x/y and the result past either end, subnormal operands and results, exact roots, its midpoints at both grids,
  roots within ulps of a midpoint, the domain) and the twelve functions — `igp` 220,010, `igv` 220,010, `dens` 200,008,
  `vdw` 180,009, `prp` 180,007, `rkp` 180,006, `lj` 200,009, `width` 316,695, `coul` 210,700, `force` 210,700, `lande`
  200,008, `bea` 180,009 (2,815,142 in all) — the public function, the fast path where it answers and the slow path
  forced, against `Fraction`, exact integer roots and `mpfr_ref.UX`: 0 mismatches, the same bits and flags on x86_64 ELF,
  x86_64 PE and aarch64. The fast paths decline on the edge, midpoint and subnormal sections only (none on the typical
  ones).

Tests: `tests/mathx.tcyr`'s `b3_values` and `b3_agrees`; `tests/gas.tcyr`'s `cyrius_adr31`, `tests/potential.tcyr`'s
`cyrius_adr32` (and `cyrius_exact_overflow_edges` for the fold), `tests/inorganic.tcyr`'s `cyrius_adr32_born_lande`,
`tests/nuclear.tcyr`'s `cyrius_adr32_bea`; no Rust test changes.

**Cost** (`tests/kimiya.bcyr`, before → after, the same host; `docs/benchmarks-rust-v-cyrius.md`'s B3 section):
`gas/ideal_gas_pressure` 18 → 119 ns (Rust 2.18), `nuclear/binding_energy_per_nucleon_fe56` 28 → 29 ns (Rust 2.02),
`potential/lennard_jones` 36 → 39 ns, `ideal_gas_volume` 20 → 119, `gas_density` 20 → 108, `van_der_waals_pressure`
35 → 55, `peng_robinson_pressure` 78 → 100, `redlich_kwong_pressure` 182 → 187, `coulomb` 16 → 126, `coulomb_force`
18 → 145, `morse_width_parameter` 33 → 135, `born_lande_lattice_energy` 46 → 50; the slow paths 117–618 ns, the Morse
width's exact root 1.27 µs.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 333,818 ok, 0 failed, 0 measured,
0 pending, 43,311 accepted (809 under ADR 6; under ADR 2 as §22 plus 1,157 #31 and 4,182 #32 rows, less #17's 180 and
#18's 181, now among #32's), 0 glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 333818 ok, 0 failed, 0 measured, 0 pending, 43311 accepted (ADR 6: 809), 0 glibc-matching (failed) ===
```

## 24. The overflow audit's B4: sums with cancellation and the Shomate polynomials, ADR 0002 #33 and #34; #29 corrected (2026-11-11)

B1's decisions unchanged (ADR 0002's B4 addition): every function here has a sum inside, so each gets #20's edge fix —
Rust's operation sequence, its summation order included (`.sum()` from −0.0, thermochem's `total += coeff * prop` from
+0.0), with an unbounded exponent and the final operation rounded once, behind a fast-path test that proves Rust's chain
stayed normal (Rust's bits there); Rust's NaN for an out-of-range value (∞ − ∞) becomes the correctly rounded ±∞, and an
∞ − ∞ whose true value is finite gives that value. B4 is the survey's F7 (#33: `hess_law`, `enthalpy_from_formation`,
the three thermochem reaction sums, `q_value`, `ionic_strength`, `born_haber_lattice_energy`, `gibbs_free_energy`,
`kohlrausch_molar_conductivity`, `limiting_molar_conductivity`, `zero_order_concentration`) and F8 (#34: `Shomate::cp`,
`enthalpy_antiderivative`). For a pure sum the fast test is "result finite" (a sum of doubles is exact below 2⁻¹⁰²¹, so
only overflow leaves the range: proven in the ADR, checked here row by row); a product inside takes `_km_ux_normal` or
an exact zero. Rust's checks, Err codes and order are kept. The corpus keeps the oracle's values;
`scripts/oracle/src/audit.rs` appends each module's B4 edge rows with its own seed: thermo 1,644 → 1,828, reaction 1,558
→ 1,730, nuclear 54,224 → 54,312, solution 29,024 → 29,454, inorganic 15,416 → 15,586, kinetics 31,210 → 31,381,
thermochem 9,857 → 11,149 (2,507 rows), and electrochemistry 19,397 → 19,420 for #29's correction (23 rows).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | changing, of the rows before B4 | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `thermo::hess_law` | B | 310 | 310 | 0 | 28 (#33) | 0 of 215 | 0 |
| `thermo::enthalpy_from_formation` | B | 248 | 248 | 0 | 27 (#33) | 0 of 159 | 0 |
| `thermochem::reaction_enthalpy` | B | 597 | 590 | 7 | 115 (#33, after #1's note) | 2 of 429 | 0 |
| `thermochem::reaction_gibbs_energy` | B | 597 | 590 | 7 | 113 (#33, after #1's note) | 2 of 429 | 0 |
| `thermochem::reaction_entropy` | B | 597 | 590 | 7 | 66 (#33) | 2 of 429 | 0 |
| `nuclear::q_value` | B | 474 | 474 | 0 | 58 (#33) | 0 of 386 | 0 |
| `solution::ionic_strength` | B | 411 | 411 | 0 | 13 (#33) | 0 of 320 | 0 |
| `inorganic::born_haber_lattice_energy` | B | 666 | 666 | 0 | 74 (#33) | 0 of 496 | 0 |
| `reaction::gibbs_free_energy` | B | 632 | 615 | 17 | 57 (#33) | 0 of 460 | 0 |
| `solution::kohlrausch_molar_conductivity` | B | 428 | 412 | 16 | 54 (#33) | 0 of 258 | 0 |
| `solution::limiting_molar_conductivity` | B | 439 | 439 | 0 | 31 (#33) | 0 of 270 | 0 |
| `kinetics::zero_order_concentration` | B | 673 | 673 | 0 | 61 (#33) | 0 of 502 | 0 |
| `Shomate::cp` | B | 1,582 | 1,582 | 0 | 185 (#34) | 70 of 1,188 | 0 |
| `Shomate::enthalpy_antiderivative` | B | 1,582 | 1,582 | 0 | 25 (#34) | 6 of 1,188 | 0 |
| `electrochemistry::nernst_potential` | C | 1,764 | 1,709 | 55 | 136 (#29: 17 more) | 0 of 1,741 | 0 |

- **The noted rows** are read by `_par_got_noted` / `_par_got_noted_f` (for the two J/mol sums after ADR 0002 #1's note,
  `… [J/mol: … (ADR 0002 #1)] [ADR 0002 #33: … (f:…)]`): the port's value must be the note's bit for bit, and the row is
  accepted under ADR 2. Every other row is the port's value and the oracle's at once (0 ulp). "Changing" counts the rows
  that existed before B4 whose expected port value moves: the survey's six thermochem rows (two per sum: Al₂O₃ ×10³⁰⁸
  both sides, NaN → +0) and its 76 Shomate rows (`cp` 70: 10 at T → 0 for the 20.786-only set, NaN → 20.786, and 60 at
  T = 10³⁰⁰ and DBL_MAX for the tabulated segments, NaN → ±∞; `enthalpy_antiderivative` 6: at 5·10⁻³²⁴ K NaN →
  1.04·10⁻³²², and three at 2⁻¹⁰²² K degraded). The survey counted 93 NaN-for-∞ Shomate rows; 33 of them are
  `enthalpy_antiderivative` at T = −0, where its replica lost the zero's sign: there Rust's +sign(E)·∞ is IEEE's E/(−0)
  and the unbounded evaluation's too, so they stay. The other F7 functions had no failing golden row.
- **#29's correction.** B2's `_km_nernst_fast` took 2⁻¹⁰²² itself as normal, so a product c·ln Q in
  [2⁻¹⁰²² − 2⁻¹⁰⁷⁵, 2⁻¹⁰²² − 2⁻¹⁰⁷⁶), which IEEE rounds up to 2⁻¹⁰²² and 53-bit rounding to 2⁻¹⁰²² − 2⁻¹⁰⁷⁵, kept Rust's
  value; the bound is now `_km_ux_normal`'s 2⁻¹⁰²¹. The 23 new rows (`NERNST_2M1022`: the three the main session found,
  eleven more from a seeded search, and the first three again with E° = 3, 2 and 0 units of 2⁻¹⁰⁷⁴) are noted where E°
  is an odd multiple of 2⁻¹⁰⁷⁴ (17 rows: #20's value is the subnormal tie's even neighbour, −0x0.ffffffffffffep-1022 for
  Rust's −0x0.fffffffffffffp-1022) and plain where it is even. No earlier row changes (the 1,455 rows whose chain is
  normal are the same).
- **The proofs** (`validate.py` §22). Each row's port value recomputed through `mpfr_ref.UX` and the new `ux_sum` /
  `ux_sum_final` (Rust's summation orders), the final operations by `ux_add_final`, `ux_sub_final`, `ux_mul_final`, and
  each note proven to sit exactly where it differs from the oracle's, naming it. No row whose f64 chain stays in the
  normal range is noted (245 `hess_law`, 184 `enthalpy_from_formation`, 448, 458 and 448 for the reaction sums, 372
  `q_value`, 389 `ionic_strength`, 507 `born_haber_lattice_energy`, 453 `gibbs_free_energy`, 252
  `kohlrausch_molar_conductivity`, 270 `limiting_molar_conductivity`, 496 `zero_order_concentration`, 947 `cp`, 1,076
  `enthalpy_antiderivative` rows: Rust's bits). The pure-sum lemma: on 786 rows of the three pure sums with finite
  inputs and finite sums every partial sum is exactly MPFR's (226 more have a sum past DBL_MAX). The data-backed Shomate
  callers: every SHOMATE_DATA segment is in the port's box, and the 1,937 golden flame rows' 324,925 polynomial
  evaluations are all inside it. §16's, §19's and §20's shared tracer `_t_chk` now flags a product or quotient of
  exactly 2⁻¹⁰²² that is not its exact value's 53-bit rounding (#29's correction; no count moves). The noted rows by
  kind: 522 where Rust's value is 0, ±∞ or NaN and the port's representable, 165 where Rust's NaN is the value ±∞, 1
  where Rust's other special differs from an out-of-range value, 5 where only a zero's sign differs
  (`born_haber_lattice_energy`'s −2⁻¹⁰⁷⁵, `zero_order_concentration`'s clamp on the unbounded difference), 34 degraded
  (the value normal, Rust's more than 2 ulp off), 180 within 2 ulp or subnormal.
- **`cr_verify.py`**: the twelve families `hess` 110,008, `eff` 110,005, `rsum` 110,005, `qv` 110,005, `ionic` 100,006,
  `haber` 110,005, `gibbs` 100,006, `kohl` 100,006, `lim` 100,004, `zoc` 100,005, `shcp` 100,007, `shh` 100,007
  (1,250,069 in all) — the public function, the Rust-chain fast path where its test passes and the unbounded-exponent
  slow path forced, against `mpfr_ref.UX` with `ux_sum` — and `nernst`'s new region of 2,800 products at 2⁻¹⁰²² (202,809
  in all): 0 mismatches, the same bits and flags on x86_64 ELF, x86_64 PE and aarch64. The fast paths decline on the
  edge and subnormal sections only (none on the typical ones).

Tests: `tests/thermo.tcyr`'s `cyrius_adr33_sums`, `tests/reaction.tcyr`'s `cyrius_adr33_gibbs`, `tests/nuclear.tcyr`'s
`cyrius_adr33_q_value`, `tests/solution.tcyr`'s `cyrius_adr33_solution`, `tests/inorganic.tcyr`'s
`cyrius_adr33_born_haber`, `tests/kinetics.tcyr`'s `cyrius_adr33_zero_order`, `tests/thermochem.tcyr`'s
`cyrius_adr33_reaction_sums` and `cyrius_adr34_shomate`, `tests/electrochemistry.tcyr`'s `cyrius_adr29_2m1022` (the
23 rows; it fails on B2's code); no Rust test changes.

**Cost** (`tests/kimiya.bcyr` and the new `tests/audit.bcyr`, before → after, the same host;
`docs/benchmarks-rust-v-cyrius.md`'s B4 section): `reaction/gibbs_free_energy` 17 → 18 ns (Rust 1.75),
`thermochem/reaction_enthalpy_ch4` 259 → 293 ns (Rust 38.58), `thermochem/shomate_cp` 15 → 32 ns (Rust 2.34: the box
test), `thermochem/enthalpy_change_cp` 171 → 171 ns (Rust 24.00) and `thermochem/adiabatic_flame_ch4_air` 3.40 → 3.29 µs
(Rust 301.48 ns: the table-row path tests T alone, inline), `electrochemistry/nernst_potential` 90 → 89 ns (Rust 6.42;
#29's bound); Cyrius-only `hess_law` 13 → 15, `enthalpy_from_formation` 20 → 24, `reaction_gibbs_energy` 259 → 299,
`reaction_entropy` 259 → 286, `q_value` 24 → 26, `ionic_strength` 24 → 31, `born_haber_lattice_energy` 10 → 14,
`kohlrausch_molar_conductivity` 22 → 28, `limiting_molar_conductivity` 10 → 24, `zero_order_concentration` 12 → 17,
`shomate_enthalpy_antiderivative` 37 → 54 ns; the slow paths 117–587 ns (`hess_law_edge` 162, `reaction_enthalpy_edge`
587, `gibbs_free_energy_edge` 117), the Shomate polynomials' 311 and 474 ns.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 335,424 ok, 0 failed, 0 measured,
0 pending, 44,235 accepted (809 under ADR 6; under ADR 2 as §23 plus 697 #33, 210 #34 and 17 more #29 rows), 0
glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 335424 ok, 0 failed, 0 measured, 0 pending, 44235 accepted (ADR 6:
809), 0 glibc-matching (failed) === ```

## 25. The overflow audit's B5: the exp / exp10 arguments, ADR 0002 #35 (2026-11-11)

B1's decisions unchanged (ADR 0002's B5 addition): `equilibrium_constant`'s K = exp(−ΔG/(R·T)) and the activity models'
γ = 10^(log₁₀ γ) are no products or quotients of inputs, so their *arguments* get #20's edge fix — Rust's sequence for
the argument with an unbounded exponent, its final quotient or product rounded once into binary64, then the unchanged
correctly rounded `_km_cr_exp` / `_km_cr_exp10` — behind inline fast tests that prove Rust's chain gives the result (R·T
in [2⁻¹⁰²¹, DBL_MAX]; A·z² finite; the extended law's numerator and (B·å)·√I finite), and `equilibrium_constant`'s
ComputationError judged on the port's K. No new primitive: exp / 10^x of the binary64 argument is the correctly rounded
exp / 10^x of the 53-bit unbounded one (the ADR's lemma, checked here on every row). Rust's checks, Err codes and order
are kept. The corpus keeps the oracle's values; `scripts/oracle/src/audit.rs` appends each module's B5 edge rows with
its own seed: reaction 1,730 → 2,406 (676 rows), solution 29,454 → 30,644 (1,190 rows).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | changing, of the rows before B5 | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `reaction::equilibrium_constant` | C | 1,759 | 1,621 | 138 | 326 (#35: 27 the port's Err, 33 its K where Rust's is the Err) | 0 of 1,083 | 0 |
| `solution::debye_huckel_limiting` | C | 783 | 768 | 15 | 55 (#35) | 0 of 503 | 0 |
| `solution::debye_huckel_extended` | C | 1,100 | 1,067 | 33 | 385 (#35) | 0 of 538 | 0 |
| `solution::davies_activity` | C | 851 | 836 | 15 | 79 (#35) | 0 of 503 | 0 |

- **The noted rows** are read by `_par_got_noted_k` (`equilibrium_constant`: the note's K bit for bit, or its
  `(E:ComputationError)]`, which the port must return) and `_par_got_noted` (γ), and accepted under ADR 2. Every other
  row is the port's result and its reference at once (0 ulp; the reference is the corrected oracle's where
  `reaction.cr.tsv` / `solution.cr.tsv` has the row: 3 rows of the four functions, unchanged and unnoted). None of the
  2,627 rows before B5 changes, as the survey predicted (1,997 chain-normal, 630 out of range with the same result): the
  parity summary was the same before and after the code change, so B5's rows are all new.
- **The notes' values** are glibc's `exp` and `10.0_f64.powf` of the port's argument, computed in the generator (as B2's
  Nernst ln). glibc's are not proven correctly rounded; `validate.py` requires each to be MPFR's (all are), and none of
  the new rows needs a correction: no oracle value of theirs is misrounded either.
- **The proofs** (`validate.py` §23). Each row's port result recomputed as #20's target itself: the argument in Rust's
  sequence on `mpfr_ref.UX` with every operation at 53 bits, the last one too (X), then MPFR's exp or exp10 of X rounded
  once into binary64 (`mpfr_ref.ux_exp_final`, `ux_exp10_final`, new, with self-checks). The lemma on every row past
  validation (3,526 rows with X normal, 131 past DBL_MAX, 759 at most 2⁻¹⁰²¹): the port's exp / 10^x of x, X's last
  operation rounded once into binary64, is that value. Each note sits exactly where the port's result differs from the
  reference, naming it (or its Err). Every row where the port's fast test passes is unnoted (1,189, 659, 637 and 729
  rows in the order above), and no row whose f64 chain stays in the normal range is noted (1,220, 582, 541 and 655 rows:
  B3's strict tracers). The noted rows by kind: 27 where only the port's K overflows (its ComputationError) and 33 where
  only Rust's does; 307 where Rust's γ is NaN and the value representable (∞·0 at I = ±0 and at Davies' zero bracket,
  the extended law's ∞·0 and ∞/∞); 114 where Rust's value is 0 or ∞ and the port's representable (a subnormal R·T's K,
  the extended law's numerator past DBL_MAX that the denominator brings back); 48 where Rust's NaN stands for a γ that
  is itself out of range (0 or ∞); 283 degraded (the value normal, Rust's more than 2 ulp off: a subnormal R·T, the
  extended law's B·å past DBL_MAX); 33 within 2 ulp or subnormal.
- **`cr_verify.py`**: the four families `keq` 144,934, `dhl` 100,012, `dhe` 130,021, `dav` 130,015 (505,982 in all) —
  the public function, the Rust-chain fast path where its test passes and the unbounded-exponent argument forced on
  every argument, then the correctly rounded exp / 10^x — against the same MPFR target: 0 mismatches, the same bits and
  flags on x86_64 ELF, x86_64 PE and aarch64. The fast paths decline on the edge sections only (none on the typical
  ones).

Tests: `tests/reaction.tcyr`'s `cyrius_adr35_keq` and `tests/solution.tcyr`'s `cyrius_adr35_activity` (the survey's
examples with MPFR's values, the ComputationError flips, R·T and the extended law's numerator at 2⁻¹⁰²² from below,
Davies' zero bracket, 3,000 seeded inputs each against the forced slow paths); no Rust test changes.

**Cost** (`bench_audit_b5` in the new `tests/audit2.bcyr`, before → after, the same host;
`docs/benchmarks-rust-v-cyrius.md`'s B5 section): `reaction/equilibrium_constant` 64 → 64 ns,
`solution/debye_huckel_limiting` 86 → 85, `debye_huckel_extended` 105 → 100, `davies_activity` 98 → 96 (the tests are
inline compares); the slow paths `equilibrium_constant_edge` 26 → 151 ns, `equilibrium_constant_subnormal` 80 → 166,
`debye_huckel_limiting_edge` 30 → 93, `debye_huckel_extended_edge` 45 → 277, `debye_huckel_extended_overflow` 47 → 276,
`davies_activity_edge` 39 → 162.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 336,445 ok, 0 failed, 0 measured, 0
pending, 45,080 accepted (809 under ADR 6; under ADR 2 as §24 plus 845 #35 rows), 0 glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 336445 ok, 0 failed, 0 measured, 0 pending, 45080 accepted (ADR 6:
809), 0 glibc-matching (failed) ===
```

## 26. The overflow audit's B6: the FFT, find_peaks' threshold, the flame's bracket, ADR 0002 #36 … #38 (2026-11-11)

B1's decisions unchanged, with the user's "FFT: both" (the magnitudes and the butterflies, without the range limit) and
"fix all three iterative edges" (the flame's being its bracket's exact sign test); `find_peaks`' exact threshold settled
under the policy (ADR 0002's B6 addition). `fft_spectrum` (#36) runs hisab 1.4.0's transform with #20's semantics over
every operation, each magnitude's √ rounded once, behind a per-operation operand test on Rust's own transform (a bin
whose square sum alone leaves the range gets its unbounded √; a NaN or ±∞ sample keeps Rust's IEEE spectrum);
`find_peaks` (#37) compares a candidate with the exact min + t·(max − min), Rust's rounded threshold deciding behind a
proven error bound; `adiabatic_flame_temperature` (#38) compares the signs of f(T₀) and f(T_max) exactly, and so does its
transcribed bisection. Rust's checks, Err codes and order are kept. The corpus keeps the oracle's values;
`scripts/oracle/` appends each function's B6 edge rows with its own seed: spectroscopy 67,869 → 70,777 (2,393
`find_peaks`, 515 `fft_spectrum` rows), thermochem 11,149 → 11,592 (443 flame rows).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | changing, of the rows before B6 | ulp of the rest |
|---|---|---|---|---|---|---|---|
| `spectroscopy::fft_spectrum` | C | 728 | 704 | 24 | 418 (#36) | 41 of 213 | 0 |
| `spectroscopy::find_peaks` | A | 3,387 | 3,387 | 0 | 222 (#37) | 3 of 994 | — |
| `thermochem::adiabatic_flame_temperature` | B | 2,380 | 1,938 | 442 | 273 (#38: Rust's ComputationError, the port's Ok) | 16 of 1,937 | 0 |

- **The noted rows** carry the port's whole result (`(v:n f:… …)` for the spectrum, `(v:n i:… …)` for the peaks; the
  harness's `_par_map_toks`) or its value and solver path (`(newton, 0 steps) = <x> (f:…)`; `_par_got_noted`), and are
  accepted under ADR 2. Every other row is the port's result and its reference at once. Of the rows before B6 exactly
  the survey's and the brief's: 41 `fft_spectrum` rows (40 where a bin of Rust's is 0, ±∞ or NaN and the port's
  representable — 2,158 bins; the survey counted 2,156 — and 1 where Rust's NaN is the value ∞; a magnitude-only fix
  would repair 28 of them), 3 `find_peaks` rows (`[−0, 5·10⁻³²⁴, 0]` at t = 0.75 and 1 − 2⁻⁵³, `[10, 10.2, 10, 11, 10]`
  at 1 − 2⁻⁵³) and 16 flame rows (four real systems at 10⁻²⁰⁰ and 10⁻¹⁷⁰, at T₀ = 298.15 and 500 K).
- **The flame's kept Rust behaviour**: at such a scale |f| is below Newton's absolute 10⁻³ J/mol from the start, so the
  port returns Newton's initial guess unconverged (CH₄/air at 10⁻²⁰⁰: 2204.756463878327 K; the scale-free root 2327.18
  K), Rust's own answer at any scale where its product does not underflow (10⁻¹⁵⁰, within an ulp).
- **The proofs** (`validate.py` §24). The flame: every row recomputed with the exact tests (2,345 past validation; 47 with
  an underflowed zero product of equal signs, Err in both; 111 with a subnormal nonzero product, bracketed in both), the
  sign tests against Rust's products on 21,444 pairs (they differ on 1,439 and 1,478, each an underflowing product), and
  B4's replay of the flame's Shomate evaluations with the port's own (664,046, all in #34's box). `find_peaks`: every row
  in `Fraction`s; Rust's threshold within the proven bound and the port's bound above it on every row past the checks;
  6,546 candidates, 3,993 decided by the fast test (each the exact decision), 233 where Rust's threshold decides
  otherwise (109 at subnormal or zero thresholds, 16 with ±DBL_MAX ends, 108 other normal near-ties). The FFT: every row
  with a finite signal recomputed on `mpfr_ref.UX` (656 such signals); no row whose chain stays in the normal range noted
  (226), nor one where the port's fast test passes with every bin in range (194); the noted rows by their worst bin: 408
  where Rust's is 0, ±∞ or NaN and the port's representable, 1 where Rust's NaN is ±∞, 8 degraded, 1 within 2 ulp
  (9,177 noted bins).
- **`cr_verify.py`**: `flame` 14,010 arguments (and its bisection's exact same-sign test, 4,604 of them refusing), `pk3`,
  `pk5`, `pk8`, `pk16` 95,000 arrays each (the exact predicate forced on every candidate), `fft1` … `fft256` 110,718 signals
  (the unbounded transform forced), `signsc` 140,110 sums (`_km_sign_scaled` against `Fraction`; its region of a round's
  remainder against a larger deferred term caught a mistyped bound in review, corrected): 0 mismatches, the same bits and
  flags on x86_64 ELF, x86_64 PE and aarch64.

Tests: `tests/thermochem.tcyr`'s `cyrius_adr38_flame_sign` (the survey's example, its ends' −0 product, the endothermic
Err, the bisection's refusal of a +0 product, CH₄/air at 10⁻²⁰⁰ against 10⁻¹⁵⁰) and `tests/spectroscopy.tcyr`'s ADR 0002
#36 group (the survey's examples, the data bound 2⁻⁹²¹ ulp by ulp, n = 4's product below 2⁻¹⁰²², an aliased signal, a
non-finite sample, a bin's square sum past DBL_MAX, 3,000 seeded signals against the forced slow path) and #37 group
(the survey's cases, a 53-bit tie, ±DBL_MAX thresholds, a +∞ candidate, `_km_sign_scaled` across rounds, 20,000 seeded
arrays with near-ties against the exact predicate forced); no Rust test changes.

**Cost** (`tests/kimiya.bcyr` before → after, the same host, alternating runs; `bench_audit_b6` in `tests/audit2.bcyr`;
`docs/benchmarks-rust-v-cyrius.md`'s B6 section): `fft_spectrum_256` 27.3 → 30.5 µs, `_1024` 129.2 → 143.1, `_4096`
605.6 → 669.4 (+11–12 %), `find_peaks_1000` 19.0 → 20.3 µs, `adiabatic_flame_ch4_air` 3.37 → 3.40 µs; the edges
`fft_spectrum_256_huge` 27.7 → 318.1 µs, `_subnormal` 35.4 → 349.8, `_squares` 27.4 → 45.1,
`find_peaks_1000_subnormal` 19.5 → 39.0 µs, `adiabatic_flame_tiny` 0.96 → 1.48 µs.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 338,883 ok, 0 failed, 0 measured, 0
pending, 45,993 accepted (809 under ADR 6; under ADR 2 as §25 plus 913 #36–#38 rows), 0 glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 338883 ok, 0 failed, 0 measured, 0 pending, 45993 accepted (ADR 6:
809), 0 glibc-matching (failed) ===
```

## 27. The overflow audit's B7: balancing on unbounded integers, ADR 0002 #39 (2026-11-12)

B1's decisions unchanged, with "Balancing: multi-word integers, no size limit" (the survey's remedy (a), settled by the
main session under the user's policy, not asked; ADR 0002's B7 addition). `balance_equation` (#39) returns Rust's
algorithm with its i64 and i128 replaced by mathematical integers: Rust's i64 code runs first, unchanged, and at its
first overflow the same steps start again from the original matrix on signed multi-word integers, their tables sized
from a proven Hadamard bound. Every overflow Err disappears; every other Err, its code and Rust's order are kept, the
buffer check after. The corpus keeps the oracle's values; `scripts/oracle/` appends B7's 521 edge rows with their own
seed: stoichiometry 47,776 → 48,297 (`balance_equation` 3,329 → 3,850).

| Function | Class | Rows | Oracle Ok | Oracle Err | Noted (port ≠ oracle) | changing, of the rows before B7 |
|---|---|---|---|---|---|---|
| `stoichiometry::balance_equation` | A | 3,850 | 1,991 | 1,859 | 413 (#39: Rust's ComputationError, the port's Ok) | 104 of 3,329 |

- **The noted rows** carry the port's whole result, `(v:n i:… …)` (the harness's `_par_map_toks`), and are accepted under
  ADR 2; every other row is the port's result and its reference at once (the 78 #7 rows keep their notes). Of the rows
  before B7 exactly the survey's 104, by (m, n): 55 (2, 3), 10 (8, 9), 6 each (6, 7), (9, 9) and (10, 9), 5 (9, 8), 3
  each (8, 8), (7, 8), (8, 7) and (7, 7), 2 each (6, 6) and (7, 6); Rust overflows on 20 more of them whose exact result
  is still the ComputationError (12 ambiguous, 2 trivial, 1 zero coefficient, 5 past u32), unnoted.
- **The proofs** (`validate.py` §25). Every one of the 3,772 rows with an integer counterpart recomputed with the port's
  semantics on Python ints and checked against the exact null space (§18's Fraction RREF); each note proven; the strict
  tracer (the site of Rust's first i64 overflow): Rust overflows on 620 rows, 413 of them noted, and every row where it
  does not is unnoted; by site, pivot·a 587 (389 Ok exactly), factor·a 18 (16), the difference 8 (7), the pivot row's
  negation 1 (1), a reduced row's gcd of 2⁶³ 3, the lcm 1, x's product 1, x's negation 1 (0 Ok each: proven Err); the
  207 still Errs: 103 ambiguous or trivial, 38 mixed, 45 past u32, 21 zero. The size bound on every row (the largest
  stored value 1,823 bits, the largest product 3,641) and x's gcd of 1 before reduce_row on all 2,588 rows with a
  one-dimensional null space and no zero coefficient.
- **`cr_verify.py`**: `bal23`, `bal34`, `bal56`, `bal89`, `bal1213`, `bal2425`, 54,306 matrices (2 × 3 … 24 × 25): the
  public result and the multi-word path forced against Rust's algorithm on Python ints, the fast path's overflow report
  against a tracer of Rust's checked operations (it overflows on 37,380 of them): 0 mismatches, the same words and flags
  on x86_64 ELF, x86_64 PE and aarch64.

Tests: `tests/stoichiometry.tcyr`'s `cyrius_adr39_unbounded_integers` (the survey's example, every reachable overflow
site, each Err after an overflow, u32::MAX against 2³², the buffer checks after a multi-word Ok),
`cyrius_adr39_size_and_forced` (32 × 33 dense, 600 seeded matrices against the forced path) and `cyrius_adr39_multiword`
(the helpers at their edges); no Rust test changes.

**Cost** (before → after, the same host, alternating runs; `docs/benchmarks-rust-v-cyrius.md`'s B7 section): the fast
path `balance_ch4_combustion` 805 → 778 ns, `balance_kmno4_hcl` 2.24 → 2.18 µs; `bench_audit_b7` (Rust's overflow Err,
then the exact result) `balance_survey_2x3` 0.12 → 3.6 µs, `balance_overflow_10x9` 6.6 → 57 µs, `balance_dense_30x31`
5.4 µs → 158 ms.

Summary, every target (x86_64 ELF, x86_64 PE and aarch64): **18 modules, 0 failing; 338,991 ok, 0 failed, 0 measured, 0
pending, 46,406 accepted (809 under ADR 6; under ADR 2 as §26 plus 413 #39 rows), 0 glibc-matching.**

```text
=== parity summary: 18 modules, 0 failing | rows: 338991 ok, 0 failed, 0 measured, 0 pending, 46406 accepted (ADR 6:
809), 0 glibc-matching (failed) ===
```

## 28. The overflow audit's B10a: e^x, e^x − 1 and 10^x with an unbounded exponent, for ADR 0002 #40 (2026-11-12)

The first part of the survey's B10 (ADR 0002's B10a addition): the primitives of #40's chains, `_km_cr_exp_ux`,
`_km_cr_expm1_ux` and `_km_cr_exp10_ux` in `src/mathx.cyr`, each a 53-bit significand correctly rounded at any exponent,
exact up to MPFR's widest exponent range and saturating as MPFR does past it. Nothing calls them yet, so no golden row,
note or mapping changes: the corpus and the parity line are §27's.

- **`cr_verify.py`**: `exp_ux` 139,453, `expm1_ux` 168,035 and `exp10_ux` 140,700 arguments (448,188), as (s, e) pairs,
  against MPFR at its widest exponent range (`mpfr_ref.UX.exp`, `.expm1`, `.exp10`, read back by `UX.parts`): specials
  and exponents to ±2⁶³; every binade from 2⁻¹²⁰⁰ to 2⁶⁵ of both signs (45,816); binary64's own range (30,026), where
  MPFR's 53-bit value is checked equal to its binary64 rounding wherever that is normal (79,213, 134,297 and 78,875
  arguments) and the port's pair to its binary64 function's at every normal double x; the tiny end (xe −60 … −49); each
  tier's edges (708, 1024 or 307, 512; 2⁴⁰ and 2⁴¹, the double-double reduction's end; binary64's thresholds); doubles
  near K·ln2/512 and (K + ½)·ln2/512 (log₁₀2/512 for 10^x) with K of every bit length to 71 (30,000); Lefèvre–Muller's
  hard cases; |x| from 10³ to 3.2·10¹⁸ (17,404); the saturation edges at 2⁶¹ (2⁶⁰) ± 60 ulps; expm1's −1 region (−40 …
  40, around M1 and 120·ln 2: 28,606) and exp10's integers −400 … 400, the ulps around ±30 and around 10²³ (1,247). The
  function, its fast path where its test passes, and the accurate path forced on every argument: 0 mismatches, the same
  words and flags on x86_64 ELF, x86_64 PE and aarch64; the fast path falls back on 10, 14 and 2 of them (about 2·10⁻⁵
  past binary64's range), about a minute of the run.
- **Measured errors** (24,000 arguments past binary64's range each, against 500-bit MPFR): the integer reduction's r
  within 2^-168.3 (bound 2⁻¹⁶²), the fast core 2^-71.09 and 2^-71.07 after the integer and the double-double reduction
  (bound 0.9·2⁻⁷⁰, test ε = 2⁻⁶⁹), the accurate path 2^-155.15 relative (bound 2⁻¹⁵⁰).

Tests: `tests/mathx.tcyr`'s `cyrius_b10a_exp_ux`, `cyrius_b10a_expm1_ux` and `cyrius_b10a_exp10_ux` (40, 29 and 27 MPFR
rows as bit patterns, each through the function, the accurate path and the fast path, the rows whose fast test fails
counted: −2⁻⁵⁴ for e^x (2⁻¹⁰⁹ from a midpoint), −2⁻⁵³ for e^x − 1, the tie 10²³, and arguments found by the probe; the
specials; 4,000 seeded arguments each against the accurate path and the binary64 function).

**Cost** (`docs/benchmarks-rust-v-cyrius.md`'s B10a section): the first tier 54 ns against `_km_cr_exp`'s 46, the cores
unscaled 84 ns, the double-double reduction 158–165 ns, the integer one 614 ns, the accurate path 1.86–2.17 µs.

Summary, every target: unchanged from §27.

## 29. M5a: numerics and reaction_dynamics (2026-11-12)

`src/numerics.cyr` transcribes hisab 1.4.0's `rk4_trajectory`, `dopri45`, `gaussian_elimination` and `euler_maruyama`
(ADR 0003's M5a amendment) and `src/reaction_dynamics.cyr` ports the eight `simulate_*` on them. The overflow audit is
paused after B10a (the user's decision of 2026-11-12), so M5a is ported at §5's classes without its rework. Two new
golden modules (`scripts/oracle/src/m_numerics.rs`, `m_reaction_dynamics.rs`, the test systems of `systems.rs`):

| Function | Class | Rows | Ok | Err | Floats | ulp |
|---|---|---|---|---|---|---|
| `num::Pcg32::next_u32` | A | 22 | 22 | — | (2,960 u32) | equal |
| `num::Pcg32::next_normal` | C, bound 0 | 22 | 22 | — | 2,960 | 0 (3 rows against the corrected oracle) |
| `num::rk4_trajectory` | B | 48 | 47 | 1 (ZeroSteps) | 6,327 | 0 |
| `num::dopri45` | C, bound 0 | 40 | 32 | 8 | 4,330 | 0 |
| `num::gaussian_elimination` | B | 96 | 83 | 13 | 3,958 | 0 |
| `num::euler_maruyama` | C, bound 0 | 15 | 14 | 1 | 3,205 | 0 |
| `reaction_dynamics::simulate_first_order` | B | 151 | 110 | 41 | 36,916 | 0 |
| `reaction_dynamics::simulate_second_order` | B | 108 | 67 | 41 | 16,236 | 0 |
| `reaction_dynamics::simulate_consecutive` | B | 121 | 78 | 43 | 29,372 | 0 |
| `reaction_dynamics::simulate_reversible` | B | 136 | 85 | 51 | 22,473 | 0 |
| `reaction_dynamics::simulate_michaelis_menten` | B | 120 | 77 | 43 | 22,164 | 0 |
| `reaction_dynamics::simulate_adaptive` | C, bound 0 | 90 | 61 | 29 | 13,955 | 0 (1 row against the corrected oracle) |
| `reaction_dynamics::simulate_stiff` | B | 156 | 121 | 35 | 550 | 0 |
| `reaction_dynamics::simulate_stochastic` | C, bound 0 | 72 | 61 | 11 | 28,847 | 0 |

Over the two modules 1,197 rows: 880 Ok (72,658 trajectory points, 191,293 floats), 317 Err (`validate.py` §26's count).

- **Bit equality.** Every float of every row is the oracle's (or the corrected oracle's): the transcriptions keep
  hisab's operation order (the Neumaier-compensated RK4 sum with both branches, the tableau as Rust's const quotients,
  `t += h`, the strictly-larger pivot rule), the scratch vectors are zeroed once and reused, and the only transcendentals
  (dopri45's err^(−0.2), Box–Muller's ln and cos) are correctly rounded. No row needs class D, and no tolerance is used:
  class B rows and class C rows at bound 0 alike measure 0 ulp.
- **The corrected oracle** (ADR 0006). glibc misrounds 2 of the golden pow calls that change a result (in the
  1,766-point Brusselator run at tol 10⁻¹², which moves every later step), and 4 cos and 1 log in three
  `next_normal` rows: `tests/golden/reaction_dynamics.cr.tsv` (1 row) and `numerics.cr.tsv` (3 rows), against which the
  port is exact. Other misrounded calls do not change their row's outputs (1 `next_normal`, 2 `euler_maruyama` rows).
- **PCG32.** hisab 3.4.1's `pcg32_new` / `pcg32_next` equal 1.4.0's `Pcg32::new(seed, 1).next_u32()` on all 22 rows
  (seeds 0 … u64::MAX, 2,000 draws on one), so the port calls hisab for the generator.
- **The paths** (`validate.py` §26): `simulate_stiff`'s Newton exits recomputed — 101 rows converged, 19 accepted at the
  10⁻⁶ floor, 19 not converged, 1 singular, 1 non-finite, 1 empty system; `dopri45`'s 100 000-step limit reached;
  STIFF_NEWTON_RTOL halved / doubled changes 30 / 15 rows, STIFF_ACCEPT_RTOL 2 / 2, STIFF_MAX_NEWTON ∓ 1 22 / 21;
  MAX_STEPS pinned by the rows at 10⁷ (Ok) and 10⁷ + 1 (Err).

`tests/numerics.tcyr` replays `numerics` (`tests/parity.tcyr` skips it: "replayed by another harness") and prints
`=== numerics golden rows: 240 ok, 0 failed, 0 measured, 0 pending, 3 accepted (ADR 6: 3) ===`.

Summary, every target (19 modules; numerics apart): **339,944 ok, 0 failed, 0 measured, 0 pending, 46,407 accepted (ADR
6: 810), 0 glibc-matching** — §27's 338,991 ok plus 953, and one more accepted under ADR 6 (the `simulate_adaptive` row).

## 30. M5b: network, fitting and sensitivity (2026-11-12)

`src/numerics.cyr` gains hisab 1.4.0's `least_squares_poly` (with `qr_decompose`), `matrix_rank` on `svd`'s one-sided
Jacobi and `CsrMatrix::from_dense` (ADR 0003's M5b amendment); `src/network.cyr`, `src/fitting.cyr` and
`src/sensitivity.cyr` port the three modules on them, the four gradients as ADR 0002 #2's validated closed forms and
`compute_gradient` on hisab 3.4.1's tape. Ported at §5's classes without the paused audit's rework. Three new golden
modules (`scripts/oracle/src/m_network.rs`, `m_fitting.rs`, `m_sensitivity.rs`):

| Function | Class | Rows | Ok | Err | Floats | ulp |
|---|---|---|---|---|---|---|
| `network::stoichiometric_matrix` | A | 210 | 189 | 21 | 6,589 | equal |
| `network::sparse_stoichiometric_matrix` | A | 210 | 189 | 21 | 2,270 | equal |
| `network::reaction_network_rank` | A | 563 | 396 | 167 (the oracle's NoConvergence among them) | — | equal |
| `network::conservation_law_count` | A | 100 | 100 | — | — | equal |
| `network::rate_from_stoichiometry` | B | 213 | 171 | 42 | 516 | 0 |
| `fitting::fit_arrhenius` | C, bound 0 | 174 | 119 | 55 | 238 | 0 |
| `fitting::fit_polynomial` | B | 176 | 144 | 32 | 569 | 0 |
| `fitting::fit_beer_lambert` | B | 50 | 38 | 12 | 38 | 0 |
| `fitting::PolynomialFit::evaluate` | B | 168 | 168 | — | 168 | 0 |
| `fitting::PolynomialFit::degree` | A | 10 | 10 | — | — | equal |
| `sensitivity::equilibrium_constant_gradient` | D | 213 | 137 | 76 (ADR 0002 #2) | 274 compared | 0 |
| `sensitivity::arrhenius_gradient` | D | 228 | 163 | 65 (#2) | 489 | 0 |
| `sensitivity::nernst_gradient` | D | 210 | 144 | 66 (#2) | 432 | 0 |
| `sensitivity::gibbs_temperature_sensitivity` | D | 119 | 99 | 20 (#2) | 99 | 0 |
| `sensitivity::compute_gradient` | D | 124 | 124 | — | 324 | ≤ 40 (relative ≤ 10⁻¹²) |

(The sensitivity Ok and Err columns are the port's: the oracle's output is always a vector, and its 227 noted rows are
the port's Err.) Over the three modules 2,768 rows: 2,418 Ok and 350 Err as the oracle gives them (`validate.py` §27's
count).

- **Bit equality.** Every float of every row but `compute_gradient`'s is the oracle's: the transcriptions keep hisab's
  operation order (the `.sum()`s from −0.0, the Jacobi sums from +0.0 in one pass, the QR's projections and norms, the
  CSR's |v| > 10⁻¹²), and the only transcendentals (fit_arrhenius' ln and exp, the gradients' exp and ln) are correctly
  rounded. glibc 2.44 rounds every primitive call of these rows correctly, so no row needs an ADR 0006 correction and the
  corrected oracle is the oracle. The four gradients' Ok rows are class D (ADR 0002 #2) and measure 0 ulp.
- **The rank.** hisab 1.4.0's Jacobi does not converge on 159 of the rank rows' finite matrices (the module rows' 167 Err
  include the empty matrices and non-finite ones), among them Chapman's ozone cycle, Robertson's kinetics and the H₂ +
  Br₂ chain: its test 10⁻²⁴·√(a_pp·a_qq) is below a rotated dot product's rounding. The port reproduces each Err
  (class A). hisab 3.4.1's `svd_compute_checked` would disagree on 191 rows (ADR 0003's M5b amendment).
- **compute_gradient.** hisab 3.4.1's tape against 1.4.0's on 20 test functions (scripts/oracle/README.md): 273 of 324
  floats equal, 46 one ulp, 3 two ulp, 2 above 16 (40 at most) — its compensated sweep and stdlib exp / ln / sin / cos
  / pow against Rust's plain sweep and glibc — all within 10⁻¹² relative.
- **ADR 0002 #2.** 227 rows noted with the port's Err (170 where the oracle's output is not finite, 57 where it is finite
  at an input the port's validation refuses), each required by the harness and checked by `validate.py` §27 against the
  validation rule; every unnoted row's oracle output is finite.
- **The pinning** (`validate.py` §27): the rank's 10⁻¹⁰ one ulp down changes 8 rows, the CSR's 10⁻¹² one ulp down 4, the
  QR's 10⁻¹² halved 4 and doubled 6.

Summary, every target (22 modules; numerics apart): **342,485 ok, 0 failed, 0 measured, 0 pending, 46,634 accepted
(ADR 6: 810), 0 glibc-matching** — §29's 339,944 ok plus 2,541, and 227 more accepted under ADR 2 (#2).

## 31. M7: release 2.0.0 (2026-11-13)

No golden row changes: M7 adds no function and no row. The corpus is §30's on every target (22 modules; numerics apart):
**342,485 ok, 0 failed, 0 measured, 0 pending, 46,634 accepted (ADR 6: 810), 0 glibc-matching**, identical on x86_64
ELF, x86_64 PE and aarch64.

- **The Rust tests** ([`rust-parity.md`](rust-parity.md), `scripts/rust_test_ledger.py --check`): 688 (662 unit, 24
  integration, 2 doc), 652 ported (25 adapted to an ADR 0002 change or the flat API), 0 folded into golden rows, 1 n/a
  (molecule's serde round-trip), 35 deferred with the §2.2 modules. The last 18 (16 integration tests and the 2 doc
  tests) are `tests/integration.tcyr`'s, which includes the bundle `dist/kimiya.cyr`; it passes on every target.
- **The whole surface** (`scripts/surface_parity.py`): every public item of every file under `rust-old/src`, and every
  `pub` line before `#[cfg(test)]` one of them — 519 items, 429 ported (417 by their Cyrius name, 12 in another form:
  the 8 statics as generated columns read through handles, the oxidation-states slice as a count and an accessor, the
  `Result` alias and the two type aliases as the value-form Result and flat records), 2 renamed by
  ADR 0002 #6 (`KM_GEOMETRY_T_SHAPED`, `functional_group_is_hydrogen_bond_donor`, each checked to exist), 39 n/a (lib.rs's
  21 module declarations and 18 prelude re-exports, each re-export checked to name a public item of its module) and 49
  deferred (bridge's 7 items, soorat's 37, logging's 1, and their 4 module declarations). The 124 derived trait impls
  on 28 types: KimiyaError's thiserror `Error` is `km_error_name` / `km_error_message`, the other 81 live ones n/a
  (Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize), soorat's 42 deferred. The in-scope modules' count
  stays 431/431.

## 32. 2.0.3: two atomic weights, ADR 0002 #41 (2026-12-18)

`element::ELEMENTS`' helium and beryllium are the CIAAW's abridged 4.0026 and 9.0122, where Rust has 4.003 and 9.012. The
rows, their inputs and the oracle's outputs are unchanged; 105 notes are new or changed:

| Function | Rows | Note | Before |
|---|---|---|---|
| `element::lookup_by_number`, `lookup_by_symbol` | 2, 2 | #41 | ok |
| `Molecule::molecular_weight` | 40 | #41 | ok |
| `stoichiometry::percent_composition` | 51 | #24 | 13 ok, 38 accepted with another value |
| `stoichiometry::empirical_formula` | 8 | #26 | ok |
| `spectroscopy::isotope_pattern` | 2 | #23 | ok |

Summary (22 modules; numerics apart): **342,418 ok, 0 failed, 0 measured, 0 pending, 46,701 accepted (ADR 6: 810), 0
glibc-matching**, identical on x86_64 ELF, x86_64 PE and aarch64: §31's, with 67 rows moved from ok to accepted.

## 33. 2.1.0: weights, the Coulomb constant and formation rows, ADR 0002 #41 … #43 (2026-12-24)

**The toolchain** (cyrius 6.7.18 → 6.7.24, hisab 3.4.1 → 3.6.0) moves nothing but `sensitivity::compute_gradient`: before
the data changed, every other row gave the same bits and the summary was §32's. Its class D stands: of the 324 floats 275
equal the oracle's (§30: 273), 44 are one ulp off (46), 3 two ulp and 2 above 16 (40 at most), as hisab's tape now calls
ganita's correctly rounded functions.

**The data.** The rows, their inputs and the oracle's outputs are unchanged; 9,653 notes are new, changed or gone:

| Function | Note | New | Changed | Gone |
|---|---|---|---|---|
| `element::lookup_by_number`, `lookup_by_symbol` | #41 | 33, 33 | 2, 2 | — |
| `Molecule::molecular_weight` | #41 | 279 | 40 | — |
| `stoichiometry::percent_composition` | #24 | 156 | 403 | 11 |
| `stoichiometry::empirical_formula` | #26 | 197 | — | 11 |
| `spectroscopy::isotope_pattern` | #23 | 65 | 112 | — |
| `potential::COULOMB_CONSTANT` | #42 | 1 | — | — |
| `potential::coulomb` | #42, #32 | 1,453 | 726 | — |
| `potential::coulomb_force` | #42, #32 | 713 | 675 | — |
| `inorganic::born_lande_lattice_energy` | #42, #32 | 3,182 | 172 | — |
| `thermochem::THERMOCHEM_DATA`, `lookup_thermochem` | #43 | 35, 44 | — | — |
| `thermochem::reaction_enthalpy` | #43, #33 | 374 | 66 | — |
| `thermochem::reaction_gibbs_energy` | #43, #33 | 381 | 65 | — |
| `thermochem::reaction_entropy` | #43, #33 | 404 | 18 | — |

(Where two numbers are given, the new notes are the first's and the changed ones the second's. The rows that lost their
note differed from the oracle on 2.0.3's weights only.) khanij's issues had counted the same rows with replicas before
the generator was changed: 1,344 for the weights, 6,922 for the constant and 1,387 for the formation rows.

Summary (22 modules; numerics apart): **335,090 ok, 0 failed, 0 measured, 0 pending, 54,029 accepted (ADR 6: 810), 0
glibc-matching**, identical on x86_64 ELF, x86_64 PE and aarch64: §32's, with 7,328 rows moved from ok to accepted.

## How to reproduce

```sh
cargo run --release --locked --manifest-path scripts/oracle/Cargo.toml -- --check
python3 -I scripts/oracle/validate.py .                  # the corpus, and the ADR 0006 corrections (§9)
python3 -I scripts/oracle/validate.py . --write-corrections   # regenerate tests/golden/<module>.cr.tsv
python3 -I scripts/oracle/validate.py . --sensitivity   # S of the class-C functions: conditioning (§5–§8, §10)
python3 -I scripts/oracle/cr_verify.py                  # the correctly rounded primitives against MPFR, every target
python3 -I scripts/oracle/mathx_tables.py --check       # the generated tables and their proofs (2^(1/6)'s bound included)
python3 -I scripts/oracle/isotope_sources.py . DIR      # ADR 0002 #23's isotope records against fresh downloads in DIR
python3 -I scripts/oracle/weight_sources.py . DIR       # ADR 0002 #41's atomic weights against fresh downloads in DIR
python3 -I -B scripts/surface_parity.py .               # the whole Rust surface against src/ (§31)
python3 -I -B scripts/rust_test_ledger.py . --check     # every Rust test ported or recorded (§31)
cyrius test tests/parity.tcyr                  # x86_64 ELF
cyrius test tests/numerics.tcyr                # the numerics module (M5a)
cyrius test tests/integration.tcyr             # the integration and doc tests, on the bundle (M7)
cyrius test --win tests/parity.tcyr            # x86_64 PE, needs wine
cyrius test --aarch64 tests/parity.tcyr        # aarch64, needs qemu-aarch64
```
