# 001 — The vendored correctly rounded set is a contract

kimiya's correctly rounded primitives (ADR 0006, `src/mathx.cyr` and its generated tables `src/mathx_data.cyr`) are
copied into other libraries, by name, from kimiya's git tags. Their names start with `_km_`, which CLAUDE.md calls
private, but those copies make the subset below a public contract. Each vendor's script takes the call closure of its
roots from `git show <tag>:src/mathx.cyr` and `src/mathx_data.cyr`, renames the prefix (`_km_` → `_bhv_km_`, `_KM_` →
`_BHV_KM_`, and so on), and the vendor's own code calls the copies and reads the tables.

A rename, a changed signature, a changed `out` layout, a weaker error bound or a changed table form therefore breaks
those copies. A rename stops the vendor's next re-vendor ("the tag has no …"). A changed table form or layout breaks the
vendor's own reads of the tables. A changed bound or layout of an internal silently invalidates what the vendor
computes from it: bhava's binary32 tie-break (`src/crf32.cyr`) rests on a triple-double at `out` within 2^-135.

## The rule

- A change to anything this page lists — a name, a signature, an `out` layout, an error bound, a table's name, form or
  byte layout — is a versioned change. It ships in a tagged kimiya release whose CHANGELOG entry says what changed and
  what a vendor must do (2.0.2's migration note is the model), and the vendors below are told when it is tagged. Since
  the names are private, a patch release may carry it; what makes it safe is the note and the announcement.
- This page and the consumer list in [`state.md`](../development/state.md) are updated in the same release.
- `tests/mathx.tcyr`'s `cyrius_202_vendored_surface` group calls every name below and checks the internals' values and
  layouts against MPFR, so a rename or a broken contract fails kimiya's own gate before a tag.
- A change that keeps a function correctly rounded keeps every non-NaN result: a correctly rounded value is unique.

## Who vendors it (2026-12-08)

All copy kimiya **2.0.1** (tag `2.0.1`, `9cb3936`) unless noted. "Own `&` reads" counts the vendor's own functions that
read a kimiya table with `&`; each must drop the `&` when it re-vendors 2.0.2 (the CHANGELOG's migration note). The
vendored functions' own reads come back from the tag already fixed.

| Library | Copies (roots; each public root with its `_fast` and `_acc` paths unless noted) | Script | Own `&` reads |
|---|---|---|---|
| bhava (port of 2.1.0, M0) | exp, ln, pow, sin, cos; `_km_exp_acc_core`, `_km_cr_pow2`, `_km_ln_acc_td`, `_km_pow_exact`, `_km_td_mul_d` | `scripts/vendor_crmath.py` | none |
| jantu 2.0.1 | exp, pow, sin, cos; `_km_cr_pow2`, `_km_exp_acc_core`, `_km_ln_acc_td`, `_km_pow_exact`, `_km_sc_acc_td`, `_km_sc_reduce_acc`, `_km_td_add`, `_km_td_mul_d`, `_km_two_prod`, `_km_two_sum` | `scripts/vendor_crmath.py` | 5: `_jnt_expf_fast`, `_jnt_log1pf_fast`, `_jnt_powf_fast`, `_jnt_sincosf_fast` (`src/crf32.cyr`), `_jnt_pmn_log1p_td` (`src/crmath.cyr`) |
| bodh 2.0.1 | atan2, exp, ln, pow; with pramana 2.0.1's `src/crmath_ext.cyr` and ushma 2.0.0's tanh threshold | `scripts/vendor_crmath.py` | 2: `_bdh_log1p_td`, `_bdh_expm1_td` |
| sharira 2.1.1 | acos, atan2, cos, exp, ln, pow, sin, sincos; `_km_acos_acc_td`, `_km_atan_acc_td`, `_km_cr_pow2`, `_km_exp_acc_core`, `_km_frexp`, `_km_ln_acc_td`, `_km_sc_acc_td`, `_km_sc_reduce_acc`, `_km_two_sum` | `scripts/vendor_crmath.py` | none |
| jivanu 2.0.2 | exp, expm1, ln, pow (no `_fast` / `_acc` roots) | `scripts/vendor_mathx.py` | 1: `_jvn_pmn_log1p_td` (`src/mathx.cyr`) |
| mastishk 2.0.1 | cos, exp, ln, pow | `scripts/vendor_crmath.py` | none |
| pramana 2.0.1 | atan2, cos, exp, expm1, ln, pow, sin (no `_fast` / `_acc` roots); `_km_cr_pow2`, `_km_exp_core`, `_km_fast_two_sum`, `_km_ln_core`, `_km_rn3`, `_km_two_prod`, `_km_two_sum` | `scripts/vendor_crmath.py` | 1: `_pmn_log1p_td` (`src/crmath_ext.cyr`, which sangha, bodh and ganita copy) |
| sangha 2.0.1 | pramana 2.0.1's copy (tag `2.0.1`, `4a3d02e`) | `scripts/vendor_crmath.py` | 1: `_sng_log1p_td` (pramana's `_pmn_log1p_td`) |
| soorat 2.0.1 | sin, cos, acos (`src/crmath.cyr`); exp, log10 (`src/crmath_ext.cyr`) | `scripts/vendor_crmath.py` | 1: `_sr_sc_kernel` (`src/batch.cyr`) |
| ganita (1.3.0 on) | exp, expm1, ln, log10, pow, sin, cos, sincos, atan2, acos, renamed `_gcr_` / `_GCR_`, with pramana 2.0.1's `src/crmath_ext.cyr`: the opt-in correctly rounded tier. The cyrius 6.7.24 stdlib carries ganita 1.5.1, with it (6.7.18's 1.2.15 was without) | `scripts/vendor_crmath.py` (its parser takes `const` items already) | none outside the copied code |

Copies that predate the tags and follow their own process: ushma 2.0.0 (kimiya commit `5b14c85`, with its own copy of
`mathx_tables.py`) and rasayan 2.0.1 through ushma; pravash 2.0.1 (ln and log10, its own table generator); bijli 2.0.1
(the unbounded-exponent and monomial helpers through `scripts/port/kimiya_closure.py`, from a kimiya checkout; no
tables). They read no `const` table of kimiya's, so 2.0.2's table form does not reach them until they re-derive.

## The public roots

Every function is pure: no global is written, no allocation, no abort. Each takes and returns binary64.

| Name | Signature | Result |
|---|---|---|
| `_km_cr_exp`, `_km_cr_expm1`, `_km_cr_ln`, `_km_cr_log10`, `_km_cr_sin`, `_km_cr_cos`, `_km_cr_acos` | `(x: f64): f64` | RN(f(x)), for every double x |
| `_km_cr_pow` | `(x: f64, y: f64): f64` | RN(x^y), C99 Annex F's special values |
| `_km_cr_atan2` | `(y: f64, x: f64): f64` | RN(atan2(y, x)), C99 Annex F's special values |
| `_km_cr_sincos` | `(x: f64): (f64, f64)` | (RN(sin x), RN(cos x)) |
| `_km_cr_<f>_fast` | the same arguments; returns `(f64, i64)` (sincos: `(f64, f64, i64)`) | (RN(f), 1), or (0, 0) when the fast path's rounding test fails |
| `_km_cr_<f>_acc` | the same arguments and result as `_km_cr_<f>` | the accurate path alone: RN(f) for every argument |

**NaN** (2.0.2). A NaN argument gives a quiet NaN. Each NaN branch returns `x + x`, or `x + y` for pow, atan2 and
`_km_cr_exp2_scaled`, which quiets a signaling NaN and keeps its sign and payload, as glibc does (IEEE 754-2019 §6.2).
pow tests for a signaling operand before its `pow(x, ±0) = 1` and `pow(+1, y) = 1` rules, so `pow(sNaN, ±0)` and
`pow(+1, sNaN)` are a quiet NaN as well. Where both operands of a two-argument function are NaN, which payload `x + y`
keeps is the target's rule (x86 the first operand, aarch64 the first signaling one). An invalid operation on non-NaN
arguments (ln of a negative, sin of ±∞, pow of a negative base with a non-integer exponent) gives the positive default
NaN `0x7FF8000000000000` on every target.

## The internals

Triple-double results are written to `out`, a caller buffer of f64s: `out[0]` is the leading word, and the words
decrease, `|out[1]| ≤ ulp(out[0])` and `|out[2]| ≤ ulp(out[1])` (each word after the first is a TwoSum's error term).
Every accurate kernel's relative error is **below 2^-135 by the operation count**, the floor vendors may rely on (exp
and ln: each triple-double step below 2^-153 of its operands, at most 40 steps, at most 1.3 bits of cancellation, the
tables to 2^-145 or better; sin, cos, atan and acos: tighter, per row below; `src/mathx.cyr`'s section comments give
the analyses). Measured against 400-bit MPFR they are 2^-150 to 2^-157. These bounds are the contract.

| Name | Signature | Contract |
|---|---|---|
| `_km_exp_acc_core` | `(y0: f64, y1: f64, y2: f64, out): i64` | e^(y0 + y1 + y2) = 2^E·(out[0] + out[1] + out[2]), E returned; the triple is 2^(j/512)·e^r with \|r\| ≤ ln 2/1024, so out[0] lies in [0.9993, 1.9987]; relative error below 2^-135 (measured 2^-155). `out`: 3 f64 |
| `_km_ln_acc_td` | `(x: f64, out)` | ln x for a positive finite x ≠ 1 at out[0..2]; relative error below 2^-135 (measured 2^-150). `out`: 3 f64 |
| `_km_td_mul_d` | `(a0: f64, a1: f64, a2: f64, d: f64): (f64, f64, f64)` | (a0 + a1 + a2)·d as a normalised triple-double, error below 2^-153·\|a·d\| |
| `_km_td_add` | `(a0, a1, a2, b0, b1, b2: f64): (f64, f64, f64)` | a + b as a normalised triple-double, error below 2^-155·max(\|a\|, \|b\|) |
| `_km_cr_pow2` | `(e): f64` | 2^e, exact, for −1022 ≤ e ≤ 1023 |
| `_km_pow_exact` | `(ax: f64, y: f64): (i64, f64)` | (1, RN(ax^y)) when ax^y is an exact double or an exact midpoint, else (0, ·); ax > 0 finite, 0 < \|y\| < 2^64 |
| `_km_two_sum` | `(a: f64, b: f64): (f64, f64)` | (s, e) with a + b = s + e exactly (Knuth) |
| `_km_fast_two_sum` | `(a: f64, b: f64): (f64, f64)` | the same for \|a\| ≥ \|b\| or a = 0 (Dekker) |
| `_km_two_prod` | `(a: f64, b: f64): (f64, f64)` | (p, e) with a·b = p + e exactly, for \|a\|, \|b\| < 2^996 and no underflow in e |
| `_km_rn3` | `(a: f64, b: f64, c: f64): f64` | RN(a + b + c), rounded once (Boldo–Melquiond), no underflow in the TwoSums |
| `_km_frexp` | `(b): (f64, i64)` | for the bits b of a positive finite nonzero double: (m, e), m in [1, 2), value m·2^e |
| `_km_exp_core` | `(xh: f64, xl: f64): (f64, f64, i64)` | (hi, lo, E): hi + lo = e^(xh + xl)/2^E within 2^-70, for \|xh\| < 1180, \|xl\| ≤ 2^-42 |
| `_km_ln_core` | `(ui, ebias): (f64, f64, f64)` | (hi, lo, err): \|hi + lo − ln x\| < err for the bits ui of a positive normal x (ebias −54 for a subnormal pre-scaled by 2^54) |
| `_km_sc_reduce_acc` | `(ax, out): i64` | for the bits ax of a = \|x\| ≥ 2^-27: k returned, r = a − k·π/2 as a triple-double at out[0..2] (Cody–Waite, then Payne–Hanek past 2^20), to 2^-139 relative. `out`: 3 f64 |
| `_km_sc_acc_td` | `(q, r0: f64, r1: f64, r2: f64, both, out)` | f_q(r) at out[0..2] (q = 0 sin r, 1 cos r, 2 −sin r, 3 −cos r) and, when both = 1, f_(q+1)(r) at out[3..5]; below 2^-146 relative for the exact r (2^-148 for \|r\| ≥ 2^-10), so with the reduction's 2^-139 the accurate sin and cos are below 2^-138 (measured 2^-156.7). `out`: 6 f64 |
| `_km_atan_acc_td` | `(n0, n1, n2, d0, d1, d2: f64, oct, out)` | offset ± atan(n/d) at out[0..2] for triple-doubles 0 < n ≤ d·(1 + 2^-50), n0 ≥ 2^-62·d0 (oct 0: θ; 1: π − θ; 2: π/2 − θ; 3: π/2 + θ); below 2^-149 relative (measured 2^-156.9). `out`: 3 f64 |
| `_km_acos_acc_td` | `(x: f64, out)` | acos x at out[0..2] for 2^-56 ≤ \|x\| < 1; below 2^-149 relative (measured 2^-156.9). `out`: 3 f64 |

## The tables

`src/mathx_data.cyr` is generated by `scripts/oracle/mathx_tables.py` from MPFR; never edit it. Its scalars are i64
globals holding binary64 bit patterns (`var _KM_CR_EXP_L1 = 0x…;`). Its ten tables are, since 2.0.2, **`const` string
literals**: each table's 64-bit words little-endian, every byte a `\xHH` escape, on one line ending in `#skip-lint`.

| Table | Bytes | Words | Content (index = word) |
|---|---|---|---|
| `_KM_CR_EXP_T` | 16,384 | 2,048 | 2^(j/512) as A + B + C + D at 4j |
| `_KM_CR_EXP_ACC` | 384 | 48 | 1/k! for k = 2 … 17, triple-doubles at 3(k − 2) |
| `_KM_CR_LN_T` | 16,384 | 2,048 | c_j, then −ln c_j as a triple-double, at 4j |
| `_KM_CR_LN_ACC` | 360 | 45 | (−1)^(k+1)/k for k = 2 … 16, triple-doubles |
| `_KM_CR_SC_T` | 12,928 | 1,616 | sin(i/256) then cos(i/256), each A + B + C + D, at 8i |
| `_KM_CR_TWOPI` | 352 | 44 | bits of 2/π, 32 per word in its low half |
| `_KM_CR_ATAN_T` | 6,168 | 771 | atan(j/256) as triple-doubles at 3j |
| `_KM_CR_ATAN_ACC` | 192 | 24 | (−1)^k/(2k + 1) for k = 1 … 8, triple-doubles |
| `_KM_CR_EXPUX_C` | 96 | 12 | bits of (512/ln 2)·2^-75, 32 per word in its low half |
| `_KM_CR_EXP10UX_C` | 96 | 12 | bits of (512·log₂ 10)·2^-75, the same way |

Word i of table T is `load64(T + 8·i)`. The name is the literal's address and has no storage, so:

- **No `&`.** cyrius 6.7.18 refuses it: "cannot take the address of const … a const has no storage". A read written for
  the 2.0.1 arrays (`load64(&T + off)`) therefore fails to compile instead of reading the wrong bytes.
- **Read-only and static.** Nothing writes the bytes, and they are valid before any top-level code runs.
- **One stored copy.** The compiler stores identical literals once, however many names point at them, and counts no
  string literal as static data (the `warning: large static data` advisory past 131,072 B). The renamed copies in kimiya
  and every vendor share one copy of the bytes, 53,354 B in all, as long as every copy comes from the same generator
  output. A vendor script must copy each `const` line byte for byte; renaming the name is fine, but changing the
  literal's text (a different escape case, a split) would make a second stored copy.
- **One line.** Cyrius has no string continuation, and a literal split across lines would contain the newlines. lint's
  `#skip-lint` (cyrlint 6.7.18: "Lines containing #skip-lint are exempt from all rules") exempts the line from its
  120-column limit; `cyrius fmt --check` and `cyrius distlib` keep it byte for byte.

Measured on cyrius 6.7.18, x86_64 ELF: a consumer of `dist/kimiya.cyr` holds 96,800 B of static data at 2.0.1 and
43,424 B at 2.0.2. Three renamed copies of `mathx_data.cyr` and `mathx.cyr` in one program held 186,240 B as arrays,
which printed the advisory, and hold 26,088 B as consts, with one 53,354 B copy of the bytes. Results are bit-identical
on x86_64 ELF, x86_64 PE and aarch64.
