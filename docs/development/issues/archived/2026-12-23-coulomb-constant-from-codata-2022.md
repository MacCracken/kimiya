# Request: the Coulomb constant from CODATA 2022

**Status:** ✅ **RESOLVED in 2.1.0** (2026-12-24): `KM_COULOMB_CONSTANT` is 8987551786.2 (`0x4200BD994151999A`), k_e alone
(ADR 0002 #42). NaCl's lattice energy has the bits of the second value below (`tests/inorganic.tcyr`), αħc/e² is within
0.05 of the constant (`tests/potential.tcyr`), and exactly the 6,922 results counted below moved. The other measured
constants stay a demand-gated roadmap item, which now names them all.
**Was:** 🟡 OPEN — request (not blocking).
**Filed:** 2026-12-23, from khanij's bridge to kimiya (`khanij/docs/development/roadmap.md` §4, L5;
`khanij/src/chemistry.cyr`, `_KHANIJ_COULOMB_MOLAR`, where khanij has a constant of its own for now).
**Placement:** `src/constants.cyr:60-62` (`KM_COULOMB_CONSTANT`), read by `src/inorganic.cyr:166`, `:195`
(`born_lande_lattice_energy`) and `src/potential.cyr:407`, `:424` (`coulomb`, `coulomb_force`).
**Severity:** **Low**. The value is right for the year that it names; the change is 6.8e-10 relative.
**Affects:** kimiya 2.0.3.

khanij is a demand for the roadmap's demand-gated item "An optional CODATA 2022 update for the measured constants (mₚ,
mₙ, u, R∞)" (`docs/development/roadmap.md:124`), which does not name k_e.

## Summary

`KM_COULOMB_CONSTANT` is 8987551792.3, "CODATA 2018". Neither CODATA nor NIST lists a Coulomb constant, so it is
derived: k_e = 1/(4πε₀) = αħc/e², where h, c and e are exact and α is the fine-structure constant.

| | ε₀, F/m | k_e, N·m²/C² |
|---|---|---|
| CODATA 2018 | 8.8541878128(13)e-12 | 8987551792.3(1.4) |
| CODATA 2022 | 8.8541878188(14)e-12 | **8987551786.2(1.4)** |

(<https://physics.nist.gov/cuu/Constants/ArchiveASCII/allascii_2018.txt>,
<https://physics.nist.gov/cuu/Constants/Table/allascii.txt>. The quickest check is NIST's "atomic unit of permittivity",
which is 4πε₀: 1.112 650 056 20(17)e-10 F/m in 2022, whose reciprocal is 8987551786.19.)

- **The change is more than the uncertainty.** α moved by 4.5 of its 2018 standard uncertainties, by CODATA's own
  comparison (Mohr, Newell, Taylor & Tiesinga, *Rev. Mod. Phys.* 97, 025002, read as arXiv:2409.03787), and k_e with
  it.
- **One decimal is what can be justified.** ε₀, μ₀, α⁻¹, Z₀ and a₀ (with R∞: α = 4πR∞a₀), each as printed for 2022, give
  8987551786.17 to .18. α as printed gives .13, within its last digit.

`born_lande_lattice_energy(1.74756, 1, 1, 0.000000000282, 8.0)`, NaCl:

| k_e | J/mol |
|---|---|
| 2.0.3 | -753362.7387120815 (`0xC126FDA57A38784E`) |
| 8987551786.2 | -753362.738200762 (`0xC126FDA579F57345`) |

That is 5.1e-4 J/mol. It is far below the model's own error, but 4.4 million ulp, where the function's own roundings
cost a few at most. khanij allows a result an error of 16 · (1 ulp + what the inputs carry), against current sources,
so it works out the lattice energy itself. tanmatra already has CODATA 2022's (`TM_COULOMB_K_SI = 8987551786.2`,
`tanmatra/src/constants.cyr:136`), so a program with both libraries computes with two.

## Suggested fix

`KM_COULOMB_CONSTANT = 8987551786.2`, for example with the comment "Coulomb constant k_e = 1/(4πε₀) (N·m²/C²),
8.987 551 7862(14) × 10⁹, from CODATA 2022's ε₀ = 8.854 187 8188(14) × 10⁻¹² F/m".

- **One decimal, not more.** The uncertainty is 1.4. This value also keeps the corpus's 125 exact midpoints of
  `coulomb` and `coulomb_force`, which 8987551786.18 and 8987551786.1708 would both lose. Another 61 rows of `coulomb`
  are ties on the subnormal grid only for Rust's k_e, which is inside their r, and any new value loses those.
- **How it lands:** by a new ADR 0002 row, as 2.0.3's atomic weights did (#41).
  - `src/constants.cyr` is generated, so `scripts/oracle/src/t_constants.rs` needs a way to give the port another value
    and comment, as `t_element.rs` has with `WEIGHTS_41`. The comment at `src/potential.cyr:18` ("CODATA 2018") is
    written by hand, and so is "(Rust's bits)" at `src/inorganic.cyr:136`, which stops being true.
  - `audit.rs`'s `port_coulomb`, `port_coulomb_force` and `port_born_lande` take the port's value, while the `kc` that
    builds its inputs stays Rust's. Its `coul` and `lande` would write #32's reason on every row that differs, so the
    rows that are "ok" today need a note of their own. Both checkers know these rows' notes only as #32's and have to
    learn the new one: `validate.py:4656-4676` (number and words from `B3_HOW`, `:4458-4460`), and `tests/parity.tcyr`
    at `:1611`, `:2037`, `:2043` and in its lists of accepted numbers (`:3153-3155`, `:3174-3175`).
  - `validate.py:278` and `probe_tables.py:92-102` compare the constant with the oracle's and need the exception.
    `validate.py` also takes the port's k_e from the golden row, at `:4531`, `:4532`, `:4563` and `:4765`, and its
    check that no `born_lande_lattice_energy` row in the normal range is noted (`:4689`) no longer holds. (On a copy
    with the new constant, the notes rewritten under #32's number and only `:278` repaired, it reports 15,443
    failures.)
  - The constant's own row needs a note in `m_constants.rs` and a mapping at `tests/parity.tcyr:98`.
- **What moves,** counted with a replica of the three functions that gives every recorded result of 2.0.3, and on a
  changed copy:

  | Function | File | Rows | Results that move |
  |---|---|---|---|
  | `potential::COULOMB_CONSTANT` | `constants.tsv` | 1 | 1 |
  | `coulomb` | `potential.tsv` | 2,369 | 2,179 |
  | `coulomb_force` | `potential.tsv` | 2,369 | 1,388 |
  | `born_lande_lattice_energy` | `inorganic.tsv` | 3,623 | 3,354 |

  5,349 of these 6,922 are plain "ok" today; the others have a note of #32. Seven assertions pin bits that move:
  `tests/potential.tcyr:638`, `:642`, `:645`, `:647` and `tests/inorganic.tcyr:608`, `:610`, `:618`. No sibling here
  calls any of the three today (khanij 2.0.0 calls the last one, 2.0.1 does not).
- **k_e alone, or the whole set?** kimiya's choice. k_e alone is all that khanij needs. The whole set would make the
  table one adjustment:

  | Constant | CODATA 2018 (today) | CODATA 2022 |
  |---|---|---|
  | `KM_AMU_MEV` | 931.49410242 | 931.49410372 |
  | `KM_PROTON_MASS_U` | 1.007276466621 | 1.0072764665789 |
  | `KM_NEUTRON_MASS_U` | 1.00866491595 | 1.00866491606 |
  | `KM_RYDBERG` | 10973731.56816 | 10973731.568157 |
  | `KM_RYDBERG_EV` | 13.605693122994 | 13.60569312299 |
  | `_KM_ELECTRON_PROTON_MASS_RATIO` | 0.000544617021487 | 0.0005446170214889 |
  | `_KM_RYDBERG_HYDROGEN`, a literal computed from two of them | 10967758.340280328 | 10967758.340277309 |

  Of the measured ones only u in MeV moved by more than its 2018 uncertainty (4.6 of them). They would move about
  18,300 more rows, 13,689 of them (`bohr_energy_level`, `bohr_transition_energy`) for a change of 2.9e-13 in R∞hc in
  eV. `KM_HYDROGEN_ATOM_MASS_U` is AME2020's and stays. Unless the whole set is taken, the roadmap's item should also
  name R∞hc in eV and mₑ/mₚ, and k_e as long as it waits.

`KM_GAS_CONSTANT` is a different question, of an exact value kept to ten figures, and ushma has raised it
(`2026-11-11-notes-from-ushma.md` §2).

## Measure / close

- `KM_COULOMB_CONSTANT` has the bits `0x4200BD994151999A`, and NaCl's lattice energy is the second value above.
- A test that does not go through ε₀: αħc/e² with CODATA 2022's α⁻¹ = 137.035999177 is within 0.05 of the constant.
  2018's value misses that by 6.
- `tests/parity.tcyr` reports 0 failed; `validate.py`, `probe_tables.py` and the generator's `--check` pass; no input
  and no oracle value of the corpus has changed. (The generator was not run for this note.)

khanij's constant today is N_A·e²·k_e with the unrounded k_e = 1/(4πε₀) = 8987551786.1708, which is 0.02 of the
uncertainty away. khanij moves its own reference to the rounded value before it takes kimiya's. If kimiya keeps 2018's,
khanij keeps its constant, and nothing breaks.
