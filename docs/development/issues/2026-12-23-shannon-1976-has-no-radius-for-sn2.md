# The Sn²⁺ radius (122 pm, CN 8) is attributed to Shannon (1976), who gives none and withdraws the one of 1969

**Status:** 🟡 **OPEN** — a decision about one table row (not blocking). The wrong citation was repaired in 2.1.0.
**2026-12-24:** step 1 is done in 2.1.0: `src/inorganic_data.cyr` and `src/inorganic.cyr` say that Shannon (1976) has no
radius of Sn²⁺, and that 122 pm is Rust 1.2.0's and without a source; the corpus did not change for it. Step 2 waits for
kimiya's maintainer: removing the row is breaking (roadmap, 3.0), and nothing in cyrius 6.7.24 bears on it.
**Filed:** 2026-12-23, from khanij's audit of its bridge to kimiya (`khanij/docs/development/roadmap.md` §4, L5;
`khanij/src/chemistry.cyr`, `khanij_ionic_radius`, which refuses this row).
**Placement:** the last row of the ionic radii (handle 30, "row 29" in the notes): `src/inorganic_data.cyr:223-224` and
`:228` (the text), `:334`, `:369`, `:404` (the cells); `src/inorganic.cyr:6`, `:280` and `:329`, whose comments call
every row Shannon's. `scripts/oracle/validate.py:2520` requires the sentence of `:228`.
**Severity:** **Low to medium**. One row of 30; the author it is credited to says that this ion has no meaningful
radius.
**Affects:** kimiya 1.2.0 to 2.0.3.

## Summary

The table is headed "Common Shannon (1976) effective ionic radii in pm", and says twice that its last row is his: "All
entries are 6-coordinate except Sn²⁺, which Shannon lists only for coordination number 8" (`:223-224`) and "Shannon
(1976) lists Sn²⁺ only at CN 8." (`:228`). The paper says the opposite (R. D. Shannon, *Acta Cryst.* A32, 751–767,
1976, doi:10.1107/S0567739476001551; read in a scan of the journal's pages):

- Table 1 (p. 753) goes from Sm³⁺ to Sn⁴⁺ (CN 4 to 8) to Sr²⁺. It has no Sn²⁺ at any coordination.
- p. 758: "The nature of Sn²⁺, NH₄⁺, and H⁻ made it impossible to define their ionic radii. The coordination of Sn²⁺ by
  oxygen or fluorine is always extremely irregular,* leading to average distances which depend on the degree of
  distortion. Since this distortion varies widely from one compound to another, it is not meaningful to define an ionic
  radius."
- The footnote there: "Although cell dimensions of Sn₂M₂O₇ pyrochlores were used in SP 69 to derive r(ⱽᴵᴵᴵSn²⁺),
  Stewart, Knop, Meads & Parker (1973) and Birchall & Sleight (1975) recently found that the pyrochlore *A* site in
  Sn₂Ta₂O₇ is not fully occupied. Thus, even this example of apparently regular Sn²⁺ polyhedra is not valid."

"SP 69" is Shannon & Prewitt, *Acta Cryst.* B25, 925–946 (1969), doi:10.1107/S0567740869003220. So a radius of Sn²⁺ at
CN 8 existed in 1969, and Shannon withdrew it in 1976. That its number is kimiya's 122 pm is likely but **not
confirmed**: the 1969 paper could not be opened.

**How it got here.** 1.0.0 to 1.1.1 had Sn²⁺ at CN 6 with 93.0 pm. 1.2.0 changed it to CN 8 and 122.0 and added the two
sentences (CHANGELOG [1.2.0]: "Sn²⁺ radius → Shannon CN 8 (122 pm)").

**The other 29 rows are right.** Each equals the effective radius of Shannon's printed Table 1, at CN 6, with the
high-spin lines for Fe²⁺, Fe³⁺, Mn²⁺ and Co²⁺. The digitised Shannon tables of pymatgen, mendeleev and pyrolite confirm
all 29, and have tin only as Sn⁴⁺.

## Suggested fix

**1. Now: correct both sentences.** No number moves and no golden row does. `src/inorganic_data.cyr` is generated and
`rust-old/` is frozen, so both corrections go into `scripts/oracle/src/t_inorganic.rs` (`:281` copies the table's
comment, `:282-289` the row's note), as `WEIGHTS_41` is in `t_element.rs`; `validate.py:2520` then requires the
corrected note. The generator writes a note as one line under "from the Rust literal", so a longer one needs wrapping
and a word that it is not Rust's. The comments at `src/inorganic.cyr:6`, `:280` and `:329` are written by hand and need
the exception too. The note, for example:

> Sn²⁺ (CN 8) is not in Shannon (1976), who writes that "it is not meaningful to define an ionic radius" for it (p. 758)
> and withdraws the value that Shannon & Prewitt (1969) had derived from Sn₂M₂O₇ pyrochlores. 122 pm is kept from Rust
> 1.2.0.

`_t_lookup_sn2_is_shannon_cn8` keeps its name, since `scripts/rust_test_ledger.py` matches it to the Rust test by that.

**2. Then the row itself, kimiya's decision.**
- **Remove it** (khanij's preference). The table is then what its heading says: 29 radii that are all in Shannon's
  Table 1, all at CN 6. It is the last row, so handles 1 to 29 keep their meaning. Three golden rows move, all in
  `tests/golden/inorganic.tsv` (6817, 6847, 13890), by a new ADR 0002 row. `KM_IONIC_RADII_COUNT` becomes 29 and
  `lookup_ionic_radius("Sn", 2)` gives 0, which is breaking in the strict sense, so it may belong under the roadmap's
  3.0. The only Cyrius library found here that calls the lookup is khanij, which refuses the row already. What follows:
  the comments at `src/inorganic.cyr:6` (30 rows) and `:320` (CN 8 for Sn²⁺); the tests at
  `tests/inorganic.tcyr:370-393` and `tests/kimiya.tcyr:135`, and the bench at `tests/kimiya.bcyr:592`; the generator,
  `validate.py:2514-2520` and `probe_tables.py:417-419`, which all hold the table to Rust's 30 rows; the notes of the
  three rows and their reading (`m_inorganic.rs`, `tests/parity.tcyr`); and `ADAPTED` in `rust_test_ledger.py`.
- **Keep it** under the corrected note. Until somebody has read the 1969 table, it is then a number without a source,
  which CLAUDE.md excludes ("always cite sources").
- **Replace it** by a radius that has a source: "On the effective ionic radii for the tin(II) cation", *J. Phys. Chem.
  Solids* 171, 110992 (2022), doi:10.1016/j.jpcs.2022.110992, gives 1.02 Å at CN 6 and 1.17 Å at CN 8, "compatible with
  the Shannon radii system", from Sn²⁺–F⁻ bonds (only its abstract was read; the paper is open access). It is not
  Shannon's, so it needs an attribution of its own that a program can read. khanij tells this row from Shannon's by its
  coordination of 8 alone, so a row at CN 6 would leave khanij under Shannon's name.

## Measure / close

- Step 1: neither "lists Sn²⁺ only" nor "which Shannon lists only for" is found in `src/`, `scripts/` or `dist/`.
  `validate.py` passes with the new note required, as do the generator's `--check` and `cyrius distlib --check`. The
  corpus is unchanged (342,418 ok, 0 failed, 46,701 accepted).
- Step 2, on removal: exactly those three rows are newly accepted, and handles 1 to 29 give the same four fields as in
  2.0.3. If the row is kept or replaced: its note cites a paper in which somebody has read the number.
