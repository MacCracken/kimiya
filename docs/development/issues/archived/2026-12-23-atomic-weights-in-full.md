# Request: the standard atomic weights with all their digits, and a comment that describes the table

**Status:** ✅ **RESOLVED in 2.1.0** (2026-12-24), by way A with chlorine and argon kept, and B (ADR 0002 #41, extended).
The records are in `scripts/oracle/weights.tsv`; `scripts/oracle/weight_sources.py`, run on fresh downloads of the two
pages, finds no cell that differs from the standard value, or from what was decided for the intervals. 35 of the 70 cells
with a single value changed, and the 1,344 results that this note counted. CF₄'s base peak is 87.993612648 u
(`tests/spectroscopy.tcyr`), cryolite 209.941265212 (`tests/molecule.tcyr`). `probe_tables.py` reads the notes of #41 and
#23. The accessor for the uncertainty is a roadmap item (2.2.x).
**Was:** 🟡 OPEN — request (not blocking).
**Filed:** 2026-12-23, from khanij's bridge to kimiya (`khanij/docs/development/roadmap.md` §4, L5;
`khanij/docs/adr/004-bridges.md`).
**Placement:** `src/element_data.cyr:657-662` (`KM_ELEMENT_ATOMIC_MASS` and its comment); the comment of
`element_atomic_mass` at `src/element.cyr:111`.
**Severity:** **Low**. Every cell is within the uncertainty of the CIAAW's abridged value.
**Affects:** kimiya 2.0.3.

This asks to go beyond a decision, not to repair an oversight. ADR 0002 #41 (2.0.3) corrected helium and beryllium and
says of the rest: "Thirty others carry a decimal more or less than the abridged value and lie within its uncertainty, so
they stay Rust's." Checked again on 2026-12-23 against <https://www.ciaaw.org/abridged-atomic-weights.htm> and
<https://www.ciaaw.org/atomic-weights.htm>: that is right. Whether to extend #41, and how, is kimiya's decision.

## Summary

**1. Three decimals are far coarser than the weights of the mononuclidic elements,** which are known from one nuclide's
mass:

| | kimiya | CIAAW | kimiya's difference |
|---|---|---|---|
| F | 18.998 | 18.998403162(5) | -21.2 ppm |
| Al | 26.982 | 26.9815384(3) | +17.1 ppm |
| Na | 22.99 | 22.98976928(2) | +10.0 ppm |
| P | 30.974 | 30.973761998(5) | +7.7 ppm |

Of the 70 elements with a single standard value, 27 cells lie outside that value's own uncertainty, which is much
narrower than the abridged one's. This is where it shows:
- `isotope_pattern` shifts every peak by the weight of an element without isotope data. CF₄'s base peak comes out at
  87.992 u; with fluorine's own mass it is 87.993612648 (-18 ppm). PF₆ is 15 ppm low. kimiya gives the isotope masses
  that it does have in full (ADR 0002 #23).
- A molar mass leaves the range that the CIAAW's uncertainties allow where all its elements have sharply known weights:
  cryolite (Na₃AlF₆) is 209.94 here and 209.941265212 with the full weights. For ordinary stoichiometry the rounding
  does not matter.

**2. The comment does not describe the table.** It says "IUPAC/CIAAW abridged or conventional value". 54 of the 84 cells
are the abridged value. Of the other 30:
- 14 are the full standard value (Cd, In, Xe, Ba, Ce, Nd, Eu, Er, Yb, Hf, Re, Ir, Pt, Hg);
- 13 are the full value rounded to three decimals (Ag, I, Cs, La, Pr, Tb, Tm, Lu, Ta, Au, Th, Pa, U);
- three match values that the CIAAW has replaced:

| Cell | kimiya | CIAAW today, abridged | in full | The replaced value that it matches |
|---|---|---|---|---|
| Cl | 35.453 | 35.45 ± 0.01 | [35.446, 35.457] | 35.453(2), the standard value from 1999 to 2009 |
| Ar | 39.948 | 39.95 ± 0.16 | [39.792, 39.963] | 39.948(1), the standard value until 2017 |
| Rh | 102.906 | 102.91 ± 0.01 | 102.90549(2) | rounds the 102.90550(2) that stood until 2017; today's rounds to 102.905 |

**For Cl and Ar today's cells are the closer ones for common materials,** so replacing them would be conformity with the
CIAAW's present table, not accuracy:
- The CIAAW gives 35.450 to 35.455 for environmental chloride (<https://www.ciaaw.org/chlorine.htm>), and kimiya's own
  isotope table gives chlorine 35.4529. 35.453 is 2 ppm from that, 35.45 is 83.
- Argon in air is 39.9478 by the CIAAW's abundances (<https://www.ciaaw.org/pubs/TICE-2009.pdf>). 39.948 is 5 ppm from
  that, 39.95 is 55.

khanij takes the CIAAW's 35.45. So its halite is 58.43976928, where `khanij_mineral_molecule` and `molecular_weight()`
give 58.443, which is 55 ppm more. Of these, 4 are sodium's missing digits; the other 51 are the chlorine, and there
kimiya's number is the closer one.

## Suggested fix

**A. The standard value with all its digits, for the 70 elements that have one** (khanij's preference), under the
roadmap's "2.1.x — data re-checks against a primary source". This is where accuracy is gained: 35 cells. The 34
elements without a weight keep their mass numbers. For the 14 with an interval there is a choice, which matters only
for Cl and Ar; the other twelve have the abridged value already:
- the abridged value throughout, which the CIAAW's report offers "if a single atomic-weight value is required and the
  significant numbers of digits are sufficient for further use" (Prohaska et al., *Pure Appl. Chem.* 94, 573–600, 2022,
  doi:10.1515/pac-2019-0603; quoted from the accepted manuscript, <https://www.osti.gov/servlets/purl/1798495>). One
  rule and one source, and the same molar masses as khanij's to a unit in the last place;
- or today's 35.453 and 39.948, with the reason above in the comment.

How it lands:
- ADR 0002 #23 is the precedent for a table from a cited source: a file such as `scripts/oracle/weights.tsv` with URL,
  date, sha256 and each value as printed, from which the generator writes the table and which `validate.py` checks.
- Helium and beryllium change too (4.002602, 9.0121831), so #41 is extended, or a new row takes it in, and two
  assertions of `_t_helium_and_beryllium_weights` in `tests/element.tcyr` change. A new number also changes the tag
  `[ADR 0002 #41:` in `m_element.rs`, `m_molecule.rs`, `validate.py` and `tests/parity.tcyr`. Either way #41's words,
  "the CIAAW's abridged value" and "of He and Be", no longer fit: in the cells' labels and the file's header
  (`t_element.rs:191`, `:133`), in the notes (`m_element.rs:99`, `m_molecule.rs:59`) and at `tests/parity.tcyr:3203`.
- `validate.py:487` asks that a new weight is more than 1/10000 from Rust's. That refuses Sc, Cr, Mn and U. It stands
  for #41's reason, that Rust's value is outside the abridged uncertainty, which holds for none of the new cells, so it
  needs another criterion.
- With 37 cells changed (Cl and Ar among them) 1,471 recorded results change bits: `percent_composition` 667,
  `molecular_weight` 327, `empirical_formula` 225, `isotope_pattern` 178, the lookups by number and by symbol 37 each.
  With 35 (Cl and Ar kept) it is 1,344: 570, 319, 208, 177, and 35 each. (2.0.3's two weights changed 105.)
- Of the Cyrius libraries checked out here tara is the only one that reads the weights (`src/nuclear.cyr`); 193 of its
  414 rows for the mean molecular weight follow when it takes the new version (187 with Cl and Ar kept).

**B. In any case, the comment.** For the table as it is: "The CIAAW's abridged atomic weight, or its standard atomic
weight to three decimals; Cl, Ar and Rh match values that it has since replaced". After A: "The CIAAW's standard atomic
weight, or its abridged value where that is an interval", with Cl and Ar by name if they stay. The second sentence,
"For elements without stable isotopes, the mass number …", is not true of Bi, Th, Pa and U, which have no stable
isotope but a standard weight; "For the 34 elements without a standard atomic weight, the mass number …" is. This moves
no row. The comment in `src/element_data.cyr` is generated from `rust-old/src/element.rs` (`field_doc`,
`scripts/oracle/src/t_element.rs:199`), so the new text goes into `t_element.rs`; the one at `src/element.cyr:111` is
written by hand.

An additive accessor for the uncertainty, or for the two bounds of an interval (2.2.x), would be welcome beside A.

**Also seen:** `scripts/oracle/probe_tables.py` compares the weights with Rust's and knows only #23's notes, so at
2.0.3 it fails for He and Be ("failures: 2"). It has to read #41's.

## Measure / close

- A: a script that reads the two pages finds 0 cells that differ from the standard value, or from what was decided for
  the intervals (today 35 of the 70 differ). `isotope_pattern` of CF₄ has its base peak at 87.993612648 u.
- B, alone or with A: the comments are true of every cell.
- Either: `tests/parity.tcyr` reports 0 failed, and `validate.py` and `probe_tables.py` pass.

The counts are of results whose bits change, from a replica of kimiya's functions that gives every recorded result of
2.0.3. On a copy with 37 cells changed `tests/parity.tcyr` fails 1,466 rows before the notes are regenerated (1,340
with 35); the few others move too little for their class to fail, and need their note all the same. The generator was
not run.
