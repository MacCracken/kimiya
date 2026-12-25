# 35 formation rows are outdated: MgCO₃(s) by 16 kJ/mol, and three that disagree with themselves

**Status:** ✅ **RESOLVED in 2.1.0** (2026-12-24): all 35 rows are as suggested (ADR 0002 #43), from the records in
`scripts/oracle/formation.tsv`, and each has its source as a note in `src/thermochem_data.cyr`.
`_t_table_gibbs_enthalpy_entropy_consistency` holds every compound to 0.2 kJ/mol without an exception, and
`_t_magnesite_from_oxides_matches_experiment` has MgO + CO₂ → MgCO₃ at −117.09 kJ/mol. The 1,387 results that this note
counted moved, and no other. The values from NEA's volume 15, the bulletin, NIST-JANAF and ATcT were read again before.
The rows to look at next are a roadmap item (2.1.x).
**Was:** 🟡 OPEN — data accuracy (not blocking).
**Filed:** 2026-12-23, from khanij's audit of its bridge to kimiya (`khanij/docs/development/roadmap.md` §4, L5;
`khanij/src/chemistry.cyr`, `_KHANIJ_OWN`, where khanij has these 35 rows of its own until a release has them).
**Placement:** `src/thermochem_data.cyr`: ΔH_f° `:396`–`:460`, ΔG_f° `:477`–`:541`, S° `:558`–`:622`, the notes at
`:48`–`:50`. `tests/thermochem.tcyr`, `tests/kimiya.tcyr:50`.
**Severity:** **Medium** for MgCO₃(s), whose ΔG_f° is off by a factor of about 720 in an equilibrium constant at 25 °C.
**Low** for the others, at most 3.6 kJ/mol in ΔG_f°; Ca, K and S(rhombic) change in S° alone.
**Affects:** kimiya 1.0.0 to 2.0.3; K₂O(s) and C₄H₁₀(g) since 1.2.0 as they stand.

Extends the roadmap's 2.1.x item on Na₂CO₃ (`docs/development/roadmap.md:107-108`).

## Summary

All 76 rows were compared with CODATA's key values, NIST-JANAF, USGS Bulletin 2131 and the Active Thermochemical Tables
(ATcT) 1.228, and the doubtful ones then with the papers behind them. Most rows are NBS's of 1982, copied rightly.
These 35 should change. Each line is ΔH_f°, ΔG_f° (kJ/mol) and S° (J/(mol·K)). ΔG_f° in *italics* is worked out from
the other two with CODATA's elements:

| Row | kimiya | Suggested | Source |
|---|---|---|---|
| MgCO₃(s) | -1095.8, -1012.1, 65.7 | **-1112.200, -1028.409, 65.100** | NEA 15, p. 46 |
| Na₂CO₃(s) | -1130.7, -1044.4, 135.0 | **-1129.250, -1045.450, 135.000** | NEA 15, p. 47 |
| NaHCO₃(s) | -950.81, -851.0, 101.7 | **-949.000, -851.175, 102.000** | NEA 15, p. 47 |
| K₂O(s) | -361.5, -322.09, 94.1 | **-361.700, -321.171, 96.000** | NEA 14, p. 612 |
| CaCO₃(s) | -1206.9, -1128.8, 92.9 | **-1207.4, -1128.5, 91.7** | USGS, p. 25 |
| CaO(s) | -635.09, -604.03, 39.75 | **-635.1, -603.1, 38.1** | USGS, p. 15 |
| Ca(s) | 0, 0, 41.42 | **0, 0, 42.90** | USGS, p. 6 |
| Fe₂O₃(s) | -824.2, -742.2, 87.4 | **-826.230, -744.273, 87.40** | Hemingway 1990, *Am. Mineral.* 75, 781, p. 788 |
| BaCO₃(s) | -1216.3, -1137.6, 112.1 | **-1213.03, -1134.37, 112.10** | Parker 1995, *J. Phys. Chem. Ref. Data* 24, 1023, p. 1033 |
| BaSO₄(s) | -1473.2, -1362.2, 132.2 | **-1469.67, -1358.57, 132.2** | worked out, see below |
| Na₂O(s) | -414.22, -375.46, 75.06 | **-414.570, -375.770, 75.040** | NEA 14, p. 611 |
| NaOH(s) | -425.61, -379.49, 64.46 | **-425.800, -379.651, 64.430** | Gurvich et al. 1996, *J. Phys. Chem. Ref. Data* 25, 1211, p. 1260 |
| K(s) | 0, 0, 64.18 | **0, 0, 64.68** | CODATA (NEA 15, p. 70) |
| KCl(s) | -436.75, -409.14, 82.59 | **-436.461, -408.539, 82.570** | NEA 14, p. 610 |
| KNO₃(s) | -494.63, -394.86, 133.1 | **-494.000, -394.027, 132.900** | NEA 14, p. 610 |
| CuO(s) | -157.3, -129.7, 42.63 | **-156.063, -128.292, 42.594** | NIST-JANAF, p. 1019 |
| ZnO(s) | -350.46, -320.48, 43.64 | **-350.46, *-320.33*, 43.16** | CODATA; S° of Robie et al. 1989 |
| S(rhombic) | 0, 0, 31.80 | **0, 0, 32.054** | CODATA (NEA 15, p. 56) |
| NO(g) | 90.25, 86.55, 210.76 | **91.191, *87.501*, 210.758** | ATcT; S° of NIST-JANAF, p. 1603 |
| NO₂(g) | 33.18, 51.31, 240.06 | **34.119, *52.242*, 240.17** | ATcT; S° of Gurvich et al. 1989 |
| HNO₃(l) | -174.10, -80.71, 155.60 | **-173.57, *-80.17*, 155.60** | worked out, see below; S° of NBS |
| NH₃(g) | -46.11, -16.45, 192.45 | **-45.537, *-16.004*, 192.77** | ATcT; S° of CODATA (NEA 15, p. 59) |
| NH₄Cl(s) | -314.43, -202.87, 94.6 | **-314.87, *-203.33*, 94.6** | worked out, see below; S° of NBS |
| HF(g) | -273.3, -275.4, 173.78 | **-272.695, *-274.795*, 173.779** | ATcT; S° of CODATA (NEA 14, p. 150) |
| HBr(g) | -36.29, -53.45, 198.7 | **-35.69, *-52.76*, 198.70** | Paulechka & Kazakov 2024; S° of CODATA |
| CH₄(g) | -74.81, -50.72, 186.26 | **-74.500, *-50.431*, 186.371** | ATcT; S° of Gurvich et al. 1991 |
| C₂H₂(g) | 226.73, 209.2, 200.94 | **228.23, *210.70*, 200.94** | ATcT; S° of NBS |
| C₂H₆(g) | -84.68, -32.82, 229.60 | **-84.02, *-32.06*, 229.23** | ATcT; S° of Chao et al. 1973 |
| C₃H₈(g) | -103.85, -23.4, 270.02 | **-104.98, *-24.59*, 270.31** | ATcT; S° of Chao et al. 1973 |
| C₄H₁₀(g) | -126.15, -17.03, 310.23 | **-125.50, *-16.28*, 310.02** | ATcT; S° of Chen et al. 1975 |
| HCHO(g) | -108.57, -102.53, 218.77 | **-109.226, *-103.193*, 218.76** | ATcT; S° of Chao et al. 1986 |
| CH₃OH(l) | -238.4, -166.27, 126.8 | **-238.55, *-166.25*, 127.19** | ATcT; S° of Carlson & Westrum 1971 |
| C₂H₅OH(l) | -277.69, -174.78, 160.7 | **-277.35, *-174.12*, 159.86** | ATcT; S° of Haida et al. 1977 |
| CH₃COOH(l) | -484.5, -389.9, 159.8 | **-483.58, *-388.17*, 158.0** | ATcT; S° of Martin & Andon 1982 |
| C₆H₁₂O₆(s) | -1274.4, -910.3, 212.1 | **-1273.04, -907.87, 209.2** | Goldberg et al. 2015, *J. Chem. Thermodyn.* 81, 184, p. 221 |

- **NEA:** OECD Nuclear Energy Agency, *Chemical Thermodynamics*. Volume 15: Rand, Palmer, Fuger & Gajda 2024, No. 7626,
  <https://www.oecd-nea.org/upload/docs/application/pdf/2024-06/cts15-selected_ancillary_compounds-r-final-rev.pdf>.
  Volume 14: Grenthe et al. 2020, No. 7500. **CODATA** is its key values of 1989, as these volumes print them.
- **USGS:** Robie & Hemingway 1995, Bulletin 2131, <https://pubs.usgs.gov/bul/2131/report.pdf>.
- **ATcT:** Ruscic & Bross 2026, version 1.228, doi 10.17038/CSE/3703591. Its page is marked as a draft.
- **NBS:** Wagman et al. 1982, *J. Phys. Chem. Ref. Data* 11, Suppl. 2, <https://srd.nist.gov/JPCRD/jpcrdS2Vol11.pdf>.
- **NIST-JANAF:** Chase 1998, 4th edition; table K-012 is <https://janaf.nist.gov/tables/K-012.html>.
- **S°:** Chao, Wilhoit & Zwolinski 1973, *J. Phys. Chem. Ref. Data* 2, 427, pp. 433 and 436; Chen, Wilhoit & Zwolinski
  1975, 4, 859, p. 863 (both at 1 atm, here at 1 bar); Chao, Hall, Marsh & Wilhoit 1986, 15, 1369, p. 1395. The liquids
  by Domalski & Hearing 1996, 25, 1, pp. 24, 45 and 52. NO₂ by JPL Publication 25-1, p. 7-3; CH₄ by
  NASA/TP-2002-211556, p. 14.
- **ZnO, HBr:** Robie, Haselton & Hemingway 1989, *J. Chem. Thermodyn.* 21, 743; Paulechka & Kazakov 2024, *J. Phys.
  Chem. A* 128, 1339, table 4, who chose the value of ATcT 1.130.

With them every compound of the table has ΔG_f° = ΔH_f° − 298.15 K · ΔS_f° within 0.2 kJ/mol by the table's own
elements (octane is the farthest, 0.16). Today Na₂CO₃ misses by +2.554, NaHCO₃ by +1.923 and K₂O by -1.387 (ΔG_f° less
the right side; the test takes the difference the other way, so it has -2.55). So for Na₂CO₃ → Na₂O + CO₂
`reaction_gibbs_energy` and `reaction_enthalpy` − T · `reaction_entropy` give two answers, a factor of 2.8 apart in the
equilibrium constant.

## Why, row by row

- **MgCO₃.** The row agrees with itself, so no test sees it. By it magnesite decomposes near 560 °C at 500 bar and 610
  °C at 1000 bar; measured are 705 ± 5 and 765 ± 5 °C (Johannes & Metz 1968, as given by Koziol & Newton 1998), and
  NEA's row gives 706 and 765. Solution of the oxides gives -116.8 kJ/mol (Chai & Navrotsky 1993), the decomposition at
  715 °C -116.68 ± 0.47 (Koziol & Newton 1995, *Am. Mineral.* 80, 1252): kimiya -100.69, NEA -117.09. NEA fits all of
  these with the solubility (pp. 233–240). Holland & Powell 1998 (-1111.59, -1027.74, 65.10) and the bulletin (-1113.3,
  -1029.5, 65.1) are defensible too. Against all of them: -1033.60 from solubilities (Königsberger et al. 1992) and
  -1007.47 from cells (Rock et al. 2001, work in progress).
- **Na₂CO₃ and NaHCO₃.** Transcribed correctly, and published so on purpose: NBS (pp. 2-313 and 2-314) remarks "G-H-S
  constraint has been relaxed", to keep the best values for the process of solution (pp. 2-15 and 2-16). kimiya has no
  aqueous species, so that reason does not hold in it. The new values follow from Berg & Vanderzee's heats of solution
  (1978) with CODATA's ions (NEA 15, pp. 384 and 386); those of a second laboratory (Rupert et al. 1965) agree within
  0.05 kJ/mol. The heat of decomposition of NaHCO₃ (67.36 ± 0.67 kJ at 473 K, Thomasson & Cunningham 1964) holds the
  old pair and the new one, so it does not decide.
- **K₂O.** A row of two sources: ΔH_f° is NBS's, which has nothing else for it (p. 2-328), ΔG_f° and S° are NIST-JANAF's
  (table K-012), whose own ΔH_f° is -363.171. So the note "K2O(s): CRC Handbook / NBS (94.14)" is wrong about NBS.
  JANAF's ΔH_f° is Rengade's of 1908 with the heat of formation of water of his time, so NEA's row is the better mend.
  Every S° is an estimate, and ± 4 kJ/mol is what is known.
- **CaCO₃, CaO, Ca.** NBS's S° of lime is from heat capacities of 1926 and before; CODATA, JANAF and the bulletin have
  38.1 to 38.2. Calcite's was measured as 91.7 in 1969. The three rows go together: the bulletin's energies are printed
  for Ca of 42.90 (Hemingway, Robie & Chase 1997, *J. Chem. Thermodyn.* 29, 211: 42.90 ± 0.11, abstract); with 41.42
  lime and calcite would miss by 0.43. **If calcium is to stay,** CODATA keeps 41.59 ± 0.40, and NEA 15 (pp. 46 and 47)
  has both on that scale: -634.920, -603.296, 38.100 and -1207.500, -1128.983, 91.710.
- **Fe₂O₃.** The cells of O'Neill (1988). NEA's review of iron (Lemire et al. 2013, No. 6355, p. 44) prefers them too:
  -826.290 ± 2.630, -744.448, 87.400.
- **BaCO₃ and BaSO₄** go together: both of kimiya's stand on NBS's Ba²⁺, 3.2 kJ/mol lower than Parker's (-557.60). No
  source was found that prints all three numbers of barite on the new ion; Gurvich et al. 1996 (by NASA/TP-2002-211556,
  p. 33) have -1470.0 and 132.1. The bulletin's energies (p. 28: -1473.6, -1362.5) do not fit its own Ba²⁺ (-555.4):
  they give log K = -11.05. So ΔG_f° = -557.60 - 744.00 (CODATA's SO₄²⁻) - 56.97 (log K = -9.98: Blount 1977, *Am.
  Mineral.* 62, 942, p. 950); S° is the bulletin's (p. 28); ΔH_f° follows with Parker's S° of barium (62.47) and
  CODATA's of sulfur and oxygen (with the table's own elements, sulfur at its new 32.054, it is -1469.68). **Change
  both or neither:** one alone puts BaSO₄ + CO₃²⁻ → BaCO₃ + SO₄²⁻ 3 to 4 kJ/mol from its measured 8.1. Both old rows
  give 8.5, so that reaction does not choose between the pairs; the level of Ba²⁺ does. The new level rests on one
  calorimetry of barium.
- **Na₂O, NaOH.** Both stand on the sodium ion of the new Na₂CO₃. 2 NaOH + CO₂ → Na₂CO₃ + H₂O takes -169.97 kJ with
  them, -169.86 ± 0.4 by the heats of solution, and -170.35 with the new carbonate and the old NaOH.
- **K, KCl, KNO₃.** NBS alone has 64.18 for potassium; CODATA, Hultgren and Gurvich have 64.68, JANAF 64.67, and then
  the new K₂O has no misfit at all. The two salts are on that scale. By the measured potential of K⁺/K (-2.9284 V)
  ΔG_f° of KCl is -408.58. KNO₃ stands on CODATA's nitrate ion; NEA took it over from Glushko's tables, ± 0.5.
- **CuO, ZnO, S.** CuO is JANAF's -37.3 kcal/mol, from eleven studies of its equilibria with a mean of -37.32; its ±
  2.1 kJ/mol holds the old value too. Cells measured later (O'Neill 1988) miss kimiya's row by 1.0 to 1.2 kJ/mol
  between 800 and 1200 K, and this one by 0.1 to 0.25. ZnO's S° is measured from 9 K up, 43.16 ± 0.09; 43.64 is from
  the 1920s, though NEA 15 (p. 64) still prints 43.65 ± 0.40. SO₂, SO₃ and H₂SO₄ were made with 31.80 for sulfur and
  then miss themselves by 0.08 or 0.09.
- **NO, NO₂.** The dissociation limit of NO, 52400 to 52420 cm⁻¹, puts ΔH_f° at 91.18 to 90.94; the old row would need
  52478 cm⁻¹. NO₂ is tied to NO by a threshold of light, so the two move together. NBS's pages of nitrogen are headed
  "Prepared 1964".
- **NH₃, NH₄Cl.** Larson & Dodge's constants of the synthesis (1923) are met at 1.00 by the new row and at 1.07 by the
  old. The salt goes with it: from ATcT's ions NH₄⁺ (-133.059) and Cl⁻ (-166.989) less the heat of solution, 14.82 kJ
  (Vanderzee 1972). ATcT's own -314.700 would need 14.65, where four calorimetries give 14.78 to 14.98; it follows the
  solubility, which gives ΔG_f° = -203.23 on these ions. Against the row: the pressure over the salt (JANAF, six
  studies) puts NH₃ + HCl → NH₄Cl at -176.36 ± 0.42; the new rows give -177.02, the old salt with the new NH₃ -176.58.
- **HNO₃.** From CODATA's nitrate ion, -206.850, less the heat of solution, -7954 cal/mol (Parker 1965, NSRDS-NBS 2, p.
  66). ATcT's -173.20 rests for 39 % on one calorimetry of 1934. Against the row: the equilibria of the gases alone
  give -173.2 to -173.4 ± 0.25. Its own ± 0.41 holds them.
- **HF, HBr.** The bond energies of HF and F₂ were measured since; Ruscic, Feller & Peterson 2014 print -272.691. HBr
  is the least certain of the 35: the direct bromination of hydrogen (Lacher et al. 1956) is on the old value's side.
  If it is to stay, CODATA's own row is -36.290, -53.361, 198.700 (NEA 15, p. 55); the old one joins NBS's ΔG_f° to
  CODATA's ΔH_f°.
- **CH₄, C₂H₆, HCHO.** C₂H₄ + H₂ → C₂H₆ was measured as -136.3 ± 0.3 kJ; the new row gives -136.28, the old -136.94.
  Methane goes with ethane: one new row beside one old puts C₂H₆ + H₂ → 2 CH₄ off by 0.6. Its level is that of the
  equilibrium with graphite and hydrogen at 1165 K (Smith 1946), -74.56 ± 0.07 as worked out in khanij. Burning it was
  measured as -890.578 ± 0.078: -890.67 with the new row, -890.36 with the old. Against it: the same calorimeter,
  rebuilt, gave about -890.19 ± 0.05 (Kurzeja & Span 2019, abstract). NBS's S° is 0.11 too low. CO + H₂ → HCHO is 1.30
  ± 0.15 by the light that breaks HCHO apart; new 1.30, old 1.96.
- **C₄H₁₀, CH₃OH, C₂H₅OH.** Butane is weak: two combustions divide between the rows, and ATcT itself moved it by 0.44
  since version 1.122. The note on row 73 ("all three values from the NBS tables") is wrong, since NBS has no butane;
  -126.15 is -30.15 kcal/mol of API Research Project 44. 1.2.0 put it in with that credit, for -125.60, -15.71, 310.23,
  which missed itself by 0.73. CH₃OH joins a ΔH_f° of -238.4 to NBS's other two numbers (p. 2-84 has -238.66) and
  misses itself by 0.283. The S° of both alcohols was measured again in 1971 and 1977; the old are from 1929.
- **C₂H₂, C₃H₈, CH₃COOH.** The old ΔH_f° of the first two are combustions of 1934 to 1945. C₂H₂ + H₂ → C₂H₄ was
  measured as -175.7 ± 0.7; the table gives -174.47, with ATcT's value -175.97. For acetic acid it is a close call: the
  mean of three combustions is -484.24 or -483.79, as Lebedeva's (1964) is read in the NIST WebBook or in ATcT. Its S°
  of 159.8 is from 1929.
- **Glucose.** The source of kimiya's S° was not found; 209.2 ± 0.4 is measured (Boerio-Goates 1991).

Each row's reasons, and what speaks against it, are in khanij's `docs/adr/003-divergences.md`, part E. Against
replacing single rows of NBS at all speaks NBS itself (p. 2-15), because values of related substances rest on the old
ones. Here that leaves little, since the related rows of this table change with them.

**Looked at, and to stay as they are:** PCl₅(g), 15 kJ/mol from JANAF, and there JANAF is wrong; PCl₃(g), 1.7 from
JANAF's ± 5.4 and 2.5 from Gurvich's -289.5 ± 2.0, with no measurement found that decides; NH₄NO₃(s), which the nitrate
ion of a calorimetry of 1979 supports (-365.4 to -365.6 ± 0.4); HCl, HI, AgCl and TiO₂. NaCl(s) stands on the old
sodium ion; NEA's row (15, p. 70: -411.260, -384.221, 72.150) is 0.1 away, and the solubility is on kimiya's side.
**SiO₂** keeps CODATA's -910.7 ± 1.0, as NEA 2024 does; ATcT has -911.65 ± 0.62, and it is the first to look at again.
**C₈H₁₈(l)** is 0.8 from ATcT's, which rests on the same old combustions. NBS has no octane either, so the credit is
wrong there too.

## How it lands

As 2.0.3's two atomic weights did (ADR 0002 #41): the values in the generator (`scripts/oracle/src/t_thermochem.rs`), a
new ADR 0002 row, and the corpus with the oracle's values and a note for each row that moves (`m_thermochem.rs` for the
table and the lookup, `sums` in `audit.rs` for the reactions).

- `validate.py:2134` and `probe_tables.py:268-269` hold the three columns to Rust's values; `validate.py:1979` accepts
  no note after #1's but #33's; `:4852-4861` works out #33's values from Rust's table, as `tc_prop` (`audit.rs:1791`)
  does. All of these need the new rule, and `tests/parity.tcyr` its mapping.
- 1387 rows of `tests/golden/thermochem.tsv` move: `reaction_enthalpy` 440, `reaction_gibbs_energy` 446,
  `reaction_entropy` 422, `lookup_thermochem` 44, `THERMOCHEM_DATA[]` 35. 149 of the reaction rows have a #33 note
  already, whose value has to be computed again. (Counted with a replica of the sums on the recorded inputs; the
  generator was not run.)
- **The tests** were run on a copy with the 35 rows. In `tests/thermochem.tcyr` eight assertions fail: burning methane
  to liquid water, ΔH° (`:188`, now -890,670 J/mol), ΔG° (`:198`, -818,189) and ΔS° (`:208`, -243.061), and to steam,
  ΔS° (`:1138`, -5.221); the synthesis of ammonia (-91,074); S° of K₂O (`:838`, 96.000); ΔG° of ZnO (`:881`, -320,330);
  and the pinned deviation of Na₂CO₃. In `tests/kimiya.tcyr` one does (`:50`, -802,650). `tests/integration.tcyr`
  passes. Then drop the exception for Na₂CO₃ and hold every compound to 0.2 kJ/mol instead of 2.0, which passes on that
  copy. All of these then assert something other than Rust's tests, so `ADAPTED` in `scripts/rust_test_ledger.py` needs
  an entry for each.
- **The notes:** name the source of each of the 35 rows. The generator copies K₂O's and butane's notes from
  `rust-old/src/thermochem.rs:396` and `:568-569`, which stay as they are, so the generator has to replace both. The
  header's "f64 cells are the oracle's values" and its list of sources need the same.
- **Smaller:** MgCO₃(s) alone, with K₂O(s), Na₂CO₃(s) and NaHCO₃(s) if the test is to be tightened, then to 0.3 and not
  to 0.2: beside potassium's old 64.18 the new K₂O misses by 0.298, and CH₃OH(l), CH₃COOH(l) and C₆H₁₂O₆(s) miss as
  today.

## Measure / close

- `lookup_thermochem` gives the 35 rows' new numbers.
- `_t_table_gibbs_enthalpy_entropy_consistency` with no exception and 0.2 for 2.0. On today's table it fails for exactly
  K₂O(s), NaHCO₃(s), Na₂CO₃(s), CH₃OH(l), CH₃COOH(l) and C₆H₁₂O₆(s).
- MgO + CO₂ → MgCO₃ has a ΔH° within 0.47 of -116.68 kJ/mol, which that test cannot see.
- `tests/parity.tcyr` reports 0 failed, with the moved rows accepted by name; `validate.py` and `probe_tables.py` pass
  (the second fails today, for #41's two weights: see `2026-12-23-atomic-weights-in-full.md`).

khanij gives its own numbers only through its own functions. Once a release of kimiya has the rows, khanij's go.
