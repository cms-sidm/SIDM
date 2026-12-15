# Closure of the maker against the offline evaluator

Each table compares one output of our producer (window scale 20) with the evaluator's file of the same events: the ten match
slots and `nSegments` of every DSA muon, the outer directions of DSA and PF muons, and the event and muon bookkeeping.
The evaluator, `../../frozen_test/tools/g2_make.py`, runs on the diagnostic build's (d8734740) output of the same
events. It recomputes offline only the ten match slots (from the residuals of the auxiliary table); its `nSegments`,
DSA outer direction and PF outer direction are copies of the columns of the diagnostic build. For these three the
comparison is between the production layout and the diagnostic build, not an offline calculation. Object-level counts
only; no event selection.

All tables were printed by `../closure_g2.py` of commit 3635bbe0; reprinted with that of fad1d15c, they are
identical. In the printouts `<work>/` stands for the directory of the development jobs' outputs, and
`<evaluator>/` for that of the evaluator's files; neither is kept in the repository.

One table, for example:

    python3 ../closure_g2.py <work>/condor_r6/out/T24I_production_ws20.root production <evaluator>/T24I_g2.root --show=10

## Build of each set of outputs

| tables | producer library (C++) | definition tag written into the files |
|---|---|---|
| development samples s2a, s2b, Muon0_2024D, Muon_2022D, Muon0_2023C (both layouts) | ad962585 | `SIDMNano/MiniAODDSA@ad962585` |
| development sample S1 (both layouts) | 6c1ed9d5 | `@6c1ed9d5` |
| test samples T22F, T23D, T24I, T1000, TP1, TP2, TA1, TA2, TB1 | 6c1ed9d5 | `@2f33c554` |
| era_2022, era_2022EE, era_2023, era_2023BPix (`*_sidmchain` settings) | 6c1ed9d5 | `@3fd977a9` |

Between ad962585 and 6c1ed9d5 only doc strings and the column list of the production layout changed; between 6c1ed9d5
and dee86fd0 only doc strings, a default and a validity check of a diagnostic column; between dee86fd0 and 1a535ab8
one default of a parameter the configuration sets. `../regression.py` on outputs of the same inputs (printouts in
`../records/`, `regression_*.txt`):

- S1, 6c1ed9d5 against dee86fd0 and dee86fd0 against 1a535ab8: PASS.
- S1, ad962585 against 6c1ed9d5 (2,110 common branches), and the first half of Muon_2022D, ad962585 against dee86fd0
  (11,033 events, 1,842 common branches): every common branch equal; exit 1 for the 15 development-only DSA columns
  (`cls`, `dispMu*`, `nDTStations`, `nCSCStations`, `rb_outer*`) that 6c1ed9d5 removed from the production layout.
- First half of Muon_2022D, dee86fd0 against 1a535ab8: PASS.

## Totals

25 sample tables (6 development samples in two layouts, 9 test samples, 4 era files): 218,016 events, 638,034 DSA
muons, 397,064 PF muons; every one PASS, 0 differing. The three control runs, made to check that the comparison
finds differences, fail.

| table | events, producer | events, evaluator | DSA muons | PF muons | RESULT |
|---|---|---|---|---|---|
| Muon0_2023C_development | 23556 | 23556 | 69490 | 43783 | PASS, 0 differing |
| Muon0_2023C_production | 23556 | 23556 | 69490 | 43783 | PASS, 0 differing |
| Muon0_2024D_development | 10476 | 10476 | 27024 | 16741 | PASS, 0 differing |
| Muon0_2024D_production | 10476 | 10476 | 27024 | 16741 | PASS, 0 differing |
| Muon_2022D_development | 22065 | 22065 | 60191 | 38192 | PASS, 0 differing |
| Muon_2022D_production | 22065 | 22065 | 60191 | 38192 | PASS, 0 differing |
| S1_development | 300 | 300 | 1279 | 962 | PASS, 0 differing |
| S1_production | 300 | 300 | 1279 | 962 | PASS, 0 differing |
| T1000_production | 4183 | 4183 | 11803 | 6983 | PASS, 0 differing |
| T22F_production | 45201 | 45201 | 136228 | 83421 | PASS, 0 differing |
| T23D_production | 29836 | 29836 | 93115 | 56325 | PASS, 0 differing |
| T24I_production | 7900 | 7900 | 24526 | 14211 | PASS, 0 differing |
| TA1_production | 200 | 200 | 793 | 614 | PASS, 0 differing |
| TA2_production | 200 | 200 | 791 | 611 | PASS, 0 differing |
| TB1_production | 200 | 200 | 487 | 316 | PASS, 0 differing |
| TP1_production | 200 | 200 | 837 | 644 | PASS, 0 differing |
| TP2_production | 200 | 200 | 842 | 668 | PASS, 0 differing |
| control_one_input_left_out_Muon_2022D | 11033 | 22065 | 30124 | 19040 | FAIL: evaluator events missing in the maker 11032 |
| control_part_twice_part_left_out_T22F | 45201 | 45201 | 102073 | 62519 | FAIL: evaluator events missing in the maker 11301; repeated keys in the maker 11301 |
| control_scale30_Muon_2022D | 22065 | 22065 | 60191 | 38192 | FAIL: DSA muons differing in slots or nSegments 1257 |
| era_2022EE_production | 200 | 200 | 790 | 602 | PASS, 0 differing |
| era_2022_production | 200 | 200 | 820 | 625 | PASS, 0 differing |
| era_2023BPix_production | 200 | 200 | 882 | 654 | PASS, 0 differing |
| era_2023_production | 200 | 200 | 834 | 600 | PASS, 0 differing |
| s2a_development | 3973 | 3973 | 13240 | 8761 | PASS, 0 differing |
| s2a_production | 3973 | 3973 | 13240 | 8761 | PASS, 0 differing |
| s2b_development | 4178 | 4178 | 11419 | 6956 | PASS, 0 differing |
| s2b_production | 4178 | 4178 | 11419 | 6956 | PASS, 0 differing |
