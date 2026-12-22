# Force–moment coupling and stability of the leading reaction

Run the following commands from `Computation` with the Python dependencies listed in the data and code README. Each program reads the distributed tables and writes its output next to the program.

```text
python ../Additional_Analyses/coupling_bounds.py
python ../Additional_Analyses/peak_bounds.py
python ../Additional_Analyses/coupling_shift.py
```

## All four responses

`coupling_bounds.py` reads the 36 sand paths in `Coupling/cases.csv`. It obtains the 16 responses under A from `results/mechanism/formal/vertex_responses.csv`. For B it replaces masks 1, 2, 5, 6, 9, 10, 13 and 14 with the corresponding values in `Coupling/shared_states.csv`. These masks select exactly one of the two distributed updates. The program averages signed marginal effects over 24 orders. Reconstructing all four signed allocations requires the vertex responses.

`coupling_bounds.csv` contains one row per path and output. The units are m for displacement, rad for rotation and N m for moments. The range of the B minus A response differences is `omega`. The smallest range that can produce a tie for the largest absolute allocation is `tau_full` for unrestricted perturbations and `tau_fixed` when all eight common responses stay fixed. The rival column identifies the competing reaction. The branch is the difference or sum of the two signed allocations that vanishes at the tie. A certificate equals one when the range is strictly below the indicated radius. A zero leaves the ordering unresolved by the bound. The `switched` column compares the two computed leaders directly.

## Peak bending

`peak_bounds.py` uses subset weights to compute the signed allocations. In addition to the primary peak responses, it reads `mesh.csv` and `factorial.csv` from this directory. Their fifth switch, of weight 16, follows the moment switch in A and the lateral force switch in B. The `gauss` and `element` columns give the sampled and elementwise peaks, respectively.

In `peak_bounds.csv`, `primary` contains 36 sampled peaks on the original 40-element mesh. The `mesh` series evaluates the same 36 paths with 80 elements. The `factorial` series uses 32 separate sand paths with 40 elements. Each of the latter two series includes both peak definitions. Summarise each series and peak definition separately. The two gaps are the signed allocation to p minus that to m in N m. The signed shift is the change in this gap from A to B. It weights the differences between the two mixed masks for each base setting by 1/3, 1/6, 1/6 and 1/3 in order of increasing base mask. The absolute shift divided by the range of response differences gives `shift_fraction`.

## Decomposition of the shift

The program `coupling_shift.py` reads the 32 switch states in `Coupling/sand_extension.csv`, `factorial.csv` and `mesh.csv`. It obtains primary path descriptors from `results/mechanism/formal/vertex_responses.csv`. Each row of `coupling_shift.csv` gives the signed allocations, the difference d and sum s of the p and m allocations and the changes from A to B. Displacement is in m and bending moments are in N m.

The columns `c_effect_min` and `c_effect_max` bound the 16 changes from toggling the internal force alone. The sum of `twice_singleton` and `interaction` equals `delta_d`. The two psi fields divide the full shift and the isolated term by −d_A. The fields `switch` and `switch_singleton` equal one for a reversal. The columns `abs_d_A_pct` and `abs_delta_d_pct` use `sum_abs_A` as denominator. The columns `abs_interaction_pct` and `abs_delta_s_over_delta_d_pct` use the absolute change in d. The table `coupling_shift_summary.csv` groups the results by design, output and load fraction. Table 4(c) uses the primary sampled peaks. Table 4(d) uses the two certificate columns and the directly calculated switches in `coupling_bounds.csv`.
