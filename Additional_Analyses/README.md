# Force–moment coupling and stability of the leading reaction

Run `python reproduce.py additional` from `Computation` to regenerate the tables below from the supplied state and measurement files. This Python command also solves the interpolated load at two resolutions. Run `python reproduce.py extension --workers 2` to repeat the sand sweeps first. The individual programs write tables next to their source files.

The three programs for the stability radii and interaction terms can also be run separately.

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

The columns `c_effect_min` and `c_effect_max` bound the 16 changes from toggling the internal force alone. The sum of `twice_singleton` and `interaction` equals `delta_d`. The two psi fields divide the full shift and the isolated term by −d_A. The fields `switch` and `switch_singleton` equal one for a reversal. The columns `abs_d_A_pct` and `abs_delta_d_pct` use `sum_abs_A` as denominator. The columns `abs_interaction_pct` and `abs_delta_s_over_delta_d_pct` use the absolute change in d. The table `coupling_shift_summary.csv` groups the results by design, output and load fraction. The primary sampled peaks and the certificate columns in `coupling_bounds.csv` use the same 36 sand paths.

## Peak rankings with fewer additional solutions

From `Computation`, use the following commands to repeat the load sweeps and calculations. To recalculate just the rankings and local updates from the supplied tables, run the second and third commands.

```text
python ../Additional_Analyses/threshold_states.py --workers 2
python ../Additional_Analyses/ranking.py
python ../Additional_Analyses/local_updates.py
python ../Additional_Analyses/interpolated.py
```

`threshold_states.py` calls `sand_design.solve` with one to four worker processes. The two parent identifiers S2_G3_H2_D1 and S3_G2_H2_D1 specify the geometry, soil and diameter change. The actual load is the parent load multiplied by `load_fraction` / 0.5. Each mesh of 40, 80 and 160 elements uses load fractions 0.47, 0.48, 0.484, 0.485, 0.486, 0.487, 0.488, 0.489, 0.49, 0.495, 0.50, 0.505, 0.51, 0.52 and 0.53. Each solve uses ten load levels including zero and a relative residual tolerance of 10⁻⁷. At 0.50 the 40- and 80-element meshes also use 40 levels and 10⁻⁸. The column `max_final_residual` gives the largest relative residual over all 32 states at the final load. In `threshold_states.csv`, suffixes 00 to 31 identify the five-bit masks. The prefixes `head`, `gauss` and `element` denote head displacement in m, quadrature peak in N m and elementwise peak in N m.

`ranking.py` reads `Coupling/sand_extension.csv`, `factorial.csv` and `mesh.csv` to write `archive.csv`. Its 172 peak outputs comprise 36 primary quadrature peaks, 64 peaks on the separate design and 72 peaks on the 80-element mesh. The program also reads `threshold_states.csv` to write `threshold.csv`. Select `levels = 10` for the 180 outputs on the 15-point grids. The eight remaining rows are load-step and tolerance checks. These grids deliberately sample a neighbourhood of the changes in rank. Both peak definitions use the same solution. Counts across meshes, load fractions and peaks describe dependent outputs.

For a base setting ij, i selects Hb and j selects Mb. With ε equal to the B response minus the A response at a four-bit mask, Rᵢⱼ = ε(1 + 4i + 8j) − ε(2 + 4i + 8j). The following table gives the shift in the signed p minus m allocation gap for the estimates in `ranking.py`. The equal-cost direct comparison appears under [Paired shifts and transition intervals](#paired-shifts-and-transition-intervals). Each cost counts distinct equilibrium histories in addition to the 16 for A. The validation calculations store all 32 states.

| Method | Additional histories | Shift in N m |
| --- | ---: | --- |
| `singleton` | 1 | 2(Q₁₆ − Q₀), using five-bit mask numbers |
| `two` | 2 | R₀₀ |
| `four` | 4 | (R₀₀ + R₁₁)/2 |
| `full` | 8 | (2R₀₀ + R₁₀ + R₀₁ + 2R₁₁)/6 |

The full shift minus the four-state estimate equals −`mixed_Nm`/6, where `mixed_Nm` = R₁₁ − R₁₀ − R₀₁ + R₀₀. The program checks this identity and the full shift against the directly computed allocations under A and B. The `psi` columns divide each shift by −d_A. The `flip` column compares the channels with the largest absolute allocation in A and B. A value of one indicates a change of leader. Each `flip_` prediction tests whether the corresponding ratio exceeds one. The program verifies that a distributed channel leads under both groupings, the sums s_A and s_B have the same nonzero sign and neither gap vanishes. Under these conditions a strict switch requires ω > |d_A|, since |d_B − d_A| ≤ ω. The column `omega_exceeds_gap` tests this necessary condition. The fixed-state certificate uses ω < τ_fixed. Both comparisons use the full response differences.

The `miss_` columns mark disagreements with the directly computed switch. The `error_` columns give the estimated ratio minus the full ratio. In `ranking_summary.csv`, the maximum of |Ψ − 1| over misclassified outputs is blank for groups with no errors.

`interpolated.py` selects a separate exploratory load for S3_G2_H2_D1. It linearly interpolates the mean of the full and four-state ratios for the 40-element quadrature peak between 0.484 and 0.485, finds where this mean reaches one and rounds the load fraction to six decimals. The solver evaluates this load at both load resolutions. The responses in `interpolated_states.csv` and the rankings in `interpolated.csv` are separate from the 15-point grids.

## Local updates

`local_updates.py` reads the primary four-channel responses, the mixed states from `Coupling/shared_states.csv` and the sampled paths in `results/core/formal/path_states.csv`. For clay both groupings use the same states. In `local_updates.csv`, each row gives one output on one of 54 paths. The response units are in `unit`. The frozen, joint and full values use four-bit masks 0, 3 and 15. Each first-channel update uses only the leading channel for that output and grouping. The best single update minimises absolute error over masks 1, 2, 4 and 8. Error in percent is 100 |Q_local / Q_full − 1|. The reference is the fully updated numerical solution. The lead margin is the difference between the largest and second-largest absolute allocations, and `m_minus_p` is the difference in absolute shares in percentage points.

The range flag requires the maximum |v|/D over the sampled path and both sets of vertices to be at most 0.10. In `local_summary.csv`, `joint_better` counts paths on which the joint update has smaller error than both first-channel updates. Select `quantity = max_moment` and `group = sand_flip` for the 15 sand paths with a change of peak leader. The group `sand_flip_in_range` restricts this comparison to the nine paths satisfying the displacement criterion.

Run `python ../Additional_Analyses/peak_choices.py` after `paired_shifts.py`, `series_comparison.py` and `local_updates.py`. It writes errors on the nine paths to `peak_tolerance_cases.csv` and counts at inclusive limits of 0.10%, 0.25% and 1.00% to `peak_tolerances.csv`. These are illustrative numerical error limits. The intermediate limit of 0.25% is a post hoc sensitivity check. For the same paths the program also reads the predictions for tangent extrapolation (T1) and one or two Newton corrections (FRC1, FRC2) in `results/core/formal/prediction_results.csv`. Each prediction is compared with the same fully updated sampled peak for its path.

## Diameter series

```text
python ../Additional_Analyses/diameter_series.py --workers 2
python ../Additional_Analyses/series_comparison.py
```

The nominal diameter is 8.5 m and the wall thickness is 0.016 times this diameter. Groups P1 and P2 have nominal embedment and load-height ratios of 3.7 and 8.0. Groups P3 and P4 use 4.6 and 10.0. Relative density is 0.60 for P1 and P3 and 0.80 for P2 and P4. Each group uses diameter changes of −5% and +5%. The load index runs from 12 to 32 and gives the fraction of the reference load when divided by 40. The reference force produces a nominal head displacement of 0.08 times the nominal diameter.

`diameter_states.csv` contains 168 rows with 32 responses per quantity, 40 elements, 40 load levels including zero and a tolerance of 10⁻⁸. The comparison program checks the final residuals and writes both peak definitions to `diameter_ranking.csv` and their summaries to `diameter_summary.csv`. The frozen, joint and fully updated responses use five-bit masks 0, 19 and 31. The displacement ratio is the largest absolute final head displacement across masks divided by the actual diameter.

`peak_choices.py` joins these states and rankings by path, geometry, density, diameter change and load fraction. In `load_brackets.csv`, `lo_ratio` is the last sampled fraction without a reversal and `hi_ratio` is the next fraction, at which a reversal occurs. `lo_MN` and `hi_MN` are the applied forces on these two paths, checked against the corresponding fractions times `Href_MN`. Each row describes a discrete interval. The reference force varies with density. The sampled and elementwise peaks give the same intervals for all eight curves.

## Empirical decision rule

Run `python ../Additional_Analyses/decision_policy.py` after generating the four ranking tables. The program sets the radius to the maximum |Ψ₄ − Ψ₈| in `archive.csv`, 0.0050344457064323 in the supplied data. It first uses the four-state estimate. If |Ψ₄ − 1| is at most the radius, the four remaining mixed states give the full result. This retrospective calculation uses stored responses. The radius is empirical and provides no guarantee for new cases.

Each row in `decision_policy.csv` represents a series. The threshold series uses only the ten-level calculations. The interpolated load is kept separate. The columns `four_errors`, `above_radius`, `triggered_outputs` and `remaining_errors` count initial misclassifications, absolute ratio errors above the radius, individual triggers and misclassifications after those triggers. The diameter series includes an elementwise peak for P1_plus_20 whose absolute error exceeds the radius while both ratios remain below one.

The shared calculation groups outputs by design, path, load fraction, elements, levels and tolerance. If either peak triggers, both use the same four additional solutions. The primary series supplies only the quadrature peak. The columns `triggered_cases` and `shared_outputs` count affected groups and their outputs. The remaining errors are given for both outputs and groups. For N groups with K triggers, `extra_histories` is 4(N + K) beyond the 16 states of A per group. Computing B in full for all groups would require 8N additional histories.

## Gauge sensitivity

Run `python ../Additional_Analyses/gauge_sensitivity.py` to read the oriented moments and the above-ground slopes in `results/midas`. The program checks the unscaled errors against `Coupling/gauge_summary.csv`. For the primary stress exponent it uses all embedded gauges at nine targets and then the absolute gauge maximum at each target. Predictions F and U stay fixed as the observed vector O is multiplied by a common positive factor. In `gauge_sensitivity.csv`, `tie_factor` is (‖F‖² − ‖U‖²) / [2 O·(F − U)]. The scenario `common_factor` uses the reciprocal absolute slope of observed versus static moment above ground. Its application below ground is hypothetical. Errors are percentages normalised by the largest absolute observation after scaling.

Run `python ../Additional_Analyses/gauge_depth.py` for the embedded peak locations at the primary exponent. The program reads `results/midas/moment_predictions_oriented.csv` and `reference/midas_transfer/metadata.csv` and checks the original peak values and locations against `Coupling/gauge_peaks.csv`. The two model codes M0 and M1 correspond to Frozen and Updated. Test M1 is a separate identifier. For each of tests M1, M3, M7, M9 and M10 there are nine targets and two predictions per target.

In `gauge_depth.csv`, depth is positive below the mudline at prototype scale. The program finds the maximum absolute moment over the same embedded gauges for observations and each prediction. A hit requires the same gauge. The absolute difference between the two depths gives `depth_error_m`. Dividing by the embedment length L for that test gives `depth_error_over_L`. The means in `gauge_depth_summary.csv` average each measure over targets. The row for all tests pools 45 targets for each model.

A common positive gain preserves the gauge ordering. For the largest and second largest observed magnitudes a and b, gains 1 − g and 1 + g give a tie at g = (a − b)/(a + b). The field `tie_gain_pct` gives 100g. Each count gives the number of observed pairs with 100g at or below the indicated percentage (0.2% or 0.5%). Both model rows use the same observations. In a separate sensitivity calculation the gains at 0.90 and 1.35 m in test M3 are 0.998 and 1.002, respectively, at all nine targets. All other gains are one. Columns beginning with `scaled_` use the new observed maximum over all embedded gauges with fixed predictions. These scenarios provide no estimate of instrument uncertainty.

## Figure 5

At the MATLAB prompt in `Computation`, use `addpath('../Additional_Analyses')` and `Figure_05(fileparts(pwd),pwd)`. The function reads `Coupling/cases.csv`, `Coupling/sand_extension.csv`, `../Additional_Analyses/factorial.csv` and `../Additional_Analyses/threshold.csv`. The two threshold panels select seven load fractions from 0.484 through 0.490, the quadrature peak, 40 elements, ten levels and tolerance 10⁻⁷. The output formats are FIG, PDF, EMF and SVG. The command `python reproduce.py figures` places these files in `Figures/figures/main/sand_coupling`.

## Paired shifts and transition intervals

From `Computation`, run `python ../Additional_Analyses/paired_shifts.py` after generating `archive.csv` and the state tables. The program averages 24 orders for each grouping in the initial, threshold, diameter and interpolated series. In `rank_detail.csv` the fields `R00`, `R10`, `R01` and `R11` contain dimensionless estimates −Rᵢⱼ/d_A. The field `four` uses the average of the first and last estimates. The signed quantities with suffix `_Nm` are in N m. Both absolute percentages use the sum of absolute A allocations. The four additional responses also give s_B = s_A + (ε₁ + ε₂ − ε₁₃ − ε₁₄)/6. The difference from the directly computed sum is `sB_error_Nm`. In `mesh_ranking.csv` the full ratios at 80 and 160 elements are paired at identical loads and peak definitions. The column `delta_four` gives the absolute four-state error at 80 elements.

Each of the 700 rows in `peak_comparison.csv` gives both four-state estimates for one peak output. With base mask b = 4u + 8v and Q[j] the response at five-bit mask j, define Uᵤᵥ = Q[b + 1] − Q[b + 18] under A and Gᵤᵥ = Q[b + 17] − Q[b + 2] under B. Then Rᵤᵥ = Gᵤᵥ − Uᵤᵥ. The program checks the weighted sums of U and G against the signed gaps obtained from the 24 orders. The weights at 00, 10, 01 and 11 are 1/3, 1/6, 1/6 and 1/3, respectively. The two estimates use the same four new responses at base masks 0 and 12.

| Field | Estimate of d_B | Estimate of Ψ |
| --- | --- | --- |
| `four` | d_A + (R₀₀ + R₁₁)/2 | −(R₀₀ + R₁₁)/(2d_A) |
| `direct` | (G₀₀ + G₁₁)/2 | 1 − (G₀₀ + G₁₁)/(2d_A) |

The direct estimate of d_B minus the exact gap equals (G₁₁ − G₁₀ − G₀₁ + G₀₀)/6. Subtracting the direct estimate from the shift-based estimate of d_B gives d_A − (U₀₀ + U₁₁)/2, available from A alone. Both estimates can use the exact distributed sum from the same four new responses.

`strategy.csv` uses a separate maximum absolute ratio error over the 172 initial outputs for each method. For N groups, c initial mixed states and K groups triggering completion, `extra` = cN + (8 − c)K and `total` = 16N + `extra`. The full calculation costs 24N histories. The `targeted` set comprises 180 outputs from the ten-level sweeps. The `diameter` set comprises 336 outputs. The eight half-load repeats (`repeat`) and four outputs at the interpolated load (`special`) remain separate. If the absolute distance of either estimated ratio from unity is at most the method’s threshold, both peaks use the completed B states. The columns `miss_n` and `remaining_miss` count output errors before and after completion. The column `triggered` counts groups. These are retrospective counts from stored solutions.

`B_gap_pct_of_peak` in `peak_comparison.csv` is the absolute difference between the magnitudes of the p and m contributions under B divided by the fully updated peak and multiplied by 100. In `peak_comparison_summary.csv`, `gap_below_0p01pct` counts values strictly below 0.01%. The first-channel masks follow the leading absolute contribution under each grouping. The joint mask is 19. `joint_better_on_flips` counts reversals for which the joint update has strictly smaller absolute relative error than both first-channel updates. The other reversals are identified by path. At ±5%, both peak definitions give 60 such improvements in 61 reversals. For P1_plus_30 the A first-channel update has the smallest error.

`brackets.csv` lists adjacent load fractions at the first transition from Ψ ≤ 1 to Ψ > 1. The linear estimate interpolates Ψ between those values. `paired_curves.csv` compares diameter reduction with enlargement (`minus`) or relative density 0.80 with 0.60 (`dense`) at the same geometry, load fraction, peak definition and remaining factor. Each difference takes `curve_1` minus `curve_0`. The gap and shift differences are in percentage points. Selecting `gauss` and load fractions from 0.50 to 0.75 inclusive gives 44 comparisons per contrast across the transition region.

## Partial updates and peak resolution

`partial_response.py` compares the frozen, leading-channel, joint, T1, FRC1 and FRC2 responses on the same 54 paths and 45 in-range paths. In `update_methods.csv` the inclusive error thresholds are 1% for displacement and 0.1% for the sampled peak. In `fixed_updates.csv` the five-bit masks 0, 18, 17 and 19 represent frozen, A moment, B force and joint updates against mask 31. `smaller_than_joint` counts strictly smaller errors. In `mesh_update.csv` the four-bit masks 3 and 15 are compared on each mesh with a tolerance of 10⁻⁷. Membership of the two path sets is fixed from `local_updates.csv`.

From `Computation` run `python reproduce.py resolution` for S1_G1_H3_D1. The MATLAB function `peak_resolution.m` solves masks 3 and 15 with 40 load levels including zero. It attempts 40, 60, 80, 120, 160, 240 and 320 elements at both 10⁻⁹ and 10⁻⁷. A failed Newton line search ends the current pair. Only complete pairs enter the peak comparison. At 10⁻⁹ both masks converge for 40 and 60 elements. At 10⁻⁷ both converge through 240 elements. The two overlapping meshes isolate the effect of tolerance. The mesh comparison uses the common 10⁻⁷ tolerance. `peak_resolution.csv` gives the responses, peak locations, maximum relative residual over load levels and final equilibrium imbalances. The response range flag tests |v|/D ≤ 0.10 at the last load for each mask. `mesh_probe.csv` gives same-mesh percentage errors for both peak definitions.

## MIDAS displacements, rotations and crossing loads

`screening_response.py` writes `physical.csv`. The field `paired` counts targets with both an observation and a prediction from the specified model. Each normalised root mean square error uses the largest absolute observation of that quantity among the nine targets and is expressed as a percentage. `max_LVDT_updated_pct` gives the larger of the two updated-model sensor errors for the test on both rows.

The observed section angle is H/(0.50 GA) minus the recorded rotation in radians, with G = E/[2(1 + 0.30)] and A the steel area. The input field `GA_N` includes the factor 0.50. The first upward crossing of unity by max(|v|/0.2 m, |θ|/0.5°) is interpolated linearly between adjacent records in the initial loading segment for observations and between adjacent targets for predictions. Both loads are divided by the observed initial peak force. The bias is 100 times the predicted-to-observed crossing load ratio minus 100. A blank crossing indicates an unavailable prediction or no crossing within the predicted targets.

## Figure S24

From `Computation`, enter `addpath('../Additional_Analyses')` and `Figure_S24(fileparts(pwd),pwd)` at the MATLAB prompt to write FIG, PDF, EMF and SVG files to the current directory. The full command `python reproduce.py figures` writes these files to `Figures/figures/supplementary/rank_transition`.

All panels show the full shift ratio for the quadrature peak. Panels (a) and (b) use the 168 rows of `diameter_ranking.csv` with 40 elements, 40 load levels and a tolerance of 10⁻⁸. Panels (c) and (d) use the 54 rows of `threshold.csv` for S2_G3_H2_D1 and S3_G2_H2_D1 at 40, 80 and 160 elements with ten load levels and a tolerance of 10⁻⁷. Their load fractions are 0.480, 0.484 through 0.490 in steps of 0.001 and 0.495.

## Figure S25

From `Computation`, enter `addpath('../Additional_Analyses')` and `Figure_S25(fileparts(pwd),pwd)` at the MATLAB prompt. The command `python reproduce.py figures` writes FIG, PDF, EMF and SVG files to `Figures/figures/supplementary/load_brackets`.

The function reads `diameter_states.csv` and `diameter_ranking.csv`. For each curve it verifies that the sampled and elementwise peaks yield the same adjacent paths at the first reversal. Panel (a) gives their load fractions and panel (b) their applied horizontal forces in MN. The values can also be read from `load_brackets.csv`.
