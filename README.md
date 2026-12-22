# Monopile response to finite changes in diameter

## Running the calculations

Keep the three directories together. `Computation` contains the model, prepared observations, numerical results and plotting programs. `Additional_Analyses` contains the sand designs, peak rankings, local updates, measurement sensitivity and the programs for Figs. 5 and S24. `Data` contains the source workbooks. Run the commands below in `Computation` in a working copy. Calculations replace the corresponding output tables. The copies distributed with the article can be read directly.

The numerical model uses MATLAB R2024b (24.2.0.2712019, Windows x64). The Python environment uses Python 3.12, NumPy 2.3.5, pandas 3.0.1 and openpyxl 3.1.5. Install the Python dependencies with `python -m pip install -r requirements.txt`. Make the MATLAB executable available on the system path or give the executable after `--matlab`. The optional linear program uses Optimization Toolbox 24.2. Windows supports the EMF export.

To reproduce the additional analyses from the supplied tables using Python alone, run `python reproduce.py additional`. This command rebuilds the rankings, paired curve contrasts, local errors, measurement sensitivity, first crossings and decision counts. It also solves the single interpolated load at two resolutions. Run `python reproduce.py resolution` to solve the two reaction masks for S1_G1_H3_D1 at seven mesh sizes and two residual tolerances in MATLAB. The supplied table contains the eight combinations with paired solutions. The [additional analyses guide](Additional_Analyses/README.md) gives the input tables, definitions and individual commands.

For a small calculation with one clay geometry, two loads and two changes in diameter, enter the following command at the MATLAB prompt.

```matlab
run_project('example')
```

The four paths are written to `results/core/example`. To obtain the summaries from the supplied model outputs and draw the quantitative figures, run the following commands in a terminal.

```text
python reproduce.py summaries
python reproduce.py figures
```

`Figure_Register.csv` links each quantitative figure to its program and output files. `draw_figures.m` writes the graphs under `Figures/figures` and panel data under `Figures/data`. Figs. 5 and S24 read the tables listed in `direct_inputs`. Each path starts from `Computation` and vertical bars separate the paths. In Fig. 5, panels (a) to (d) use `Coupling/cases.csv`, `Coupling/sand_extension.csv` and `../Additional_Analyses/factorial.csv`. Panels (e) and (f) use `../Additional_Analyses/threshold.csv`. To draw only this figure in MATLAB, use `addpath('../Additional_Analyses')` and `Figure_05(fileparts(pwd),pwd)`. Fig. S24 uses `../Additional_Analyses/diameter_ranking.csv` for panels (a) and (b) and `../Additional_Analyses/threshold.csv` for panels (c) and (d). To draw this figure alone, use `addpath('../Additional_Analyses')` and `Figure_S24(fileparts(pwd),pwd)`. The force arrows in Fig. 12 use the signed profiles for S1_G3_H3_D4 in `results/signed_reactions`.

For a fresh calculation of the numerical and experimental comparisons, run `python reproduce.py full`. The full run follows the order in the table, with the additional analyses performed once after all state tables are available. Each stage can also be called with `python reproduce.py STAGE`, replacing `STAGE` with a name from the table. After rerunning a single stage, rerun any dependent calculations and then `summaries`. Plotting is separate.

| Stage | Calculation | Principal outputs relative to Computation |
| --- | --- | --- |
| `prepare` | Read the source records, select the loading intervals and interpolate the observations | `reference/Li2022_SI`, `reference/midas_transfer`, `results/external/laser` |
| `model` | Solve the 108 paths, the four-channel factorial, the alternate sand coupling and the five-factor sand problem | `results/core/formal`, `results/mechanism/formal`, `Coupling` |
| `physical` | Fit the Li and MIDAS scales separately, predict sensor response and evaluate parameter sensitivity | `results/external`, `results/midas`, `sensitivity` |
| `screening` | Solve the 192 candidates, repeat the reference calculations on finer meshes and rank the candidates | `h3/results` |
| `mesh` | Solve the four-channel factorial with 40, 80 and 160 elements and vary load resolution for the near tie | `Order_Sensitivity/Results` |
| `resolution` | Repeat the two-mask peak calculations for S1_G1_H3_D1, also included in `mesh` | `peak_resolution.csv` and `mesh_probe.csv` under `../Additional_Analyses` |
| `summaries` | Calculate prediction errors, order effects, reaction shares, capacity bounds, sensor errors and decisions | `Order_Sensitivity`, `Reaction_Shares`, `Screening_Contrasts`, `Observation_Error_Decomposition`, `Coupling`, `h3/results` and the corresponding model directories |
| `extension` | Solve the 32 sand paths, 36 mesh checks, 94 load and resolution combinations and 168 diameter cases | `factorial.csv`, `mesh.csv`, `threshold_states.csv` and `diameter_states.csv` under `../Additional_Analyses` |
| `additional` | Evaluate the rankings, local updates, gauge sensitivity, interpolated load and four-state decision rule | `archive.csv`, `threshold.csv`, `diameter_ranking.csv`, `local_updates.csv`, `gauge_sensitivity.csv`, `interpolated.csv` and `decision_policy.csv` under `../Additional_Analyses` |

Both `summaries` and `extension` finish with the `additional` stage. A standalone `extension` uses the supplied primary and measurement tables. The option `--workers 2` gives the default number of processes for the threshold and diameter sweeps in `extension` and `full`. Values from 1 to 4 are available.

The full calculation contains thousands of nonlinear load histories. Wall-clock times in cost tables depend on the processor, MATLAB session and system load. The model stage writes displacement and rotation states to `results/core/formal/solutions` for profile recovery. The summaries and graphs use the resulting tables. To obtain the optional linear programming extrema after the summaries, enter `addpath('h3/code')` and then `capacity_limits` in MATLAB. These extrema are in `h3/results/formal/capacity_limits.csv`.

## Mechanical model and response measures

The model uses SI units. Depth is positive down the embedded pile. The applied horizontal force is positive and the generalized head moment is −Hh. Section rotation is in radians. Reaction variables in the equilibrium residual have the opposite sign to physical soil actions. The model uses four Gauss points in each of 40 beam elements, 40 load levels including zero and a relative residual tolerance of 10⁻⁹ for the primary numerical calculations. `code/model/pisa_model` defines the beam interpolation, constitutive parameters, consistent tangent and load stepping. `code/core_config.m` gives geometry, loading, step sizes and sensitivity settings. The clay profile in `code/model/soil_profiles` is a graphical extraction of the offshore profile in Fig. 4 of Byrne et al. (2020). The sand profile follows the representative offshore equations of Burd et al. (2020). Full references are given in the article.

In a path identifier, S denotes the soil, G the geometry, H the load fraction index and D the index of the diameter change. Refer to `design_matrix.csv` for dimensions and reference loads. Each beam has its actual diameter throughout the path. The reaction-law diameter varies from the nominal to the actual diameter. The four outputs are head displacement, section rotation, the moment at 0.37L and the largest absolute moment among quadrature points. `Order_Sensitivity/Results` distinguishes this last quantity from the elementwise peak obtained from the two one-sided end values of the linear curvature field. The mesh series uses a relative tolerance of 10⁻⁷. The load-resolution series uses 10⁻⁸.

## Reaction channels and coupling

In `results/mechanism/formal/vertex_responses.csv`, integer mask bits of weights 1, 2, 4 and 8 select the distributed force p, distributed moment m, base force Hb and base moment Mb. A set bit uses the actual diameter. In grouping A the force magnitude within the sand moment law follows the diameter of m. In grouping B it follows the diameter of p. Only the eight mixed masks per sand path on which these settings differ need separate solutions in `Coupling/shared_states.csv`. The clay laws have no such dependence.

The independent NumPy solver `Coupling/sand_extension.py` uses a fifth bit of weight 16 for the force magnitude within m. In `sand_extension.csv`, the columns ending in `mask00` through `mask31` store displacement (u, m) or quadrature peak (M, N m). The allocation is the mean signed change over all 120 orders. Its absolute value divided by the sum of absolute allocations gives the percentage share. Names within 0.001 percentage point of the largest share are listed together. `grouped_states.py` combines the bits as (1,18,4,8), (17,2,4,8) or (19,4,8) and enumerates the corresponding orders for A, B or the joint distributed update.

`Coupling/compare.py` uses the MATLAB states for all four outputs. In `cases.csv`, v, t, F and M denote displacement, rotation, fixed-section moment and quadrature peak. The range flag requires |v|/D ≤ 0.1 at the sampled path states and all vertices of the specified grouping. The columns ending in `omega_B_over_tau_A` give the range of the change in vertex response divided by the stability radius. A value below one certifies an unchanged leading channel. A larger value leaves the ordering unresolved by this criterion. The singleton errors are measured against the fully updated solution.

`../Additional_Analyses/sand_design.py` can also be run directly with `python ../Additional_Analyses/sand_design.py`. Its additional design uses a nominal diameter of 7.5 m, relative density 0.70, two embedment ratios, two load-height ratios, two wall ratios, two load fractions and two diameter changes. These 32 paths use 40 elements, 40 load levels and a relative tolerance of 10⁻⁸. The original sand paths are evaluated with 80 elements, ten load levels and a relative tolerance of 10⁻⁷. The `head`, `gauss` and `element` columns distinguish head displacement and the two peak definitions.

Both `summaries` and `extension` recalculate the contributions and stability radii in [Additional analyses](Additional_Analyses/README.md). The tables cover the interaction terms, stability radii and local update errors. The 15-point sweeps use the same two sand geometries at 40, 80 and 160 elements. The separate 8.5 m design uses two geometries, two densities, two diameter changes and 21 loads. The four-state decision rule uses the maximum absolute ratio error on the 172 archived outputs as an empirical threshold. The decision counts replay stored solutions. The additional design and the 80-element calculations use the relative Euclidean residual norm.

## Observations and screening

The four unchanged Li, Blanc and Thorel workbooks in `../Data/Li/Source_workbooks` accompany the [Mendeley Data dataset](https://doi.org/10.17632/mkmv4mdxxs.2) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Source measurements use prototype units. Workbook 01 supplies the sensor histories. Workbooks 02 and 03 supply the selected force and bending records. Workbook 04 contains derived profiles. `reference/Li_test_metadata.csv` and `sensitivity/reference/Li_sensor_geometry.csv` identify the specimens and sensor positions. The program keeps source worksheet row numbers. Laser 1 of T7 supplies the fitted scale. All-zero channels and invalid model responses remain identifiable in the sensor tables.

The twelve unchanged CSV histories in `reference/midas_source` are from Wang et al., [MIDAS centrifuge dataset](https://doi.org/10.4121/fa710994-f591-453a-b9c8-2759d6cd2f21.v3), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The source and combined histories retain model-scale units. The target tables convert lengths, forces and moments by powers one, two and three of the centrifuge level, respectively, with kN converted to N. MIDAS source row indices are zero-based. In both datasets the nine targets on a loading history are dependent observations.

The MIDAS calibration uses the first five targets of M4 and both LVDTs. The scale is refitted separately for stress exponents of 0.35, 0.50 and 0.65. Model M0 uses the M4 reaction diameter and M1 uses the test diameter. `orient_moments.py` obtains the scalar moment orientation from the above-ground static moment. In `Coupling/gauge_peaks.csv`, peak depth is positive below the mudline. The measured and predicted peaks are maxima over the same finite set of embedded gauges. `gauge_summary.csv` gives the full-profile and gauge-maximum normalized root mean square errors in percent, followed by the signed error at the ninth target. The `exponent` tables summarize sensor errors and decisions, including equal weighting of dates after averaging within a date.

`../Additional_Analyses/gauge_sensitivity.csv` gives the positive observation scale at equal frozen and updated errors for each embedded profile and gauge peak. Predictions stay fixed while all observations for a test are scaled together. The reciprocal absolute above-ground slope is a separate sensitivity scenario.

Joint screening compares the larger of |v|/0.2 m and |θ|/0.5° with one. Equality counts as rejection. The MIDAS observed section angle is the shear term H/GA minus the recorded angle converted from degrees. The tables retain abstentions in the planned set. Comparisons of error rates use common evaluable targets. Each numerical geometry group contains 48 candidates. The two deterministic policies use correction size relative to the margin and the margin alone. The random policies use seeds 1202 through 1221. The timing columns measure computational cost for these policies.

The paired sets in Coupling/exponent_screening.csv require both models to return predictions at the same test, target and exponent. In Coupling/independent_limits.csv the two decision limits vary independently between 75% and 125% of the illustrative values. The 25 combinations per exponent reuse the same 45 pairs.
