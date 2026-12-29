# Sensitivity of the pressure maps and temporal modes

Run these commands from the root of the extracted numerical supplement. The first uses only the Python standard library. The other two use Python 3.11, NumPy, SciPy and, for the storage check, h5py. Use the single-thread settings in the main README. Keep assertions enabled.

~~~sh
python3 -B shear/sensitivity/two_records.py
python3 -B shear/sensitivity/map_distance.py "$WAKE_RESULTS" "$SHEAR_RESULTS"
python3 -B shear/sensitivity/storage_check.py "$SHEAR_HDF5" "$SHEAR_RESULTS"
~~~

Set WAKE_RESULTS and SHEAR_RESULTS to the output directories of `shear/wake_check.py` and `shear/reproduce.py`, respectively. Set SHEAR_HDF5 to the original HDF5 file identified in `shear/records/input.json`. Keep a local copy for the last command. The data and replay instructions are in `shear/README.md`.

Each command checks its saved records. Add `--output DIR` to write a fresh copy to a separate directory before comparing. Comparisons use the reference software stack. Changes in floating-point libraries may affect the last digits, residuals and weak singular vectors.

## Two records and four decompositions

`two_records.py` reads the two 200-rank curves and final factor checks in `shear/wake_records` and `shear/records`. Each row of `two_records.csv` uses the first maximum of the direct relative error for that method. The three letters in ABC report the original criteria in order.

* A places the peak among the five smallest relative gaps.
* B requires the dual error to retain at least 90% of the direct error.
* C requires the error to fall by a factor of at least three at the next rank.

The columns starting with minimum_gap_cut refer to the minimum gap or the five smallest gaps. The isolated-pair expression and observed successor ratio both use the minimum gap. The final factor checks are separate. For each method, failed_sigma_count counts singular values with relative error above 1e-10 among all 200. failed_sigma_in_retained counts those through the peak rank. The script uses the individual indices in `map_distance.csv` and checks totals against both quality tables and the individual shear errors against `modes.csv`.

`wake_permutations.csv` summarizes the eight OA permutations in `data/reorder.csv`. The comparison uses the same record in different row orders.

## Distance between direct and dual maps

`map_distance.py` recomputes the singular value errors from the factors and the two parts of the reference singular values. It solves WᵀD = WᵀW − I for all 200 columns before restricting D to the first k columns. Integer products give the Gram defect. Two digit widths, a two-term expansion and two norm evaluations check the calculation.

In `map_distance.csv`, distance_over_direct_error divides the spectral distance between the two maps by the direct error at the same rank. This ratio bounds the fractional change in the error norm. The observed ratio of error norms is dual_error_over_direct_error. The added reference term has norm ‖P w₀,ₖ₊₁‖₂ / σ₀,ₖ₊₁. Its ratio to the direct error measures the change in the reference map when k increases by one. A second evaluation uses the integer coefficients scaled by 2¹⁸⁰ in `coefficients.txt`. All ranks and singular value indices start at one.

## Rounding of the shear velocities

`storage_check.py` starts with the stored velocities represented in binary64. It targets a joint 45-degree rotation of modes 139 and 140 before storage. Within each 8 by 8 block the construction uses the same fraction of each component's smaller half-spacing to its binary32 neighbours. It clips that fraction to [−0.95, 0.95]. It checks every bit after rounding the candidate back to binary32 and compares the two matrices formed by averaging before rounding.

`storage_check.json` gives angles in degrees from the original reference right vector. GESVD and GESDD both give about 45 degrees for mode 139. Five scaled Rayleigh iterations in reference coordinates start from the GESDD vectors. The reported residual is ‖KᵀKx − λx‖₂ / λ for that binary64 coordinate calculation. The construction tests what the stored bits determine. It does not estimate the actual rounding error or establish that the second candidate satisfies the flow equations.

## Velocity row order and Table S1

From the root of the numerical supplement, with the archive and completed shear calculation from the previous section, execute

~~~sh
python3 -Bu shear/sensitivity/permute.py "$ARCHIVE" "$SHEAR_RESULTS" "$NEW_OUTPUT"
~~~

Use a new output path outside the code archive and existing results. The shear driver checks the unpermuted control and reruns the original eight seeds on the 4,096 velocity rows using the archived Apple Silicon software environment. The rows of the left factors are restored to the original order before pressure maps are formed. Only direct maps are evaluated for these permutations. The four-method comparison uses the original order.

Compare curves.csv, summary.csv, totals.json and details.json in the new output with the files of the same names here. The first two contain the 200 direct errors per method and order, the peak locations and the ratios at the fixed cut between modes 139 and 140. The last two provide aggregates and numerical checks. Machine-dependent hashes identify the original replay. A terminal peak has no successor or adjacent gap. The corresponding wake data are in data/reorder.csv and order_summary.csv at the root of the numerical supplement. The wake driver is control/permute.py in the main replay sequence.

## Exploratory association over every nonfinal cut

~~~sh
python3 -B shear/sensitivity/rank_association.py NEW_CSV
~~~

Run from the numerical supplement root with a new CSV filename. We calculated Spearman correlations between next_gap and the direct map error at the same rank. Each order has 199 nonfinal ranks and a separate tail comparison at ranks 101 through 199. The printed ranges and medians use the eight permutations, excluding the stored order. The script compares the correlation of ranks with the sum-of-squared-rank-differences formula, checking that there are no ties. The five closest gaps are selected over ranks 1 through 199, while the global peak includes the final rank. These post hoc summaries complement the original A–C criterion. The cuts and permutations are dependent. No independent-sample significance test was used.
