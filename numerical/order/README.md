# Spatial row order at the eight Set II conversions

This retrospective sensitivity check changes only the spatial order in the two stored Set II matrices. The two inputs are the measured wake P at frames 9729–10240 and the translating vortices V at frames 513–1024. Each order uses the same velocity components, 512 snapshots, 32-column starting decomposition, solver seed 1226, structured core solver and four 60-append block schedules. The starting decomposition is recomputed for each ordered matrix. The calculation stops at the relevant H-to-R conversion before the next append. No correction is applied.

| Schedule | Successive request intervals | Last column before entry |
|---|---|---:|
| 1 | 1, 2, 4, 3, 2, 3, 1, 4 | 152 |
| 2 | 2, 3, 1, 4, 3, 4, 2, 1 | 332 |
| 3 | 3, 4, 2, 1, 4, 1, 3, 2 | 92 |
| 4 | 4, 1, 3, 2, 1, 2, 4, 3 | 392 |

## Reproduce the check

Use Python 3.11, NumPy 2.4.6, macOS on Apple silicon, Apple clang, Accelerate and libomp. The run uses one CPU thread. The driver uses Homebrew to find libomp. Alternatively, set `LIBOMP_PREFIX` to the installation prefix. Use the [original archive](https://doi.org/10.5281/zenodo.25681139) at [revision 8a5521708c7c](https://github.com/NahcnoB/OA-iSVD-reproducibility/tree/8a5521708c7ce58165ae799aa1e922b3ec885f2b). The archive root contains `reproduction/` and `inputs/`. Supply the unmodified PIV ZIP file specified in the archive instructions. The driver verifies that ZIP, subtracts the pointwise mean of frames 1–512, uses the second part of the recorded seed-261222 vortex matrix and checks both prepared inputs against their original hashes.

Run the following from the directory containing `order.py`, `summarize.py` and `replay.cpp`. Select a new directory for the results.

```sh
python3 -Bu order.py ARCHIVE PIV_ZIP NEW_OUTPUT
```

The output directory must be outside the archive and code directories. The driver verifies the source hashes and uses the archived CPU headers, the extra diagnostic copy of the projection vector from `rev2/run_diagnostics.sh`, the original `rev2/physical.cpp` evaluation and the direct-update safeguards enabled with `-DFAIR`. It checks the original order against eight rows of `switch.csv`, 1,680 route choices and 940 sampled output fingerprints and condition estimates. An output fingerprint samples entries of the three factors. It does not compare every entry. Each conversion is evaluated on a copy of the last H state, immediately after forming the R coordinates and before rounding the returned temporal basis.

For each seed from 8101 through 8120, initialize `numpy.random.default_rng(seed)` separately for m = 4260 and m = 8192. Apply `permutation(m)` once to all columns of each matrix. All four schedules share that order. The driver verifies that undoing each permutation restores every stored input bit. It checks the schedule, routes, requests and absence of repairs through each conversion. The factors and their fingerprints may change with row order.

## Read the records

- `conversions.csv` gives the eight original and 160 reordered cases. The original order is excluded from all reordered summaries. The relative difference is |d − π| / d. Columns ending in `_pct` are percentages. The column `signed_rel_pct` uses d − π. The radius uses measured j_Z. The spatial-only and temporal-only columns retain one of the two Gram terms. The estimate without alignment uses the square root of the sum of their squared norms.
- `groups.csv` gives distributions over the original and reordered cases, then over each reordered input and schedule. Quantiles use linear interpolation. Counts compare unrounded differences directly with 1%. The threshold summarizes the original report. It is not a prospective criterion or a significance test.
- `orders.csv` aggregates each set of eight comparisons. `inputs.csv` records SHA-256 values for the original files, permutations as little-endian signed 64-bit integers, and reordered files.
- Each replay also writes raw entry and step records. In these entry records `p0` is π, `d` is the defect before output rounding, `j` is j_Z and `e` is the separate output rounding norm. To repeat the summaries from those files run `python3 -B summarize.py NEW_OUTPUT`.

The observations share snapshots, initializations and solver choices. Counts describe the selected finite set of row orders and cannot be treated as probabilities over independent flows. There are no timing comparisons or 96-output trajectories in this test.

The four CSV files distributed here contain numerical summaries and digests. The replay creates additional raw records in the new output directory, checks the four summaries against these files and discards the temporary input matrices. The equality checks target the original environment. Different libraries or hardware can change the rounding history.
