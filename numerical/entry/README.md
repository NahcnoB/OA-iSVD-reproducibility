# Pressure response at seven isolated conversions

Section 8.4 compares full-order pressure maps immediately after an isolated change in the representation of the temporal modes. A single correction reduced the error relative to uncorrected conversion at all seven prefixes. The median reduction was 59.13%. Simply retaining the existing state gave a similar error. The correction improved on retention at one prefix, with 140 columns.

## Read the numerical records

Run the commands below from the numerical supplement root, which contains both `entry/` and `shear/`. The report needs only the Python 3.11 standard library and the two CSV files in this directory.

~~~sh
python3 -B entry/report.py
~~~

The seven prefixes contain 80 through 200 columns in steps of 20, all from one cylinder wake. Each prefix starts from the same 32-column initialization and follows set II, schedule 1 up to that point. The driver inspects copies of the current state before another column is appended. Only the original stream advances.

| Label | State at the current prefix |
|---|---|
| B | Batch DGESDD on the same velocity columns |
| H | Retain the current H state of OA-iSVD with its preceding schedule |
| R | Convert the copy to R without correction |
| N | Apply one Newton–Schulz step to the spatial rotation of the copy, then convert to R |

At 200 columns the factors for H here match those used for the `oa` column of [the terminal wake calculation](../shear/wake_records/curves.csv). The `H` column of that file refers to a different run that held H fixed. The normal guard would have blocked the seven conversions. All 21 H, R and N copies met the five output checks. The batch comparator B exceeded the 10⁻¹⁰ singular-value tolerance at six prefixes. It met that tolerance at 120 columns.

[reference.csv](reference.csv) gives the dimensionless relative spectral errors in B, H, R and N. Multiply these four columns by 10⁹ to obtain the scale used in the article. The ratios use the original values before rounding. Each field ending in `_batch` uses the binary64 batch map as the comparator and its norm as the denominator. The `_logged` fields preserve the corresponding `map_batch` discrepancies in the archived `pressure.csv`. Ratios are formed within each prefix before taking the median. The median N/R was 0.40875 with the higher-precision reference and 0.84555 with the binary64 batch comparator. The median H/R was 0.40823 with the higher-precision reference. N/H ranged from 0.99202 to 1.01135.

[cholesky.csv](cholesky.csv) lists the second calculation of each error and its absolute relative difference from the first. The report checks the 28 differences, recalculates the ratios by both routes and prints their ranges and medians. These overlapping prefixes describe one record. The comparison addresses full-order map error at conversion. It gives no test of later updates, truncated maps or pressure prediction on new samples.

## Regenerate all states and both error calculations

Use the authors' [OA-iSVD v1.0.0 archive](https://doi.org/10.5281/zenodo.25681139) or the [matching revision](https://github.com/NahcnoB/OA-iSVD-reproducibility/tree/8a5521708c7ce58165ae799aa1e922b3ec885f2b). Set `ARCHIVE` to the extracted directory containing `regenerate_cfd.py` and `reproduction/`. Follow `SOURCES.md` in that archive for M. Raissi's [original PINNs cylinder wake](https://github.com/maziarraissi/PINNs/blob/932f50a2d8ef4e80d1456bbae6887a73ff5166ef/main/Data/cylinder_nektar_wake.mat). Set `WAKE_MAT` to that file, with SHA-256 digest `99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0`. Respect the provider's terms. Raw data, modal arrays and binaries are excluded from this supplement.

Use the Apple silicon environment in the [main instructions](../README.md) with Accelerate, Apple Clang, the macOS SDK, Homebrew libomp, GMP and MPFR. The recorded calculation used Python 3.11.15, NumPy 2.4.6 and SciPy 1.17.1 with a single computational thread. Keep assertions enabled. Substitute the two input paths and a new output path outside both source trees. Allow several minutes and at least 1 GB of scratch space. The driver runs locally without downloads or installation.

~~~sh
python3 -Bu entry/run.py ARCHIVE WAKE_MAT NEW_OUTPUT
python3 -B entry/report.py NEW_OUTPUT
~~~

For the [spatial contribution check](../entry_terms/README.md), add `--keep-states` to the first command. This retains approximately 216 MiB of local data in `NEW_OUTPUT/states/`. Files such as `80H.bin` follow the layout written by the archive's `entry.cpp`. Each begins with the singular values, the spatial factor and the returned temporal factor in column-major binary64. Eight more square blocks hold diagnostics. The 2850 by 200 column-major `P.bin` has only the spatial mean removed. Each calculation subtracts a separate temporal mean within each prefix.

The driver checks the source manifest, stages the archive's cylinder workflow in a temporary directory, regenerates the reference spectrum and runs the original `reproduction/work/experiments/rev4/pressure/build.sh` there. It checks the entire diagnostic CSV against the archived digest and compares both terminal B and H factor digests with the recorded ones. The native driver checks performance-core counters and retries a block if necessary. A native block tries up to ten passes. Under competing CPU load the system can reject every pass. For example, add `--core-retries 3` to allow three additional blocks, with a 60 s pause before each. The default is zero additional blocks. The check requires exact agreement of the performance-core and total counters for user time, kernel time, instructions and cycles. No timings enter this comparison. The last verification checks both regenerated CSV files byte for byte. Changes to hardware, compiler or numerical libraries can affect these strict checks.

## Numerical definitions

Let X contain the uncentered velocity samples from the 2850 sites with x/D at most 5, with 5700 rows in total. At each time subtract the spatial mean pressure. Within each prefix subtract the temporal mean at each site to form P′. With all n modes retained, define

~~~
G = XᵀX,   Y = G⁻¹,   K = WΣ⁻¹
M* = P′YXᵀ,   M = P′KUᵀ,   e = ‖M − M*‖₂ / ‖M*‖₂.
~~~

1. [prefixes.py](prefixes.py) uses the signed integer products in [response.py](../shear/response.py) to form G exactly from binary64 X. Starting with the batch factors, Newton refinement computes Y on a grid with 280 fractional bits. The residual is evaluated with integers. The bound n times the largest absolute entry of I − GY was below 3 × 10⁻⁷⁸ at every prefix. The code rounds K to 260 fractional bits and subtracts UKᵀ − XY in integer arithmetic. Thin QR factorizations and a spectral norm in binary64 then give e. The `norm_reference` field records the denominator. The `inverse_residual_bound` and `relative_grid_effect` fields describe the inverse residual and the estimated scale of the inverse and coefficient rounding effects. They exclude errors in the final norm calculation.
2. [prefix_gmp.cpp](prefix_gmp.cpp) starts from exact integer dot products of X and U. It uses 320-bit GMP arithmetic to compute Y by Cholesky factorization. For E = UKᵀ − XY it forms EᵀE = KUᵀUKᵀ − KUᵀXY − YXᵀUKᵀ + Y. It factors this matrix before converting the result to binary64. [prefix_gmp.py](prefix_gmp.py) applies the pressure factor and uses the largest eigenvalue of the reduced product to compute the spectral norm.

Both calculations share the input, regenerated test factors and pressure centering. Their largest relative difference across the 28 errors was below 2.16 × 10⁻¹⁰. At n = 200 the first calculation also checks B and the retained H state against the separate high-precision eigensolution in the terminal wake records.
