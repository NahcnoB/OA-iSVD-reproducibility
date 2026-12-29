# Spatial row order after one correction at 320 columns

This retrospective check repeats the two trajectories underlying the 96 outputs of Section 7.4 under 20 spatial row permutations. Each order gives 48 requests on the measured wake and 48 on the translating vortices. The comparison concerns the temporal orthogonality defect of the returned factors after conversion. The separate Set II check in Section 7.3 evaluates an estimate immediately at conversion using different inputs and schedules. Its 1% comparison concerns that estimate.

## Results

For every one of the 1,920 matched requests over the 20 orders, N and Z each gave a smaller temporal defect than R. H gave the smallest defect of all four branches at every request. The ratios below divide the unrounded defects within each request. Brackets give the minimum and maximum.

| Record | Matched requests | N/R median [range] | N/H median [range] | Z/R median |
|---|---:|---:|---:|---:|
| Original order, both inputs | 96 | 0.5110 [0.3139–0.6900] | 1.3193 [1.0444–1.5043] | 0.5092 |
| Reordered measured wake | 960 | 0.4668 [0.3168–0.6525] | 1.2638 [1.0195–1.4859] | 0.4664 |
| Reordered vortices | 960 | 0.5583 [0.3669–0.7061] | 1.3287 [1.0437–1.5212] | 0.5585 |
| Reordered, both inputs | 1,920 | 0.5065 [0.3168–0.7061] | 1.2917 [1.0195–1.5212] | 0.5058 |

The median of the 20 per-order N/R medians was 0.5120, with a range of 0.4584–0.5340. The pooled median of 0.5065 gives equal weight to each matched request. The original order is excluded from both summaries. These observations share two input histories and overlapping prefixes. The counts do not estimate probabilities over independent flows.

## Inspect the supplied records

From this directory, run the following command with Python 3.11 and NumPy. It recomputes six summary tables from the supplied records in temporary storage and compares them byte for byte. This step requires neither input fields nor compilation.

~~~sh
python3 -B summarize.py
~~~

## Replay from the two source inputs

Use the authors' [OA-iSVD v1.0.0 archive](https://doi.org/10.5281/zenodo.25681139) or the [matching revision](https://github.com/NahcnoB/OA-iSVD-reproducibility/tree/8a5521708c7ce58165ae799aa1e922b3ec885f2b). For `ARCHIVE` supply the extracted directory containing `regenerate_piv.py` and `reproduction/`. Follow the archive's `SOURCES.md` for M. A. Mendez's [MODULO cylinder PIV record](https://osf.io/47ftd/). For `PIV_ZIP` use the unmodified `Ex_5_TR_PIV_Cylinder.zip`, version 1. Follow the provider's terms. This directory contains diagnostic records and code. No input fields, modal arrays or compiled binaries are distributed here.

The reference environment used Apple silicon, macOS 26.6.2, Apple Clang 21.0.0, macOS SDK 27.0, Accelerate, libomp 19.1.4, Python 3.11.15 and NumPy 2.4.6. The script locates libomp through Homebrew or the environment variable `LIBOMP_PREFIX`. Keep Python assertions enabled. The native program uses one CPU thread and binary64. No timing trials are run. The driver uses local inputs and performs no downloads or installation.

Choose a **new output directory** outside both the source archive and this code directory. The full replay takes several minutes. Allow 1 GB of scratch space. Run the following command from this directory.

~~~sh
python3 -Bu order.py ARCHIVE PIV_ZIP NEW_OUTPUT
~~~

To check only the original order and the first permutation, use a different new directory.

~~~sh
python3 -Bu order.py ARCHIVE PIV_ZIP QUICK_OUTPUT --quick
~~~

The quick run writes two partial records. The full run checks both complete records and regenerates all six summaries. Use `python3 -B summarize.py NEW_OUTPUT` to check the completed replay again. The equality tests refer to the reference environment. A change of compiler, library or processor may alter the rounding history.

## Procedure

1. The driver uses the archive's `regenerate_piv.py` to prepare the PIV input. P consists of PIV frames 6209–6720 after subtraction of the pointwise mean of frames 1–512, with 4,260 velocity degrees of freedom. V contains the first 512 fields of the archived seed-261227 vortex record, with 8,192 degrees of freedom. The driver checks both prepared matrices by SHA-256. The solver seed is 1226.
2. The driver checks the archived source hashes and compiles [replay.cpp](replay.cpp) against the archived CPU kernels. The common history and correction routines come from `reproduction/work/experiments/rev3/tests/run.cpp`. The driver first reproduces 384 original-order outputs, comparing the route, spectral indicator, sampled output fingerprint and temporal defect with `rev3/verification/check.csv`. A fingerprint samples 17 entries of each of three factors. Agreement covers those samples. The 128 archived branch outputs at q = 12 coincide with a subset of the q = 4 outputs on all five recorded errors and the sampled fingerprints. The new calculation uses q = 4 only.
3. For each seed 8101–8120 initialize `numpy.random.default_rng(seed)` separately for each row count m. Apply `permutation(m)` to the rows of all 512 columns, keeping the same order for every column. Undoing the permutation must restore every input bit. A row permutation preserves the exact velocity Gram matrix while changing floating-point reduction order.
4. For each ordered input recompute the initial 32-column batch SVD. Advance in H through column 320 without requesting modes. Make four copies of this common state. H retains the temporal basis. R converts to temporal recovery without correction. N applies one Newton–Schulz step to the spatial rotation before conversion. Z applies the coordinate correction at conversion and restores the original spatial rotation before subsequent updates.
5. Continue through column 512, requesting the full factors at columns 324, 328, …, 512. Evaluate e_V = ‖WᵀW − I‖_F for the returned temporal factor W using the archived binary64 symmetric rank-k product and Frobenius norm calculation. The row reordering acts on the spatial coordinates only. The 7,680 reordered branch outputs stayed on the prescribed paths and all satisfied e_V ≤ 10⁻¹¹. The maximum was 9.488 × 10⁻¹³ to four significant figures. This check covers the temporal defect and path. The other four accuracy criteria and physical predictions were not reassessed.

## Files

- [outputs.csv](outputs.csv) contains 384 original and 7,680 reordered branch outputs. `case` is P or V, `key` is H, R, N or Z, `n` is the column count, `v` is e_V and `probe` is the sampled fingerprint. `path` is the active representation, `allow` indicates permission to enter recovery, and `h` is the spectral indicator. `nR`, `nH`, `repairs` and `hmax` accumulate update counts, repairs and the maximum indicator since column 320.
- [permutations.csv](permutations.csv) records the SHA-256 digests of each index vector as little-endian signed 64-bit integers and the corresponding permuted binary64 matrix.
- [baseline_paired.csv](baseline_paired.csv) and [paired.csv](paired.csv) align the four branches by input, order and prefix. `N_R` is e_V(N)/e_V(R). `N_lt_R` compares the unrounded values. `H_lt_all` requires strict improvement over each of the other three.
- [pooled.csv](pooled.csv) separates the original and permuted results by input and in aggregate. [by_seed.csv](by_seed.csv) and [seed_medians.csv](seed_medians.csv) give each order's summary and the distribution of per-order medians. [by_prefix.csv](by_prefix.csv) groups all 20 permutations at a fixed prefix of the same input. Quantiles use linear interpolation.
