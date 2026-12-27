# Numerical data and interpretation

All paths below are relative to `work/experiments/` unless indicated otherwise. The directory names `paper`, `rev2` and `rev3` distinguish the continuous experiments, the additional diagnostics and the paired suffix experiment, respectively. Files use decimal numbers with a point. Most CSV files have headers. The headerless exceptions are described below. Frame indices, column counts, repetition numbers and block indices are one-based. A missing or `nan` reference metric at a step without a request has no error interpretation.

## Inputs, outputs and accuracy

The stream starts with a batch SVD of 32 columns. Each subsequent append increases the number of columns `n` by one. A request returns `n` singular triplets, including all spatial and temporal vectors. The matrices contain both velocity components stacked by component, with one snapshot per column. The input builders use little-endian binary64 values. Frame numbers in separate windows refer to their source recording. The column count restarts with each window.

| Case | Spatial dimension | Input in set I | Input in set II |
|---|---:|---|---|
| P | 4,260 | PIV frames 5089–5600 | PIV frames 9729–10240 |
| T | 4,260 | PIV frames 8193–8704 | Unused |
| V | 8,192 | Vortex frames 1–512 | Vortex frames 513–1024 |
| C | 5,700 | Wake frames 1–200 | Same 200 frames |

The PIV windows share a 3 kHz recording. Each field uses the fixed pointwise mean of frames 1–512 for centering. The synthetic vortex sequence uses seed 261222 and the first 1,024 frames from the 1,536-frame calculation in `work/vortex/flow_long.py`. The simulated wake at Reynolds number 100 uses uncentered fields at points satisfying `x/D ≤ 5`. Prepared files for set I are `A.bin`, `T.bin`, `firstV.bin` and `C.bin`. Set II uses `P.bin`, `V.bin` and `C.bin`. The builder writes these files in `cross/inputs/`. The recording rate describes acquisition. It gives no processing deadline in the continuous benchmarks.

The output period `q` counts appends from the start of each block. Each multiple of the period and the final column trigger output. The schedule label follows the input letter.

| Set | Schedule | Appends per block | Successive periods | Requests at 512 columns |
|---|---|---:|---|---:|
| I | A | 80 | 1, 8, 2, 1, 16, 4 | 235 |
| I | B | 80 | 1, 2, 8, 1, 4, 16 | 235 |
| II | 1 | 60 | 1, 2, 4, 3, 2, 3, 1, 4 | 250 |
| II | 2 | 60 | 2, 3, 1, 4, 3, 4, 2, 1 | 250 |
| II | 3 | 60 | 3, 4, 2, 1, 4, 1, 3, 2 | 250 |
| II | 4 | 60 | 4, 1, 3, 2, 1, 2, 4, 3 | 250 |

CA uses the first 168 appends of schedule A, giving 94 requests. C1–C4 use the first four periods of their respective schedules in 36-append blocks and 24 final appends at period 3, giving 83 requests each.

`plain` is OA-iSVD. D updates the explicit factors. H accumulates the spatial rotation in a smaller matrix and maintains the right factor. R recovers the right factor from stored coordinates. The fixed controls use one representation. For an append at period 1, OA-iSVD selects D. At periods of at least four or with final-only output, R is eligible when the current spectral indicator `h = 2⁻⁵² √n κ` is at most 2 × 10⁻¹² and no recovery has locked it out. Otherwise the method uses H. Here `κ` is the ratio of the largest to smallest retained singular value. The screen is specific to the use of R. All experiments require independent checks of returned factors.

| Column | Quantity | Upper limit |
|---|---|---:|
| `x` | Relative Frobenius reconstruction error | 10⁻¹² |
| `u` | Frobenius norm of the spatial Gram matrix minus the identity | 10⁻¹¹ |
| `v` | Frobenius norm of the temporal Gram matrix minus the identity | 10⁻¹¹ |
| `s` | Largest relative error over individual singular values | 10⁻¹⁰ |
| `top` | Frobenius norm of the component of the first six orthonormalized spatial vectors outside the reference subspace, divided by √6 | 10⁻¹¹ |

The reference spatial vectors and the PIV and vortex spectra come from batch DGESDD. The simulated wake uses the high-precision spectrum in `../reference/sigma.csv`. It contains 19,604 values, ordered by prefix `n` from 32 through 200 and descending within each prefix. The program scales the wake velocities by 2⁷⁵ to form integer inner products and converts the rescaled entries through 176-bit arithmetic for a double-double eigensolve. The verifier checks these stored values for completeness, order and positivity. Recomputing them requires the separate MAT source.

## Continuous and segmented measurements

`paper/verification/` contains the main numerical records. Each continuous comparison has 20 paired repetitions per condition. Wall time begins after the initial batch SVD. It includes all intervening updates, monitoring, conversions, requested outputs and release of temporaries. Input loading, acquisition waits, reference computations, full error checks and file output are excluded. These times measure computational work. Arrival-to-result delays require a separate experiment.

| Files | Contents |
|---|---|
| `ab_times.csv`, `ab_audit.csv` | Set I elapsed milliseconds and accuracy records, including 1,504 OA-iSVD requests |
| `cross_times.csv`, `cross_audit.csv` | Set II elapsed seconds and accuracy records, including 2,332 OA-iSVD requests |
| `routes.csv`, `mixed.csv`, `boundary.csv` | Set II state histories, mean block times in milliseconds and fixed-method comparisons |
| `summary.json` | Times in seconds, eligible comparators, savings and paired 95% percentile intervals |
| `emitted.csv`, `matched.csv` | 450 OA-iSVD requests in R and their matched fixed-R prefixes, including 30 with the same history |
| `segment_counters.csv`, `seg_times.csv`, `seg_audit.csv` | Individual timed attempts, reconstructed times in seconds and separate output audits for the segmented comparison |

The continuous PIV and vortex comparison selects the faster eligible fixed H or R by mean whole-stream time within each condition. The algorithm and the reference each contribute their sum of means across conditions. Savings equal 100 times one minus the ratio of these sums. The reference is reselected within each of 20,000 paired bootstrap draws, using seed 2612262119. The savings are 10.09% in set I and 4.73% in set II. Both are retrospective summaries. The inputs and schedules differ between the two sets. The reported results apply to these implementations and conditions.

The segmented comparison uses direct Brand-style rotations, an online implementation using HSSPACK Cauchy kernels and OA-iSVD. The 10,732 timed segment attempts cover 420 complete stream records. Each segment contains 20 appends except the last eight for CA. `lo` and `hi` index appends after initialization. `attempt` starts at one within each segment. The performance filter requires equality of the user time, system time, instruction and cycle counters with their respective performance-core counts. Sum `wall` over accepted attempts within each stream. State copying is recorded separately. Retain the first attempts for a sensitivity check. The direct rotation control exceeded the singular-value limit at 32 of the 94 CA requests. The common aggregate therefore uses the other six conditions. The audit column `source` indicates how the errors were obtained.

## Error and transition diagnostics

- `paper/verification/replay.csv` contains six 60-append intervals from PIV and vortex schedules 4, 3 and 1 starting after columns 32, 92 and 452, respectively. Of the 360 controlled appends, 90 are scheduled requests. Another 168 appends force R on the simulated wake beyond its normal stopping point. Only the diagnostic run follows this forced path.
- `start` is the entry discrepancy. `L` and `A` measure local residuals, `G` their combined contribution and `F` the directly evaluated discrepancy. `sumG` and `budget` include the entry discrepancy once. `E` measures output formation error. `delta` is the independently evaluated right defect. `carrynorm` and `carryerr` describe the propagated discrepancy and its agreement with direct evaluation. `bounds.csv`, `transport.csv`, `example.csv` and `extra.json` collect the bound comparisons. `risk.csv` retains the diagnostic trajectories. These are numerical evaluations without directed rounding.
- `extension.csv` extends P1 by 128 frames through frame 10368. The row at column 512 records the common starting point. There are 32 new requests. `hbefore` and `hafter` refer to the indicator after the append on either side of a possible recovery. The switch at column 541 occurs between requests.
- `rev2/analysis/local.csv` and `interval.csv` record the second replay and the lower and upper estimates at all 528 appends. `angle.csv` has six whitespace-separated fields without a header. They give the case, column count, initial defect, perturbation bound, output defect and lower cosine estimate.
- `switch.csv` records eight PIV or vortex transitions and seven simulated wake trials. `polar.csv` and `sham.csv` contain the correction and control comparisons. `immediate.csv` records the corresponding instantaneous measurements. `control.json` and `new.json` summarize the tests.
- `fields.csv` gives both the residual relative to the input and the difference from the batch rank-six approximation at columns 540 and 544. In `gram.csv`, `tail10_squared` sums the squared entries whose row or column falls in the last ten indices, counting the intersection once. The row and column of the largest absolute entry are one-based. The tables store numerical summaries. The local field and Gram arrays are generated during a fresh replay.
- `rev2/analysis/times.csv` contains 120 accepted timings in seconds for P1 and V1. The three cutoffs 2, 4 and 99 change R eligibility at unchanged output schedules. A cutoff of 99 leaves H at all periods above one in this test. The six `audit*.csv` files contain all appends. Check only `emit = 1` for requested output accuracy. The headerless `counters.csv` prefixes the counter format below with the case, cutoff, mode and exit code. Modes 2, 1 and 0 denote warm-up, audit and timing. Exit code 76 indicates a retry.
- `rev2/qr/` compares OA-iSVD with two-pass incremental orthogonalization followed by DGESDD of the coordinate matrix on each request for P1. There are 20 matched pairs and 250 requests per method per stream. The 85 compressed step files under `raw/` include two audits, two warm-ups and 81 timed attempts, of which 40 were accepted. `attempts.csv`, `orders.csv` and `times.csv` identify the attempts, paired order and accepted measurements. `accuracy.csv`, `maxima.csv`, `blocks.csv`, `pairs.csv` and `results.json` give the numerical and timing comparisons. The QR-to-OA ratio uses the means in seconds and a paired bootstrap with seed 2612262334.

## Paired suffix experiment

`rev3/data/prepare.py` constructs an additional PIV window at frames 6209–6720 and a vortex realization with seed 261227. The PIV recording, governing equations and sampling grids are shared with the earlier experiments. The prepared matrices have the following SHA-256 digests.

~~~text
7f3c98291729e2564000b6964f4fb3581b886c6b64002d3a7c108c23d48edc37  P.bin
674adaf4f1ae551f0012807447cbd05e8d8e786bc216f5d5619e4bf17dbe9bb9  V.bin
~~~

The prefix runs in H through column 320 with no output requests. Each branch receives the same copied state. H stays in H, R follows OA-iSVD and N applies one Newton–Schulz step to the spatial coefficient matrix before eligible conversion. Z changes only the coordinate embedding at conversion and immediately restores the original coefficient matrix. This untimed control checks that the spatial update history matches R.

The timer excludes the prefix, deep copy, log allocation and a preliminary eligibility query. It includes any correction, the ordinary method decision inside each step, conversion, all 192 appends through column 512, full outputs, sampled fingerprints and release of the output arrays. Comparison with the expected fingerprints is outside the timer. `entry` records a portion of the startup cost. The primary timing variable is `wall` in seconds.

`rev3/verification/check.csv` has 3,072 append records across two inputs, two periods and four branches. Each branch has 48 requests at period 4 and 16 at period 12 per input. The 512 audited outputs include the overlapping period-12 subset. `accuracy.json` gives maxima and branch histories. `expected.txt` holds the probes for the three timed branches. `frozen_subset.sha256` records the 15 files retained byte-for-byte from the pre-timing checks, including seven numerical headers and the order file. Other packaged source files and the separately generated matrices fall outside that subset.

`attempt.csv` contains 20 matched triplets for each input and period. All 240 timed attempts passed the counter filter. `time_counters.log` has 12 warm-up rows followed by one row per attempt in execution order. Each headerless record begins with an anonymized process identifier and the quality-of-service value, followed by paired total and performance-core counts for user time, system time, instructions and cycles. The process identifier is set to zero in the archived logs.

`times.json` and `table.csv` report mean times and percentage changes. A contrast AB means 100 times the ratio of mean A time to mean B time minus 100. Negative values favor A. The paired 95% percentile intervals use 20,000 draws within each condition with seed 261227. R takes less mean time than H in all four cases. All four N-versus-R intervals include zero. The number of paired repetitions describes timing variability on one system.

## Recorded synthetic fields and conversion audit

The synthetic matrices in `work/vortex/recorded` contain 1,024 and 512 snapshots for seeds 261222 and 261227, respectively. The manifest identifies their exact bytes. The original wake data must be obtained separately. See the README for shape and order.

The additional audit in `work/experiments/rev3/independent/entry320` is separate from the planned suffix experiment. These are diagnostic computations before column 321, excluded from both the elapsed times and counts of scheduled outputs. The cosine, defects and residuals in entry.csv use the unscaled dimensionless units of the paper.
