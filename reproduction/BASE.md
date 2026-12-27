# Output-aware incremental singular value decomposition

The archive contains the numerical records, analysis programs and selected source code for OA-iSVD. Each requested output contains the complete thin singular value decomposition of the snapshot matrix accumulated to that point. [DATA.md](DATA.md) defines the schedules, units, accuracy tests and comparison groups. The companion `publicplots/` directory provides the figure scripts and plotting arrays separately.

## Verify the numerical tables

Use Python 3.11 with NumPy. The archived tables were checked with NumPy 2.4.6. Run the following command from the directory containing this file, with Python assertions enabled.

~~~sh
python3 -B verify.py
~~~

The verifier also runs check_transfer.py, which checks exact rational examples of the transfer and cancellation identities, the eight conversion comparisons and the 96 distinct output prefixes. Run the figure checks as described in [publicplots/README.md](publicplots/README.md).

The verifier reads the SHA-256 manifest, copies the analysis files to a temporary directory, removes the derived targets there and regenerates them with ten programs. It checks the two continuous experiments, the segment timings, the error analysis, the QR comparison and the paired suffix experiment. It also checks the dimensions and ordering of the archived high-precision reference spectrum. Integer counts and identifiers must agree exactly. When the text representation differs, derived floating-point fields allow a relative difference of 2 × 10⁻¹¹ with zero absolute tolerance. The accuracy thresholds in [DATA.md](DATA.md) are applied separately. A successful run ends with `All recorded-table checks passed.`

This check requires neither the flow fields nor a compiler or network connection. It verifies calculations from stored measurements. It cannot independently regenerate elapsed times or assess errors from raw fields. The manifest covers the numerical package. The SHA-256 digests of the subset retained unchanged from the prospective experiment are checked separately.

## Run the numerical experiments

Use a **fresh working copy** for the following commands. The programs write inputs, caches and new results in place. Keep the original archive for comparison. Each group of commands starts at the archive root in the same shell. Run the table verification on the original copy before regenerating data.

The native examples target Apple Silicon macOS with Apple Clang, Accelerate, the macOS SDK and Homebrew `libomp`. The benchmark used one CPU thread and binary64 arithmetic on an M1 Pro. Some original build flags link system graphics frameworks. The numerical experiments use CPU kernels. The performance-counter checks depend on macOS and may prevent timing on other systems. Install SciPy for the MAT reader. The high-precision reference calculation additionally uses GMP, MPFR and mpmath.

### Synthetic input precision

The directory `work/vortex/recorded` contains two original synthetic velocity arrays. Each row of the file is a snapshot of 8,192 little-endian binary64 values, with the two velocity components in consecutive 64 by 64 grids. Read each file with `numpy.fromfile(path, dtype="<f8").reshape(-1, 2, 64, 64)`. The file for seed 261222 supplies columns 1 through 1,024 for the two main experiments. The file for seed 261227 supplies the additional 512 fields.

Use the stored arrays for roundoff-sensitive comparisons. The generator for the main sequences can be run separately with `(cd work/vortex && python3 -B flow_long.py)`. It generates all 1,536 fields. In a separate test with NumPy 2.4.6 the relative Frobenius difference from the recorded matrix for columns 513 through 1,024 was 9.39e-16. The resulting sample fingerprints changed. The seed alone does not ensure identical floating-point inputs across FFT implementations or runs. The full generator for the 512 additional fields runs with the suffix input builder. The instructions below restore the recorded values after that test.

### Prepare the inputs and run OA-iSVD

Obtain [Ex_5_TR_PIV_Cylinder.zip](https://osf.io/47ftd/) from the [MODULO collection](https://doi.org/10.17605/OSF.IO/5NA4H) and [cylinder_nektar_wake.mat](https://github.com/maziarraissi/PINNs/blob/932f50a2d8ef4e80d1456bbae6887a73ff5166ef/main/Data/cylinder_nektar_wake.mat) from the specified PINNs revision under the terms of each source. Set `PIV` and `WAKE` to the respective absolute file paths. The input builder checks the source digests and reports whether the prepared matrices match the archived digests.

~~~bash
source work/experiments/env.sh
(cd work/experiments/paper &&
 python3 -B prepare_inputs.py "$PIV" "$WAKE" ../../vortex/recorded/vortex_261222.bin &&
 bash build_oa.sh &&
 python3 -B demo.py)
~~~

The example in `paper/oa.cpp` forms all columns of `y.U` and `y.V` and all singular values in `y.s`. It prints the current state, a condition indicator, the right orthogonality defect and a sample fingerprint. Check `paper/verification/demo.txt` for agreement with the 2,332 stored set II requests. A fingerprint samples 17 entries from each of the three arrays. Compiler, FFT and BLAS differences can change these fingerprints. A mismatch requires a fresh numerical error check.

For a separate stream, call `oa snapshots.bin m n OA q1,q2,...` with a column-major little-endian binary64 matrix, `m ≥ n > 32` and a comma-separated list containing one period per append after column 32. The example assumes full column rank. The period counter resets when the period changes. Use a zero period for a final-only output. The final column always produces a result. The fixed controls accept `D`, `H` or `R` in place of `OA`.

### Reproduce the error diagnostics and controls

Run these commands after preparing the inputs. The first pair of scripts extends the PIV record and replays selected intervals in double-double arithmetic. The reference builder prepares cached batch SVD results for the diagnostic and QR drivers. Keep the cache specific to the exact inputs and numerical libraries.

~~~bash
(cd work/experiments/paper && bash extension.sh && bash replay.sh)
(cd work/experiments/cross &&
 sed 's/ trial.cpp / prepare_refs.cpp /' compile.sh > compile_refs.sh &&
 bash compile_refs.sh -DFAIR -o prepare_refs &&
 ./prepare_refs)
(cd work/experiments/rev2 && bash run_diagnostics.sh)
(cd work/experiments/rev2 && python3 -B ablate.py && python3 -B analysis_new.py)
~~~

The replay and diagnostic scripts copy a header to an isolated build directory to observe the projected column. The forced continuation of the cylinder wake deliberately bypasses the usual alarm for diagnosis. The timing comparisons use the original alarm. A fresh QR experiment needs an empty directory alongside `qr/`. The runner checks the archived P1 input and output probes before timing.

~~~bash
(cd work/experiments/rev2 &&
 mkdir qr-fresh &&
 cp qr/{bench.cpp,build.sh,run.py,summarize.py} qr-fresh/ &&
 cd qr-fresh &&
 bash build.sh && python3 -B run.py && python3 -B summarize.py)
~~~

### Repeat the paired suffix experiment

This experiment needs only the PIV archive and the included vortex generator. Compare the printed input digests with [DATA.md](DATA.md). First audit every output, then generate the order and expected fingerprints, then run the timings.

~~~bash
(cd work/experiments/rev3 &&
 python3 -B data/prepare.py "$PIV" &&
 cp ../../vortex/recorded/vortex_261227.bin data/V.bin &&
 bash tests/build.sh -DFAIR -o tests/run &&
 ./tests/run audit 2>verification/audit_counters.log &&
 python3 -B tests/precheck.py &&
 ./tests/run time 2>verification/time_counters.log &&
 python3 -B tests/report.py)
~~~

The fixed protocol and treatment order appear in `tests/protocol.md` and `tests/order.txt`. The driver retains every timed attempt. Use the newly generated `verification/table.csv` to compare local means and paired intervals with the archival values.

### Inspect the initial conversion

After preparing the suffix experiment in a working copy, run `(cd work/experiments/rev3 && bash independent/entry320/reproduce.sh)`. This independent diagnostic stops just before processing field 321. The file `entry.csv` records the two-component products, predicted defects, radii and actual defects for R, N and the coordinate-only branch Z. For Z, the column pi is the value for the original C and centre is the incoming defect v. The columns d_ideal, d_stored and d_returned distinguish exact formation, the product using stored coordinates, and the output rounded in binary64. The four additional checks at 320 for each input do not enter the count of scheduled requests.

### Recompute the wake spectrum

The optional reference program checks the input digest and forms an integer Gram matrix. The independent mpmath calculation uses 70 decimal digits at columns 128 and 200. This step can take substantial time.

~~~bash
mkdir -p work/cyl
cp work/experiments/cross/inputs/C.bin work/cyl/flow.bin
(cd work/reference && bash build.sh && python3 -B multiprecision.py)
~~~

## Scope and availability

The scripts above support local numerical replay and selected new timing experiments. The original continuous and segmented timing campaigns are available as records for reanalysis. Their complete scheduling environment, the external HSSPACK implementation and its integration code are excluded. The example driver reports diagnostics only. Source preparation retained the numerical kernels and removed unused code from several shared headers. The native sources passed syntax checks. In a clean working copy, the demonstration matched the 2,332 stored set II results for the path, column index, temporal defect and probes. The suffix accuracy replay reproduced the records for all 3,072 steps, including the 512 full checks. The original campaigns to measure elapsed time were not rerun for packaging. Performance and bitwise agreement depend on hardware, library versions and system load.

This research copy includes the synthetic vortices. The source wake files, compiled executables and third-party libraries are excluded. Access to external datasets and dependencies is governed by their respective terms. Public release and redistribution permissions remain subject to separate review.
