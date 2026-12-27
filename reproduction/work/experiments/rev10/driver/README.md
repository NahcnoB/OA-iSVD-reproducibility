# Checked OA-iSVD example

Use this entry point for a numerical replay on Apple Silicon. It requires Python 3.11 or later, Apple Clang with the macOS SDK and Accelerate, and Homebrew libomp. Run from the numerical archive root.

```sh
python3 -B work/experiments/rev10/driver/run.py
```

The example reads frames 513–688 of the included vortex record with seed 261222. It initializes with 32 columns and follows the first 144 appends of set II schedule V1. The intervals are 1, 2 and 4 for 60, 60 and 24 appends. It checks six nonfinite sample pairs, compares every route and condition estimate and all 96 output fingerprints with [the archived monitor](../../rev4/monitor/prefixes.csv), and checks all five accuracy limits against a fresh batch SVD at column 176. Each fingerprint samples 17 entries of each factor. A library or compiler change can alter those exact fingerprints.

## Use another stream

```sh
python3 -B work/experiments/rev10/driver/run.py --input fields.bin --rows 8192 --initial 32 --period 4
```

Supply a headerless little-endian binary64 file with one contiguous group of `--rows` values per snapshot in arrival order. Prepare the same spatial mask and reference field for all columns. The file must contain full column rank data with 7 ≤ initial columns < total columns ≤ rows. The archived reader requires at least seven initial columns for the diagnostics involving modes six and seven. The default initial count is 32. The default period is 4. Period zero requests only the final decomposition. The last column always triggers output.

The driver stages and checks the entire input before the initial SVD. It checks the stored spectrum at each step and the explicit factors on output. These checks do not establish numerical rank or certify orthogonality. The custom run prints one CSV row per append with the request flag, route, fingerprint (zero between requests), condition estimate, repair count and lock state. In [example.cpp](example.cpp), `s` holds the spectrum at each append and `y.U`, `y.s`, `y.V` give the requested thin SVD in column-major order. Consume the arrays in that block or copy them before the next step. Custom runs omit the batch comparison and archive checks.

## Scope of the checks

[run.py](run.py) builds the archived `plain` method with [the defensive guard](../../rev4/kernels/guard.py) in a temporary directory. Either NaN or infinity in either sampled Gram statistic stops the run before taking the maximum, including on a retest. The sampling frequency and the thresholds are unchanged. The example uses one computational thread, leaves the original sources and results unchanged and removes its temporary files. The manuscript timings refer to the original implementation. This example runs no timing trials.
