# Spectrum and energy rank after each append

This is an untimed, retrospective check of the existing OA-iSVD implementation. The executable calls `Machine("plain")` with the current period. Each stream starts with the same batch SVD at column 32 as in the original experiments. The code reads every stored singular value after each append. It forms explicit factors for the requested outputs and compares their sample fingerprints to the archived set II records.

## Coverage and results

Set II comprises four schedules on each of three matrices. P and V use 480 appends each and C uses 168. The resulting 4,512 updates cover 1,128 distinct input prefixes. They include 2,332 requests and 2,180 steps between requests. The separate CA row uses the same simulated wake in set I, schedule A, with 168 appends and 94 requests. It is excluded from the set II totals. No result here extends to other set I inputs.

The maximum relative singular value error at each step is the largest absolute value of the ratio to the reference minus one. All 4,512 set II steps passed the study limit of 1e-10. The maximum was 5.46e-11 overall and 5.03e-11 between requests. The 90% energy ranks agreed at every step. The CA maximum was 4.96e-11 with all ranks in agreement. Between requests, this audit covers spectra and decisions based on their squares. It does not check the unrequested spatial or temporal modes or measure execution time.

The vortex rank changed at 142 of its 480 successive appends. Each schedule saw the same rank sequence. Across the four schedules, 271 of 920 steps between requests changed rank from the preceding step and 409 differed from the most recently requested rank. For example, at columns 100 through 104 of vortex schedule 3 the ranks were 46, 47, 47, 48 and 48. Only the first and last were requests. The measured wake stayed at rank 3. These are counts for repeated schedules on fixed records. Differences from a held value quantify a potential use for current spectra, without measuring the performance of a competing algorithm.

## Check the tables

In `work/experiments/rev4/monitor` run the following command with Python 3.

~~~sh
python3 -B verify.py
~~~

This requires the adjacent archived `../../paper/verification/{cross,ab}_audit.csv` files and uses only the Python standard library. It checks counters, coverage, request positions, rank consistency, the archived request metrics and the aggregate table. Each set II request must match 17 samples of each of the three factors through its stored fingerprint, as well as the route, condition ratio and spectral error. The set I CA archive contains only the latter three matching fields. A fingerprint tests sampled entries.

## Recompute from matrices

Use a fresh copy of the archive. Prepare the input matrices with `paper/prepare_inputs.py` as described in the archive instructions. The native commands below use macOS, Apple Clang, Accelerate, Homebrew libomp, Python 3 and NumPy. Run them in `work/experiments/rev4/monitor` after setting up the Python environment. They replace the three CSV tables in that copy.

~~~sh
bash replay.sh
python3 -B verify.py --native
~~~

The original audit used the complete batch DGESDD reference cache under `../../cross/refs/{P,V}` for prefixes 33 through 512. Missing batch references are recomputed in `tmp` here. A fresh audit should use an empty cache or one made from the identical matrices on the same numerical libraries. C uses the high precision reference rounded to binary64 in `../../../reference/sigma.csv` in the archive or `../../cross/reference/sigma.csv` in the study workspace. The native verifier checks the input and reference CSV hashes. Library differences may change fingerprints and require a fresh accuracy audit.

The driver uses a single computational thread. The counter interval covers the update loop including the diagnostic writes. The script records every attempt and retries a mixed-core run (status 76). Acceptance requires all four performance-core counters to match process totals. This check does not imply affinity to a particular physical core.

## Read the columns

- `prefixes.csv` gives one row per append. All indices are one-based. The request flag equals one at a requested output. The probe field is zero otherwise. The mode column gives the location of the maximum relative error. The companion archive_error column follows the original cylinder driver's absolute difference divided by the reference, for agreement down to rounding.
- The first rank reaching 90% of the sum of squared singular values is computed separately for OA and the batch reference. Integer scaling of the binary64 values permits exact comparison of ten times the cumulative sum of squares with nine times the total. The cumulative fraction difference compares all ranks, with each fraction rounded to binary64. The margin is the smaller absolute distance to 0.9 at the crossing and at the preceding rank. These tests concern the supplied velocities after the fixed preprocessing.
- `summary.csv` gives group and case totals for all, requested and intervening steps. II includes the 12 set II cases only. PV includes their eight P and V cases. Rank changes compare consecutive steps. Held-rank differences compare intervening steps with the last requested rank, starting with the rank at 32. The comparisons use the batch rank sequence and the common initial SVD.
- `counters.csv` retains process counter pairs for each replay attempt. The accepted numerical streams alone enter the prefix table. No timing results are derived from these replays.
