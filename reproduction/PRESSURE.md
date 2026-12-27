# Additional numerical checks for the pressure response

These files accompany *Diagnosing orthogonality loss in incremental singular value decomposition of flow snapshots*. The article distinguishes the signed error replay, the changed-precision experiment on the simulated wake, the pressure reconstruction test with a different solver, and the separate comparisons of elapsed time. R4 and R6 designate groups of archived checks.

## Verify the archived records

Run on a clean extraction with Python 3.11 and NumPy. Keep assertions enabled. The checks use the recorded data, including trials with other work on the machine. Neither script requires the original wake files.

~~~sh
python3 -B verify_R4.py
python3 -B verify_R6.py
~~~

The second check recomputes the first rank to reach each pressure residual target for all methods, reads all 168 temporal Gram defects for each precision variant and recalculates the time summaries. It also reconstructs the ratios and paired intervals from the original 512-snapshot comparison. Direct-map norms in this check come from results.json. Regenerating these norms requires the native simulation data and the code below.

## Repeat the two additional controls

Use a fresh working extraction and complete native.sh and extend.sh as described in README.md. Keep the WAKE variable set to the absolute path of the recorded MAT file. Then run the following commands on the same platform with SciPy available.

~~~sh
(cd work/experiments/rev4/kernels && bash run.sh)
(cd work/experiments/rev6/ranktest && source ../../env.sh && python3 -B rank_curve.py > run.log 2> cores.csv)
(cd work/experiments/rev6/precision && bash run.sh)
~~~

The rank calculation checks the input hash, array order and exact factor files for this platform. It computes a separate curve for batch, OA-iSVD, H and forced recovery with the structured solver. Each uses the first r velocity modes of the original full decomposition. For the dual, inversion precedes restriction to those r columns. The thresholds are illustrative in-sample relative residuals. They measure neither prediction nor cross-validation.

The precision experiment forces recovery for all 168 appends after a 32-column start and uses DGESDD. The base, round and carry traces distinguish binary64, two-component accumulation with a binary64 result, and two-component accumulation with a persistent low component in the spatial rotation. All projections, decompositions and explicit outputs consume the high component only. The intervention can change subsequent floating-point histories. Subtraction on the reference trajectory and a new run are different tests. The scripts save state files locally and recompute low-dimensional spectral norms from thin QR factors. In results.json the Z map is the full coordinate solve.

The warm-up paths write the diagnostic traces. The subsequent twenty accepted pairs alternate order, retain all attempts in times.csv and require performance-core agreement on both members. Each measured interval includes 168 appends, formation of each output and sampled checks. Initialization, logging of the diagnostic traces and analysis are excluded. The timing comparison is specific to this implementation and device. Rebuilding in a working copy overwrites the measurements. Keep the original copy for verification. A change in hardware or libraries can fail the exact probe or hash tests. The historical timings of the direct third-party implementations are archived records.

The check scripts verify the original stored records. After a fresh run, compare the new traces, rank curves and numerical results with the original copy separately. Fresh timing samples will differ.
