# Pressure maps in periodic shear flow and in the cylinder wake

For the additional velocity storage tests in Supplementary Section S5, see [the shear candidates and Figure S1](shear_storage/README.md) and [the wake gap and rounding bound](wake_storage/README.md). These checks use the stored matrices and the reference factors generated below. The two tests have different quantifiers. The shear results describe twelve samples. The wake bound covers every entrywise perturbation compatible with one final rounding to binary64.

Sections 6.2, 8.8, S4 and S5. See [sensitivity](sensitivity/README.md) for the two-flow comparison, direct and dual map distances, Table S1 and rounding. Files in records/ cover the shear calculation. The wake_records/ files give the corresponding direct and dual results for the cylinder. The input files and fields are regenerated locally. No velocity or pressure arrays are included.

## Inspect without rerunning

Use the Python standard library to compare the records and check the map-error peaks from the 200-row curves. Run from this directory.

~~~sh
python3 -B compare_records.py
~~~

The two truncations on either side of each cut belong to the same final decomposition. Each peak is the maximum spectral error relative to the rank-matched reference. The alternative temporal factor is the full inverse transpose restricted to the leading columns. Diagnostic thresholds are described in plan.md. They were chosen after inspection of the wake. The later prefix validation and singular value substitution are additional checks prompted by the failure of the singular value tolerance. A failure of any decomposition test precludes claiming a speed advantage under a common accuracy requirement.

## Full replay on Apple Silicon

Follow the environment instructions in the parent README. Use Python 3.11 with h5py in addition to the reference dependencies. The original OA-iSVD code must be available at revision 8a5521708c7ce58165ae799aa1e922b3ec885f2b. Use new output directories outside the numerical supplement and code archive.

~~~sh
python3 -Bu reproduce.py /path/to/OA-iSVD-reproducibility /path/to/shear_flow_Reynolds_1e4_Schmidt_1e0.hdf5 ../../shear-results
python3 -Bu wake_check.py /path/to/OA-iSVD-reproducibility /path/to/cylinder_nektar_wake.mat ../../wake-dual-results
~~~

To retrieve the pinned public HDF5 file automatically, use --download instead of the HDF5 path in the first command. The driver streams the 1,694,498,816-byte file to temporary storage with curl, verifies SHA-256 before opening and removes only that temporary download after extracting the input. The two scripts expect the source and parent files to stay together. No second installation of the archived code is needed.

The first script computes all four decompositions, the exact Gram matrix and 70-digit eigensolution, the direct and dual errors, and the control with substituted singular values. It also checks all 83 requested spectra independently at two precisions, tests representative dense error matrices against the QR calculation and generates Shear.pdf and ShearFields.pdf (Figs. 13 and 14). It compares 19 records to the accompanying copies. The second script recomputes the wake calculation for Table 11 and compares six records. Checksums of files and exact printed values refer to the original software stack. BLAS and compiler changes may alter roundoff. No online timing result is generated here. The startup and prefix checks are offline.

| File under records/ | Purpose |
|---|---|
| input.json | Input URL, source and transformed hashes, dimensions, time and centering checks |
| factors/ | Archived driver inputs and route logs. requests.csv uses a batch baseline. Use prefix/errors.csv for high-precision comparisons. |
| residuals.json | Relative eigenpair residuals and normalization |
| curves.csv | Four direct and four dual errors at every rank |
| peaks.csv and response_checks.csv | Signed-field evaluation, dual and operator norm checks |
| summary.csv, quality.csv, targets.csv | Peak statistics, final decomposition tests and first reconstruction ranks |
| modes.csv | Componentwise singular value errors, pressure residuals and weights |
| spectrum_control.csv | Direct response errors with reference singular values, retaining the original vectors |
| prefix/ | Independent 192-bit and reversed 256-bit reference spectra, errors and summary |

## Data credit

Rudy Morel, Periodic shear flow, The Well, Flatiron Institute, [pinned data card](https://huggingface.co/datasets/polymathic-ai/shear_flow/blob/1bca59aef4f2167f1d07d875ace6ea8c646d7cce/README.md), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The simulations used Dedalus (Burns et al., doi:10.1103/PhysRevResearch.2.023068). Collection paper by Ohana et al., doi:10.52202/079017-1430. We used the first trajectory, 200 frames of the 256 by 512 stored grid, averaged 8 by 8 blocks, centered pressure and computed decompositions and response maps. The v1.0 data card warns of repeated initial conditions across splits. This analysis uses no training and makes no claim about prediction on a disjoint test set.

## Checks on the five-page supplement

Run from the top of this numerical supplement after the shear replay. OA_ROOT is the root directory of the OA-iSVD code archive at revision 8a5521708c7ce58165ae799aa1e922b3ec885f2b. SHEAR_RESULTS contains X.bin, P.bin, the four binary factors, high.npz, coefficients.txt and curves.csv.

~~~sh
python3 -B shear/compact_audit.py OA_ROOT .
python3 -Bu shear/independent_shear.py SHEAR_RESULTS NEW_CSV
~~~

The first script checks the distinction between the forced secular and DGESDD trajectories, the trial counts, accepted time differences and low-order principal angles. The cutoff trials saved performance counters for rejected attempts but no elapsed times. A first-pass pair requires both methods to pass on their first attempt at the same repetition. These subsets are small and conditional. A triplet also requires the third method to pass on its first attempt.

The second script runs on macOS with Homebrew GMP and MPFR using the existing independent/exact_gmp.cpp code. It shares the stored fields, factors and reference coefficients with response.py. It evaluates the difference as F0 times the spatial difference transposed plus the change in F times the computed spatial basis transposed, with F equal to centered pressure times the temporal basis divided by singular values. It uses GMP products, MPFR rounding, and the largest eigenvalue of a reduced symmetric product. The primary code places the spatial reference in the other term and uses a reduced SVD. This comparison checks four direct maps at all 200 cutoffs. It does not validate an independent eigensolution. The reference run is in independent_shear.csv. The last column is the absolute difference between the ratio of the two errors and one. Small machine-dependent differences are expected.
