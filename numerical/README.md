# Numerical supplement for the pressure response comparisons

## Pressure response during conversion and forced recovery

For Section 8.4 and Table 8, start with [seven prefix comparisons](entry/README.md). The [spatial term check](entry_terms/README.md) uses the same replay with the option to keep the states. It measures the change in the direct pressure map on conversion, before any subsequent updates. For the separate DGESDD precision intervention in Section 8, see the [forced recovery controls](forced/README.md). Those runs start with recovery enabled and have no conversion. They cannot establish the effect of a single correction.

Quick checks from the extracted directory use the Python standard library and the supplied records. Keep assertions enabled.

~~~sh
python3 -B entry/report.py
python3 -B forced/check.py
~~~

The subdirectory instructions distinguish the public archive from these additional files. They specify the input hashes, numerical libraries and build environment for regeneration. No wall times are measured by the two quick checks. The replay tests use the original numerical implementations and are sensitive to hardware and libraries. The timing records in the original archive refer to the configurations tested in the article.

## Finite checks for the update paths

The [set I replay](finite/README.md) compares the original and modified finiteness tests on the six 512-column streams. It also checks historical output fingerprints. The original timed implementation and its archived error measurements are kept separate.

## Row order and temporal orthogonality

For Section 7.3 use [the estimates at eight conversions](order/README.md). For Section 7.4 use [the 96 subsequent outputs of two separate histories](order_later/README.md). Both sensitivity checks permute the rows in 20 ways, using the same permutation for each snapshot of a given input. The tests concern different histories. Neither the number of permutations nor the number of outputs gives the number of independent flow experiments.

## Storage and rank controls

For the additional velocity storage tests in Supplementary Section S5, see [the shear candidates and Figure S1](shear/shear_storage/README.md) and [the wake gap and rounding bound](shear/wake_storage/README.md). These checks use the stored matrices and the reference factors generated below. The two tests have different quantifiers. The shear results describe twelve samples. The wake bound covers every entrywise perturbation compatible with one final rounding to binary64.

For the two-record comparison in Section 8.8, Figs. 13 and 14, Table 11 and Supplementary Sections S4 and S5 including Table S1, see [shear/README.md](shear/README.md). The [additional checks](shear/sensitivity/README.md) cover the joint comparison, map distances, row permutations and the rounding construction. The files at the top level handle the original cylinder analysis below. Use the original code archive at [Zenodo](https://doi.org/10.5281/zenodo.25681139) or the [corresponding revision](https://github.com/NahcnoB/OA-iSVD-reproducibility/tree/8a5521708c7ce58165ae799aa1e922b3ec885f2b).

# Pressure response errors in the simulated cylinder wake

This numerical supplement covers the pressure response curves, spatial errors and the accompanying rank, basis and switching diagnostics. All truncations use the last factors of one uncentered 5700 by 200 velocity matrix. Pressure was centered over the 2850 selected sites at each time, then over the 200 times at each site. The row permutations change only the arithmetic order of the velocity coordinates. The ranks and permutations share one flow record.

## Inspect the numbers on any platform

From this directory, run the following command with Python 3.11 or later. The summary uses only the standard library and the included numerical records. It needs no datasets or compiled libraries.

~~~sh
python3 -B report.py
~~~

The main entries are relative spectral errors of the pressure response map. Each method uses the same reference map at the same retained rank. The calculation measures numerical sensitivity. It does not evaluate pressure prediction on a second record.

| Quantity | Source records |
|---|---|
| All 200 ranks in Fig. 7 | data/all_ranks.csv, columns batch, oa, H |
| Batch error divided by OA-iSVD error in Fig. 8 | data/all_ranks.csv, batch divided by oa, and data/extra.csv, CGS2_DGESDD divided by oa from the first table, and jacobi/data/jacobi.csv, DGEJSV divided by OA |
| Signed fields in Fig. 9 | pressure_fields.py, run by run.py on the original input, produces pressure_fields.npz locally |
| First omitted spatial mode at rank 128 | independent/pair.csv |
| Input restricted to retained, discarded or external spatial directions | independent/spatial_split.csv |
| Sines of the largest principal angles | angles.csv, with inclusive first and last indices |
| Signed temporal projections and pair counts in Table 7 | control/adjacent.csv |
| Replacing the singular values or decomposing the recorded coordinates once | data/true_spectrum.csv and data/redone.csv |
| Eight common row permutations | data/reorder.csv and order_summary.csv |
| Sensitivity to the final column treated directly | data/cuts.csv, columns D32 through D200 |
| Per-rank comparisons and per-method summary | Comparison_200.csv and summary.json |

The CSV files report errors as dimensionless fractions in their original scale. Multiply the relevant entries by 1e9 before comparing with tables printed in units of 1e−9. All rank indices are one-based. The temporal vectors are denoted by W in the error calculations. Some source files use V for the same factor. The label explicit in the extraction code denotes fixed H. The column minimum in Comparison_200.csv considers only batch DGESDD, OA-iSVD and H. A ratio greater than one favors the method in the denominator. The paired median uses a ratio computed separately at each rank.

## Recreate the records from the source data

The native calculation uses the trusted [OA-iSVD v1.0.0 archive](https://doi.org/10.5281/zenodo.25681139), corresponding to [revision 8a5521708c7c](https://github.com/NahcnoB/OA-iSVD-reproducibility/tree/8a5521708c7ce58165ae799aa1e922b3ec885f2b). Use the root containing regenerate_cfd.py and the reproduction directory. Follow SOURCES.md in that archive to obtain the original [cylinder_nektar_wake.mat supplied by M. Raissi](https://github.com/maziarraissi/PINNs/blob/932f50a2d8ef4e80d1456bbae6887a73ff5166ef/main/Data/cylinder_nektar_wake.mat). Its SHA-256 digest is 99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0. The velocity and pressure arrays are regenerated from this file. Follow the terms of the source provider. The package contains no raw fields, singular vectors or native binaries.

The strict replay uses the following reference environment.

- Apple M1 Pro, macOS 26.6.2, Apple command line tools with Apple Clang 21.0.0, macOS SDK 27.0 and Accelerate.
- Homebrew libomp 19.1.4, GMP 6.3.0 and MPFR 4.2.1.
- Python 3.11.15, NumPy 2.4.6 and SciPy 1.17.1 linked to Accelerate, and mpmath 1.3.0.

Keep the input archive separate from this supplement. Choose a new output directory outside both. Allow several GB of temporary space and a few minutes for the calculation. Keep Python assertions enabled. From the directory containing run.py, execute

~~~sh
python3 -Bu run.py /path/to/OA-iSVD-reproducibility /path/to/cylinder_nektar_wake.mat ../wake-results
python3 -B report.py ../wake-results
~~~

The first command stages the archived extraction code in temporary storage and compiles the numerical controls. The driver sets single-thread limits, checks input and factor hashes, verifies the rounded reference spectrum, then regenerates the data tables in an empty working directory. The driver retains the regenerated records and the eight computed spatial error fields with their coordinates locally. Before returning, it compares all 29 generated files byte for byte with the supplied records. The second command summarizes those new files. Its final block always reads the supplied jacobi, control and dual tables. Separate replay commands below regenerate the additional controls. The numerical driver neither installs dependencies nor downloads source data. It makes no timing measurements. The precision intervention with forced temporal recovery and the separate timing analysis are documented in the original archive.

The bitwise checks refer to the specific implementation above. Other versions of the operating system, BLAS, compiler or Python libraries may change the factor hashes, the rounding order or the representation of a number. Inspect the first failing check before interpreting a mismatch. The code uses the archive's staging function and is tied to the cited revision.

## Numerical conventions and limits

The script eigen.py forms the velocity Gram matrix by exact signed integer accumulation and solves its symmetric eigenproblem at 70 decimal digits. It stores the temporal coefficients divided by singular value with 180 fractional bits. The reference spatial modes are represented by the nearest binary64 value and its rounding remainder. The primary computation in scan.py uses the remainder when forming each difference. The final QR reductions and spectral norms use binary64. Small errors reflect differences between computed factorizations of stored fields. They do not give certified error bounds on the underlying flow simulation.

The independent directory checks the map calculation using direct GMP products, MPFR rounding, the alternate ordering of the two difference terms, and a largest-eigenvalue calculation. It shares the input fields and reference coefficients with scan.py. Thus it checks the products and norms without providing a second eigensolution. The columns gain_ratio and single_term_residual in independent/pair.csv refer to the action on one input direction and the residual after approximating that action by one term. The restricted operator norms and component norms in independent/spatial_split.csv and data/*_terms.csv are not additive contributions.

The separate pressure.py calculation in data/comparison.csv retains the earlier eight-rank rounding convention as a sensitivity check. It includes 24 comparisons with the high-precision reference and 16 with batch DGESDD. It rounds the reference spatial vectors to binary64 before subtraction. See independent/audit_previous.csv for the effect of retaining the remainder. Use the full-rank sweep in data/all_ranks.csv for the published rank curves.

In data/cuts.csv, D32 reproduces H, D68 reproduces OA-iSVD on this wake schedule, and D200 uses direct updates throughout. The other columns prescribe different switching positions after the same 32-column initialization. They are retrospective diagnostics. See control/README.md for the two-pass projections, basis controls and signed temporal decomposition.

## Check the rank-128 dual map separately

The additional rank-128 check uses the OA-iSVD factors at column 200. Run it with the same inputs and a separate new output directory.

~~~sh
python3 -Bu dual128.py /path/to/OA-iSVD-reproducibility /path/to/cylinder_nektar_wake.mat ../dual-results
~~~

This command regenerates the reference and final factors and checks one further record, dual/direct_dual.csv, independently of the 29 files checked by run.py. The common denominator is the spectral norm of the higher-precision map at rank 128. The relative errors were 3.1269244144e−9 for the direct map and 3.1267143315e−9 for the dual map. Their ratio, dual divided by direct, was 0.9999328148.

To avoid subtracting two nearly equal temporal factors, dual/compare.py scales the full stored 200 by 200 temporal factor W by 2^110, forms the integer Gram defect with the corresponding squared scale and converts the defect to binary64. It then solves WᵀQ = WᵀW − I for Q = W − W⁻ᵀ before any truncation. The two values of the pressure factor differ by P′QΣ⁻¹. The linear solve, projection and final QR and norm calculations use binary64.

The direct_dual_gap column gives the spectral distance between the two maps divided by the same high-precision reference norm. The triangle_lower column is one minus that relative distance divided by e_direct, a lower bound on the error ratio from the reverse triangle inequality at the displayed precision. Its value of 0.9436058912 is weaker than the observed ratio. This check concerns one rank of one record. It does not establish which map has smaller error elsewhere.


## Additional preconditioned Jacobi comparison for Fig. 8

The optional driver is independent of the main replay and the check at rank 128. Use a separate new output path. The arguments and prerequisites follow the same conventions as for run.py.

~~~sh
python3 -Bu jacobi/jacobi.py ARCHIVE WAKE_MAT NEW_JACOBI_OUTPUT
~~~

The driver regenerates the same reference coefficients and checks the recorded errors for 200 truncations using NumPy 2.4.6 and SciPy 1.17.1. Changing the BLAS or LAPACK implementation can change the comparison. The binary64 call is scipy.linalg.lapack.dgejsv on the original column-major array with joba=4, jobu=0, jobv=0, jobr=1, jobt=0 and jobp=1. The two scale factors returned were one, the status was zero and all 200 singular values were retained. This comparison includes the choice of driver, reduction and library interface. It is not a timing experiment or a claim about the entire class of Jacobi methods.

The extra CSV contains the Jacobi errors as well as OA, H and the original batch errors for comparison. The full temporal Gram defects are recorded in control/controls.csv (column W_gram, including CGS2_DGESDD) and printed during the Jacobi replay (DGEJSV, Frobenius norm 5.56337e-14 on the test machine). Strict inequalities use the stored values before rounding for publication. The run.py command checks the original 29 numerical records. The separate dual128.py and jacobi/jacobi.py commands each check one more CSV. The first twenty ranks span all four pressure reconstruction targets of the article.

## Reproduce Figs. 7, 8 and 9

After run.py completes, run the following from the same directory. Choose an unused output path. The plotting step uses NumPy, Matplotlib, Pillow, ContourPy, Poppler and pdflatex with TikZ and newtx. No commercial plotting software is required.

~~~sh
python3 -B render_pressure.py ../wake-results ../pressure-plots
~~~

Response.pdf uses the 200 direct errors and a view around the close pair. Comparison.pdf uses the regenerated batch and CGS2 errors and the supplied Jacobi table. Use the separate Jacobi driver above to verify that table from scratch. Fields.pdf shows signed responses at ranks 128 and 129 to the same reference spatial vector, with the largest absolute component of that vector fixed positive. The row multipliers are 10^10 and 10^11. The normalized fields in pressure_fields.npz do not include these display multipliers. The chosen sign is conventional. The coordinates and fields must be regenerated locally and are not distributed in this code supplement.

The driver checks an alternative ordering of the matrix products and an evaluation with integer arithmetic on fixed-point coefficients. Both checks share the reference eigensolution, the input direction and the normalization. The script runs in the same temporary directory as the factor calculations. In the strict replay the other 29 records are checked first. The gains in the article compare the Euclidean norms of these eight response vectors within each method. A vector norm at a given input can fall even when an operator norm remains large.

## Display index for the original archive

The index of the original OA-iSVD archive follows its own numbering. The five-page PDF uses a new Supplementary Algorithm S1, Table S1 and Figure S1 sequence. The algorithm corresponds to archived Algorithm 2. The new pressure permutation table and storage figure are reproduced by this package.

| Original numbers in the archive | Corresponding figures or tables in the article, in order |
|---|---|
| Figures 1–8 | 1, conversion control in Section S3, 2, replay checks in Section S2, 10, spectral crossing in Section S3, additional crossing fields in the archive, 11 |
| Figures 9–15 | 12, 6, 3, 4, 5, timing controls in Section S3, 15 |
| Tables 1–8 | 1, 2, 3, 4, 5, 6, output correction in Section S3, replay in Section S2 |
| Tables 9–15 | 9, 10, 12, cutoff controls in Section S3, QR controls in Section S3, 13, 14 |

The headings indicating controls point to summaries. Original diagnostic plots and complete timing records remain indexed in the original archive. The additional rank and basis comparisons are in the numerical records listed above. To reproduce the earlier scope, consult work/experiments/rev10/INDEX.md in the materialized archive.

## Additional checks of Section 8.8

* [Shear response and fixed-pressure reconstruction](shear/shear_storage/README.md) distinguishes the ideal pair rotation, the targeted clipped construction and the twelve untargeted candidates. Only the untargeted candidates enter the reported median map changes.
* [Associations over 199 cuts and over the last 99 nonfinal cuts](shear/sensitivity/README.md) use the eight permuted orders separately.
* [Sampled wake perturbations](shear/wake_samples/README.md) supplement the all-input final-rounding bound with a numerical check on twelve inputs. The guarantee on the angle does not apply to the pressure map.
