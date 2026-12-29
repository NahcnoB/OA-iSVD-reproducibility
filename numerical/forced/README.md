# Precision of the spatial rotation product in the cylinder wake

These checks cover the signed pressure-map change in the precision intervention. Start in the **root of the numerical supplement**. Keep Python assertions enabled.

## Inspect the supplied numbers

~~~sh
python3 -B forced/check.py
~~~

This standard-library check reads [results.json](results.json). It verifies the rounded signed errors, finds the first rank meeting each pressure target and recomputes the ratios of relative spectral errors. The three paths start from 32 snapshots and force temporal recovery with DGESDD on all 168 appends. The two recovery safeguards are off. No representation change occurs.

| Path | Spatial rotation product | State passed to the next rotation |
|---|---|---|
| base | Binary64 | Binary64 |
| round | Two components | High component |
| carry | Two components | Both components |

Projection and output use the high component in both modified runs. Each path failed the temporal Gram test at all 168 outputs. The results describe numerical sensitivity in this record. They provide no test of prediction on a new record.

## Regenerate the signed terms and both pressure reconstructions

Use the Apple Silicon environment, trusted archive at revision `8a5521708c7ce58165ae799aa1e922b3ec885f2b` and original cylinder file described in the [parent instructions](../README.md). ARCHIVE is the directory containing regenerate_cfd.py and reproduction/. WAKE_MAT is the path to cylinder_nektar_wake.mat.

~~~sh
python3 -Bu forced/replay.py ARCHIVE WAKE_MAT
~~~

The driver stages the archived sources in temporary storage. It runs the dense diagnostic in rev4/kernels and the three untimed passes in rev6/precision. In both builds it rejects either nonfinite sampled Gram value before taking the maximum. The retest after recovery is unreachable here. No timing trials are run.

The driver checks the archive's trace, ledger and source tables and the three path traces against their SHA-256 entries. It checks the original dense final state against the digest in rev6/precision/results.json. [Additional digests](fingerprints.json) identify the three original state files, the eight final signed contribution matrices and the wake reference. Array digests use binary64 bytes in row-major order. The native state files retain their original column-major blocks. Exact matches depend on the reference software stack.

For each modified run, the driver forms the original map minus the modified map. It compares this change with the contribution from each of the original signed matrices J, L and G in the code. These denote the accumulated spatial rotation term, the small SVD term and the full temporal Gram defect, respectively. The signed errors are spectral norms of differences divided by the norm of the measured change, in percent. A smaller value indicates closer agreement. The calculation uses a common pair of QR reductions. It uses all eight signed terms, including output rounding, to reconstruct G.

At each rank from 1 to 20, `temporal` uses P′ Wᵣ Wᵣᵀ and `map_on_X` uses P′ Wᵣ Σᵣ⁻¹ Uᵣᵀ X. Both measure the relative Frobenius residual against P′. The stored residuals use successive rank-one subtractions. The replay recomputes matrix products and allows an absolute difference of 1e−14. For all three paths and both definitions, the first ranks for 10%, 1%, 0.1% and 0.01% are 5, 9, 15 and 20.

## Include the batch and higher-precision references

If the wake output of [shear/wake_check.py](../shear/README.md) already exists, use its directory as WAKE_DUAL_RESULTS and skip the first command. Otherwise choose a new directory outside the archive and supplement.

~~~sh
python3 -Bu shear/wake_check.py ARCHIVE WAKE_MAT WAKE_DUAL_RESULTS
python3 -Bu forced/replay.py ARCHIVE WAKE_MAT WAKE_DUAL_RESULTS
~~~

The second command includes the entire forced replay. The columns `batch` and `high` in results.json use the binary64 batch map and the higher-precision map, respectively, each at the same rank as the tested map. The calculation shares the reference eigensolution and fixed-point coefficient products with the wake comparison. It tests a second ordering of each map difference against the higher-precision reference at ranks 9, 20 and 200. The final QR reductions and spectral norms use binary64. The rank-200 errors against batch agree with the original binary64 evaluation to within 1e−13 in absolute value.

At rank 200, retaining both components reduced the relative error against the higher-precision map from 7.64621e−6 to 2.43367e−7, a factor of 31.4184. At rank 9 it increased the error. The error fell at 191 of 200 nested ranks, including 11 of the first 20. All ranks use the same final factors of each path.
