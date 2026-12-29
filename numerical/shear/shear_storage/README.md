# Temporal POD subspaces under binary32 velocity storage

How much can the temporal subspaces of a single shear-flow record change when different velocities give exactly the same stored values? The script constructs 12 candidate velocity histories, checks the stored bits and computes the largest principal angle for each leading subspace of dimension 1 through 199.

The candidates share one trajectory. Their perturbations obey the storage constraint alone. They need not satisfy incompressibility, the boundary conditions or the equations of motion. The spread describes sensitivity under the specified sampling rule. It gives no estimate of the actual storage error, the simulation error or the probability of a physical change. The pressure observations stay fixed. The separate scripts below check pressure reconstruction and pressure response.

## Reproduction

Use the public HDF5 file and the completed shear calculation described in the numerical supplement's shear README. Keep a local copy of the HDF5 file. The input is [Rudy Morel, Periodic shear flow, The Well, Flatiron Institute](https://huggingface.co/datasets/polymathic-ai/shear_flow/blob/1bca59aef4f2167f1d07d875ace6ea8c646d7cce/README.md), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [pinned test file](https://huggingface.co/datasets/polymathic-ai/shear_flow/resolve/1bca59aef4f2167f1d07d875ace6ea8c646d7cce/data/test/shear_flow_Reynolds_1e4_Schmidt_1e0.hdf5) has SHA-256 `9a9be873a7802ed60c7733020967b4a02529b99ef06f98dfcfb3747478e2eac0`.

Run from this directory. Replace the three positional arguments with the local HDF5 filename, the directory containing `X.bin` and `high.npz`, and a new output path. The script refuses to overwrite an existing directory.

~~~sh
python3 -B random_rounding.py SHEAR_HDF5 SHEAR_RESULTS NEW_OUTPUT
~~~

The reference run used Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1 and h5py 3.16.0 on Apple Silicon. The script requests one thread before importing numerical libraries. It writes two CSV files to the new directory and reports byte equality and maximum absolute differences by column against the two records beside the script. Differences in BLAS, LAPACK or the platform can affect the last digits and the most sensitive directions. A missing reference CSV disables comparison of that file only.

## Sampling and comparison

1. Read both binary32 velocity components at all 200 times of trajectory 0. Check that averaging each component in disjoint 8 × 8 blocks and stacking the two components gives the original binary64 matrix X of size 4096 × 200, bit for bit.
2. For each stored value y, let b be half the smaller distance to its two binary32 neighbors. Form y + ub in binary64 with independent uniform draws u between −0.999999 and 0.999999. Hold signed zeros fixed. Use one NumPy PCG64 stream for each seed from 20261229 through 20261240. Within each stream, draw in time order, then component order and then row-major grid order. Check all 52,428,800 values per draw by rounding back to binary32 and comparing the bits with the source. Average the **binary64** candidates in the same blocks to form Y.
3. Read the binary64 arrays U, s and W from the high-precision reference calculation for X. With D = Y − X, Z = DW and T = UᵀZ, stack diag(s) + T above Z − UT to form K. In exact arithmetic with exact reference factors, KᵀK = WᵀYᵀYW. The right singular vectors C of K from DGESVD therefore express the candidate temporal basis in the reference coordinates. As a separate binary64 check, apply DGESDD directly to Y and form C from Wᵀ times the resulting right singular vectors.
4. For each r, take the arcsine of the spectral norm of C below row r in its first r columns. This gives the largest principal angle in degrees after unit conversion. At r = 200 both bases span the entire temporal space. For an individual mode, omit its own row from the corresponding column. For the pair 139–140, omit those two rows from the two columns and use the spectral norm. Ordered indices can exchange physical character where singular values cluster.

## Records and checks

The control `seed=0` uses Y = X. All summaries below exclude this control. Indices start at 1. The reported angle statistics use DGESVD in reference coordinates.

| Temporal subspace | Minimum (deg) | Median (deg) | Maximum (deg) |
|---|---:|---:|---:|
| Leading 31 | 0.00036031 | 0.00039055 | 0.00044261 |
| Leading 100 | 37.05 | 51.56 | 86.39 |
| Leading 139 | 82.12 | 87.07 | 89.96 |
| Leading 140 | 79.19 | 85.43 | 87.88 |
| Mode 139 alone | 73.46 | 83.18 | 89.94 |
| Modes 139–140 together | 68.74 | 86.22 | 89.35 |

All 12 draws reproduced every stored velocity bit. The largest absolute difference between the two leading-angle calculations was 0.0012471° over 12 × 199 comparisons (seed 20261232, rank 171). The separate unperturbed control reached 0.0017435° at rank 153. Both calculations use the same reference coordinates.

- `all_angles.csv` contains 2,587 rows. The columns `lead_deg` and `individual_deg` refer to the coordinate calculation. The `direct_` columns use DGESDD on Y. The last column gives the singular value of D at the indicated rank divided by the largest singular value of X.
- `by_seed.csv` contains 13 rows. The columns `lead*`, `mode139` and `pair139_140` give selected angles in degrees. The three `delta_*` columns give absolute differences between routes in degrees, with `delta_lead_all` maximized over the 199 ranks. The columns `sigma*_noise` give singular values of D divided by the largest singular value of X. The first such ratio also gives `norm_rel`. The column `sigma139_rel` uses the 139th singular value of K in the numerator.
- The auxiliary `mode139_refined` column uses five scaled inverse iterations for each draw, starting from mode 139 of K. The control skips these iterations. For the resulting unit vector x and λ = ‖Kx‖², `scaled_resid` records ‖Kᵀ(Kx) − λx‖ / λ in binary64. Neither auxiliary column enters the angle summaries.

## Figure S1

Run the following command in this folder with the supplied plotting engine and a TeX installation.

~~~sh
PYTHONPATH=../engine python3 -B plot.py
~~~

The plotting script reads all_angles.csv. It excludes the unperturbed control, summarizes 12 draws pointwise and produces Sensitivity.pdf. To inspect a new calculation, use a copy of the script beside the regenerated CSV files and give the full path to the engine in PYTHONPATH.

## Fixed-pressure reconstruction

After the shear replay, use its centered pressure matrix P.bin together with the same velocity candidates. Run from this directory and choose a new CSV path.

~~~sh
python3 -B projection.py SHEAR_HDF5 SHEAR_RESULTS NEW_CSV
~~~

The first row of projection.csv uses the reference temporal basis of the stored velocity matrix. Each other row uses the right singular vectors from binary64 DGESDD on one candidate matrix. The pressure data remain fixed. For every rank the code measures the Frobenius norm of the trailing pressure coefficients divided by the norm of the pressure matrix. At the eight ranks bracketing the four crossings it also evaluates the projection residual directly. The columns rank10 through rank0.01 give the first ranks attaining 10%, 1%, 0.1% and 0.01% relative residual. This check concerns reconstruction on the same record. The projection script tests the fitted pressure field only.

## Fixed-pressure response maps

~~~sh
python3 -B maps.py SHEAR_HDF5 SHEAR_RESULTS NEW_OUTPUT
~~~

Run here with a fresh output directory. The script reuses the same HDF5 velocity record and verifies all twelve sets of stored bits. All ranks use P.bin from the shear replay, with the measured pressure held fixed. For r = 31, 139 and 140, the baseline is the reference map at r for the unchanged matrix. We evaluate the spectral norm of the difference of the two pressure maps divided by the spectral norm of the baseline. The new maps use velocity directions recomputed separately for each candidate. They are not additional samples of the error of any incremental algorithm. No perturbed simulation is run.

Two calculations use binary64. In maps.csv the relative_change column uses DGESVD on K in Section S5, mapping a left singular vector [a,b] back to U₀a+b and the right vector c back to W₀c. Column direct_change uses DGESDD on the candidate velocity matrix. Both use thin QR factors of the concatenated left and right factors to evaluate the norm. The largest absolute differences across the two calculations were below 3.5e-13 for rank 31 and 1e-7 for ranks 139 and 140. The changes are much larger. These checks do not extend to individual digits of the underlying flow solution.

The rms_sine column gives the Frobenius norm of the lower left block of C divided by the square root of r. This is the root mean square sine across all principal angles. For an independent uniformly oriented r-dimensional subspace of a 200-dimensional space, the expected projector is (r/200)I by orthogonal invariance and its trace. The root of the expected mean squared sine is therefore sqrt(1-r/200), the last column. This geometric reference is not a stochastic flow model.

The script also prints a separate control on the reference decomposition. Rotate only the two spatial and temporal columns 139 and 140 by the same 45 degrees. Leave both singular values and all other columns intact. For exact reference factors the Frobenius norm of the velocity perturbation is the absolute difference of these two singular values, by the trace-zero identity in Eq. (49). The leading six modes, orthogonality and all singular values are unchanged. To evaluate the response difference, project the fixed pressure before rotating the pair. The script compares the two-column formula with a full calculation using the same projected pressure. This control is neither a fifth algorithm nor the clipped velocity construction of Section S5.
