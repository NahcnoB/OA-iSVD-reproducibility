# Final binary64 rounding in the cylinder wake

We varied the velocity matrix alone and held the centered pressure matrix fixed. All twelve candidate velocities round back to the stored velocity, entry by entry. These draws describe sensitivity within one hypothetical final conversion to binary64. They give no probability model for the CFD error, earlier rounding or measurement noise. The separate integer inertia calculation gives a worst-case bound for the right mode. The observed maxima here apply only to the twelve draws.

| Quantity | Minimum | Median | Maximum |
|---|---:|---:|---:|
| Left mode 128 angle (degrees) | 1.11555e-8 | 1.99290e-8 | 1.10981e-7 |
| Right mode 128 angle (degrees) | 1.10432e-8 | 1.98974e-8 | 1.10943e-7 |
| Rank-128 map change, relative spectral norm | 4.30250e-11 | 1.01738e-10 | 6.08306e-10 |

The map takes a velocity vector to a pressure field. With the stored velocity SVD $X=U\Sigma W^T$, its reference matrix at rank $r=128$ is $M=B U_r^T$, where $B=P W_r\Sigma_r^{-1}$. The table reports $\|M(X+D)-M(X)\|_2/\|M(X)\|_2$. Both maps use the first 128 modes of the final 200-snapshot decomposition. This statistic measures a change in a linear operator. It does not measure pressure prediction accuracy or errors in an online SVD implementation.

## Replay

Use the completed cylinder output from `wake_check.py`. Set `WAKE_RESULTS` to that directory. It contains `X.bin` (5700 by 200), `P.bin` (2850 by 200) and `high.npz` (offline reference). The two binary files store complete columns consecutively in little-endian binary64. No raw data are included here. Run the following commands from this directory, choosing a fresh output filename.

~~~sh
python3 -B wake_draws.py "$WAKE_RESULTS" new.csv
python3 -Bu crosscheck.py "$WAKE_RESULTS" new.csv
~~~

The first script needs NumPy and SciPy. The optional direct solve also needs mpmath. The recorded runs used Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1 and mpmath 1.3.0. The drivers set common BLAS thread limits to one. The first script checks the input hashes, including those of the reference arrays it uses. Compare the perturbation hashes and numerical columns with `by_seed.csv`. Different BLAS libraries may affect trailing digits. The longer second script picks the row with the largest map change and prints a comparison with the shifted iteration. The original output is in `crosscheck.txt`.

## Candidates and iteration

Each nonzero seed from 20261229 through 20261240 initializes a fresh NumPy PCG64 generator. Uniform draws in $[-0.999999,0.999999)$ follow the order of `X.bin`, by snapshot, velocity component and point. Multiply each draw by half the smaller distance to the adjacent binary64 neighbors. Keep stored zeros fixed. The wake input has 1,140,000 entries and no zeros. The script tests both the open interval condition and bitwise recovery of $X$ on rounding. The perturbation $D$ stays separate in all calculations. Seed 0 denotes the zero control and is excluded from the summary.

The primary calculation works in the reference right basis. It uses the leading binary64 parts of $U,W,\Sigma$ from the offline solution and also the low part of each singular value in close differences. With $Z=DW$ and $T=U^TZ$, the perturbed Gram matrix in that basis is

$$
\operatorname{diag}(d)+F,\qquad d_i=s_i^2,\qquad F=\Sigma T+T^T\Sigma+Z^TZ.
$$

For each $j\leq128$, start with $z=0$ and fix the $j$th component of the eigenvector $e_j+z$ at one. At each of five steps form $f=F(e_j+z)$, keep $\delta=f_j$ separate from $d_j$, then set $z_i=f_i/(d_j-d_i+\delta)$ for $i\ne j$. The right angle is $\arctan\|z\|_2$. To recover the changes of the normalized factors, use

$$
1+\alpha=\sqrt{(1+\delta/d_j)(1+z^Tz)},\qquad
\Delta u_j=\frac{(U\Sigma z+Ze_j+Zz)/s_j-\alpha u_j}{1+\alpha},\qquad
\Delta b_j=\frac{PWz/s_j-\alpha b_j}{1+\alpha}.
$$

The script rationalizes the square-root difference for $\alpha$ and computes the left angle from the transverse component of $\Delta u_j$. It evaluates $\Delta M=\Delta B U_r^T+(B+\Delta B)\Delta U^T$ by balanced thin QR factorizations and a small SVD. Since the reference columns of $U_r$ are orthonormal, the denominator is $\|B\|_2$. These formulas avoid subtracting two nearly identical full maps or unit vectors.

The columns `step2`, `step3` and `step5` give the largest Euclidean change of any correction vector from the preceding step. Their maxima over the draws were 1.24e-18, 2.07e-25 and zero in binary64. The column `shifted_residual` divides the Frobenius norm of the shifted eigen-equation residuals by that of the columns $F(e_j+z_j)$. Its maximum was 4.32e-17. The columns `norm2_rel` and `normF` give $\|D\|_2/s_1$ and $\|D\|_F$. The last column hashes the little-endian binary64 perturbation in snapshot order.

## Independent direct solve for one draw

The largest change occurred at seed 20261236. The check regenerates the perturbation via the neighbor toward zero and checks its hash. It scales $X$ and $D$ separately by $2^{170}$ and verifies integrality before adding them as Python integers. Signed base-$2^{19}$ digits give exact dot products because $5700(2^{19}-1)^2<2^{53}$. Python integers accumulate the scaled Gram entries. The check then diagonalizes the full perturbed Gram matrix at 60 decimal digits. The relative residual at mode 128 was 3.79e-48.

After matching signs, the check subtracts the reference coefficients $K=W_r\Sigma_r^{-1}$ from the perturbed coefficients at high precision, using both high and low reference parts. It evaluates $\Delta U=X\Delta K+D(K+\Delta K)$ and $\Delta B=P\Delta K$ in binary64, uses chord lengths for the angles and groups the map terms in reverse order. Relative differences from the primary calculation were below 3.2e-13 for the angles and 8.3e-14 for the map change. This direct solve checks one selected draw.
