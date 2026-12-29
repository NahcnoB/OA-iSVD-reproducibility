# A certified singular gap for the stored cylinder wake

The selected binary64 velocity matrix has an isolated 128th singular value. The gap to the nearest other eigenvalue of its symmetric dilation exceeds $5.132465\times 10^{-8}$. If each stored entry resulted from one final rounding to nearest binary64, the corresponding angle change of the 128th right singular vector is below $0.000128^\circ$.

## Reproduction

Set `WAKE_MAT` to `cylinder_nektar_wake.mat` and `WAKE_RESULTS` to the absolute path to the `wake-dual-results` directory created by `shear/wake_check.py` as described in the parent README. The top-level `run.py` creates a different directory, `wake-results`. This test needs the former, containing `X.bin` and `high.npz` with arrays `W`, `Wlo`, and `s`. The script reads these files without modifying them. The archived run used CPython 3.11.15, NumPy 2.4.6 and SciPy 1.17.1. It uses arbitrary-precision Python integers for every matrix product in the proof.

```sh
export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B certify_wake.py "$WAKE_MAT" "$WAKE_RESULTS" > rerun.txt
diff -u certificate.txt rerun.txt
```

The input hash fixes the MAT file. For $x\le 5$, the script stacks the two velocity components at 2,850 selected points into $X\in\mathbb R^{5700\times200}$ and checks byte equality with the little-endian column-major `X.bin`. The reference singular values are printed for comparison only. The high and low parts of the reference temporal basis supply a convenient trial matrix. The proof checks its suitability directly, so an accuracy estimate for the numerical eigensolver is unnecessary.

## Integer inertia test

Let $Y=2^{75}X$, $B=2^{128}W+2^{128}W_{\rm lo}$, $G=Y^TY$, and $D=10^{14}$. Scaling by powers of two is exact here and the script checks integrality before conversion. It converts the two parts of $B$ separately and adds them as integers. For each positive integer $k$ in the test the script constructs

$$
H_k = D^2 B^T G B - 2^{150} k^2 B^T B
    = 2^{150} D^2 B^T [X^T X - (k/D)^2 I] B.
$$

The smallest row margin $\min_i ( |h_{ii}|-\sum_{j\ne i}|h_{ij}| )$ is strictly positive at every threshold. In particular $H_k$ is nonsingular, which also forces the square matrix $B$ to be nonsingular. Scaling the off-diagonal entries continuously to zero preserves symmetry and strict row dominance, so no eigenvalue can cross zero. The positive diagonal count therefore gives the positive inertia of $H_k$. By invariance under nonsingular congruence it equals the number of singular values of $X$ strictly greater than $k/D$. No singular value equals a threshold.

| One-based rank $j$ | $k$ | Positive count at $k/D$ | Positive count at $(k+1)/D$ |
|---|---:|---:|---:|
| 127 | 8904227698 | 127 | 126 |
| 128 | 8890120488 | 128 | 127 |
| 129 | 8884988022 | 129 | 128 |

Each $\sigma_j$ lies in the open interval $(k,k+1)/D$. Subtracting facing endpoints gives $\sigma_{127}-\sigma_{128}>1.4107209\times 10^{-7}$ and $\sigma_{128}-\sigma_{129}>5.132465\times 10^{-8}$. Zero and the negative eigenvalues of the symmetric dilation lie farther from $\sigma_{128}$. The conservative value $g=5.1\times 10^{-8}$ is thus a verified lower bound.

## Effect of one final rounding

Write $X+E$ for a real matrix that rounds entrywise to $X$ under rounding to nearest. For $2^{e-1}\le |x| <2^e$ in the observed range, half the larger adjacent binary64 spacing is $b=2^{e-54}$, also at binade boundaries. Hence

$$
\|E\|_2^2 \le \|E\|_F^2 \le \sum_{ij} b_{ij}^2
=22763516380112327637\,2^{-152} < \delta^2,\qquad \delta=8\times10^{-14}.
$$

The symmetric dilation $A$ has zero diagonal blocks and off-diagonal blocks $X$ and $X^T$. Its perturbation $F$ has $\|F\|_2=\|E\|_2$. The ordered eigenvalue $\sigma'_{128}$ shifts by at most $\delta$ and remains simple since $2\delta<g$. With $z=(u_{128},w_{128})/\sqrt 2$ and the corresponding perturbed unit vector $z'$, project $(A-\sigma'_{128}I)z'=-Fz'$ onto $z^\perp$. On this space the inverse norm is at most $1/(g-\delta)$, so $\|(I-zz^T)z'\|_2\le\delta/(g-\delta)$. Selecting the temporal block and projecting orthogonally to $w_{128}$ gives

$$
\sin\angle(w_{128},w'_{128}) \le \frac{\sqrt{2}\,\delta}{g-\delta}.
$$

The angle is acute or zero, ignoring sign. The script verifies the degree bound using rational arithmetic, $3.14<\pi$, and $\sin x\ge x-x^3/6$ for small positive $x$. The bound applies only to the last conversion. It quantifies neither earlier computation, interpolation or export errors nor the accuracy of the physical simulation or of an incremental algorithm.
