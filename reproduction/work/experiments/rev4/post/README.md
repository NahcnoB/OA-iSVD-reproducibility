# Output refinement comparator

This paired experiment extends a previous two-sequence test. The input fields, 320-column common prefix and original accuracy limits are unchanged. The test was designed after inspecting the earlier results. The timing protocol is in tests/protocol.md. Each end-to-end measurement covers 192 appends from a copied state, including scheduled outputs, checks, correction where applicable, and output release. The common prefix and audit are excluded. Case P is the measured wake segment and V is the translating vortex input.

- H continues explicit right rotations. R recovers W. N corrects C at entry and then recovers W. O uses the same state as R, then applies W ← W − W(WᵀW−I)/2 to the returned factor only. Both N and O call the same dense FP64 routine. The two workspace allocations and releases for each correction are charged. Other output orthogonalization kernels and strategies are possible.
- verification/check.csv holds the audit. Fields x,u,v,s,top are relative reconstruction error, left and right Gram defects, maximum relative singular-value error and six-mode spatial subspace residual, respectively. Rows with emit=0 have no output. The 12-column cadence duplicates a subset of the 4-column cadence. verification/errors.csv and errors.json use 48 distinct requests per sequence. In two-letter comparisons the first method is the numerator.
- verification/attempt.csv records every timed attempt. The method order for each repetition is in tests/order.txt. The first 16 rows of verification/time_counters.log are warm-ups and later rows follow attempt.csv. The ten columns contain PID, QoS and pairs of total and performance-core counts for user time, system time, instructions and cycles. CPU use is attributed by OS counters, without exclusive reservation of a physical core. verification/table.csv contains seconds and percent changes of means. The paired bootstrap percentiles describe repeated runs of these inputs on a single device. Significance across workloads cannot be inferred from this timing experiment.
- sign/ is an untimed follow-up designed after observing the reconstruction difference between R and O. The input-specific sign check is a posteriori. No use is made of the sign in the online computation.

## Reproduction

Run python3 -B verify_public.py to check the archived aggregates without rerunning the native code. It uses Python and NumPy in a temporary directory.

For a native replay use a separate working copy of the research archive. Place this folder under work/experiments/rev4/post. The build uses the neighboring work/experiments/cross and env.sh along with work/experiments/rev3/verification/check.csv. Prepare the two-column-component PIV and vortex binary input files in work/experiments/rev3/data as in the entry-at-320 experiment. Preserve the exact binary64 vortex_261227.bin as V.bin. The two recorded input SHA256 values are in verification/pre.sha256. Other hashes in that file include unused development headers. The distribution omits those unrelated implementations. Native prerequisites include Apple Silicon, macOS with process counters, Accelerate, clang++, libomp and Python 3 with NumPy. Run from this directory.

    bash execute.sh
    python3 -B tests/accuracy.py
    bash sign/run.sh
    bash precision/run.sh

Native execution overwrites the verification files in the working copy. The log hashes and equality checks are sensitive to the BLAS implementation, compiler and platform. A changed output fingerprint can invalidate a replay even if recomputed errors remain small. The audit compares the unrefined U, singular values and W of O to a simultaneous R trace element by element. Timed runs check sampled fingerprints against the audit. O is applied to every request and incurs an output cost proportional to the sum of the cubed output sizes.

## Interpretation of the post-output correction

For G=WᵀW−I and exact arithmetic with fixed U and Σ, the O update gives G_O=−3G²/4+G³/4. At the observed defect levels the rounded product limits the reduction. Writing E=X−UΣWᵀ and D=UΣGWᵀ/2 gives E_O=E+D and change in squared reconstruction error 2〈E,D〉+||D||². For nonzero E and D the sign depends on whether cos(E,D) is above or below −||D||/(2||E||). This diagnostic requires the original snapshots and is never used to select a branch online.

sign/check.cpp forms G using sums with a compensated product error from fused multiply-add and tracks the summation residual. It independently recomputes the reconstruction residual from the stored binary64 arrays. Write A=UΣ and let A_h and W_h be rowwise multiples of powers of two chosen so each integer coefficient is at most 2²⁰ in magnitude. The dot product of any two high rows has at most 512 integer products summed with the same scale, so every partial sum is representable in binary64 on these data. The low parts are A_l=fma(U,Σ,−A_h) and W_l=W−W_h. The residual is then evaluated as ((X−A_h W_hᵀ)−A_l Wᵀ)−A_h W_lᵀ, avoiding cancellation after a single rounded matrix product. The same procedure is applied to each actually rounded output. This is a sensitivity check, without directed rounding or guaranteed interval bounds. The ideal shift D uses the compensated Gram matrix. The comparisons with the directly rounded outputs include formation error in G, the correction and the evaluation of the residuals.

In sign/details.csv, x_R and x_O are the original binary64 reconstruction errors, split_R and split_O are the split residual norms, shift is ||D||, all divided by ||X||. ratio_ideal is ||E+D||/||E|| and ratio_measured is ||E_O||/||E|| using split residuals. relative_remainder is ||E_O−E−D||/||E||. If smaller than sign_margin=|ratio_ideal−1|, the observed remainder is too small to reverse the sign. Three-number summaries in sign/results.json give minimum, median and maximum across the 48 requests in each sequence.

The nominal cost of the extra two DGEMMs is 4×320³ for N and 4 times the sum of the cubes of the requested prefix lengths for O. The latter is 112.624875 times the former at q=4 and 38.586625 times at q=12. This ratio concerns only correction products. Both methods allocate two square scratch arrays at the instant of correction, up to 1.5625 MiB for N and 4 MiB for O. Reported wall times include the entire suffix.

## Accuracy of the orthogonality diagnostic

As an untimed sensitivity check, precision/gram.csv gives the standard DSYRK and compensated-product Frobenius defects of each stored output for q=4. The compensation uses the same routine as sign/check.cpp and operates on all four output variants. It does not change the FP64 solver. The replay checks the sampled fingerprints and ordinary DSYRK defects. In particular, differences near the rounding level can reflect the quality of Gram evaluation. The corresponding summary is precision/results.json.
