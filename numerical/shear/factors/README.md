# Final SVD factors for a second pressure record

Run on Apple Silicon with Python 3.10 or later, NumPy, Xcode command-line tools, Accelerate and Homebrew libomp. Use the original OA-iSVD reproduction archive as the first argument. The driver checks the hashes of its numerical headers and of the original extraction source before compilation. Use a fresh output directory for every run.

```sh
python3 -Bu run.py ARCHIVE X.bin 200 OUT
```

The input is an unformatted sequence of binary64 columns in little-endian order. The third argument gives the number of snapshots, 33 through 200, and the driver infers the row count. In the complete experiment, the first 32 columns initialize the factorization. The next four blocks each have 36 updates at intervals 1, 2, 4 and 3. A final block of 24 uses interval 3. A shorter input follows the same prefix and always requests the last factorization. For 200 snapshots this gives 83 requests. Monitoring uses the same seed, 1226, as the cylinder test.

The archive supplies the numerical kernels and binary output writer. The replacement main in driver.inc uses the archived plain and flat machines for OA-iSVD and H. It omits the forced trajectory. DGESDD supplies the full batch decomposition. The two-pass classical Gram–Schmidt control uses the same Apple Accelerate routines as the first record. NumPy forms the final spatial product. All four files batch.bin, oa.bin, explicit.bin and cgs.bin store the singular values followed by the spatial and temporal matrices in column-major order. The temporal factor W is stored directly, without transposition.

- trace.csv records every append for each online method. The planned route is evaluated on the incoming spectrum before the update. The actual route records the state after the update, including any guarded fallback. The D, H and R codes mean direct, explicit temporal accumulation and recovery from coordinates. A missing sketch value denotes a step without a scheduled probe.
- requests.csv reports the reconstruction error, two Gram defects and the leading six-mode subspace residual at each request. The subspace and the last spectrum column use the binary64 DGESDD comparison. The singular-value comparison is a screen only. Use independent reference singular values when evaluating ill-conditioned data.
- spectra.csv contains all singular values at each request. factors.json records SHA-256 hashes, route counts and columns with changes, repairs, root retries or dense core solves. The replay performs no timing comparison. The offline batch checks do not feed the update rule.

On the reference system all four final factors on the original 5700 by 200 wake agreed byte for byte with the earlier calculation. Changing the compiler, BLAS or hardware can affect the stored numbers and the projection of individual modes near a close pair.
