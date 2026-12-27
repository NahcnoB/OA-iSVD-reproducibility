# Entry at 320 snapshots

This untimed diagnostic was added after the 192-append experiment. The original experiment made no request at the split. This replay examines the stored state immediately after conversion and before snapshot 321. The next scheduled requests are 324 for q = 4 and 332 for q = 12.

## Running the replay

Use the same macOS and compiler setup and PIV and vortex inputs as the main trial. First prepare data/P.bin and data/V.bin and retain verification/check.csv under work/experiments/rev3. Run this command from that directory.

```sh
bash independent/entry320/reproduce.sh
```

The script creates native binaries and a dumps subdirectory locally and regenerates outputs.csv, entry.csv and check.log in its own folder. The original benchmark source, stored timings and error files remain untouched. The reference values reproduced here used an Apple M1 Pro and Accelerate. A different numerical library or compiler can change the binary64 paths, including the sampled fingerprints checked by verify.py.

## Data and methods

- dump.cpp includes the original trial code with the entry function renamed. It creates the original H state with Bench, tests eligibility, uses control and Machine::enter for R, N or Z, then evaluates the output without appending a new field. For Z it restores the original C before expansion. The split-time output is diagnostic. All four branches then run through 332, and their q = 4 fingerprints are matched to the original q = 4 and shared q = 12 requests.
- Arrays use column-major native binary64. B has 4,260 or 8,192 rows and 320 columns. The singular values s are a length-320 vector. Other files store 320-by-320 matrices. C and V are the incoming rotations. CN is the corrected C for N. CZbuild is the temporary matrix used to form coordinates for Z. R, N and Z contain the actual coordinate arrays. WH, WR, WN and WZ contain the right factors returned by the corresponding binary64 expansions.
- dd.cpp reads the dumps independently of the update kernels. Matrix products, differences and norm sums use pairs of binary64 numbers with explicit fused multiply-add residuals. The final square roots and scalar bound evaluations use binary64. verify.py checks scalar identities and bounds with 64 decimal digits on the printed values. These are numerical checks without directed rounding.
- For R and N, each row uses its own stored C. In the N row, the error in correcting C is already present in CN. For Z, C is the original rotation. The residual J is the actual stored coordinate matrix minus the ideal C(I−D)ΣVᵀ, so it includes rounding in both the auxiliary matrix and the coordinate product. D denotes CᵀC−I. The Z row repeats the incoming predictor π for context. The interval centre for Z is v.

## Reading the tables

In entry.csv, c, alpha, p and pi give the Frobenius norms of D, H = ΣDΣ⁻¹, P = H+Hᵀ and P+(VᵀV−I). The incoming temporal defect is v. The column cos is the Frobenius cosine of P and VᵀV−I. The fields mu and j measure ‖H²‖F and ‖JᵀCΣ⁻¹‖F. The column d_ideal describes exact coordinate formation from the stored inputs. The change d_ideal_minus_v is evaluated via the difference of squared norms divided by their sum. The retained ideal radius excludes coordinate rounding.

The column d_stored measures the right Gram defect of the product of the actual stored arrays before the final expansion is rounded. The fields lo and hi use the measured j in each bound. The field e measures the perturbation upon output expansion. The column d_returned measures the actual binary64 right factor by a two-component Gram product. The closure residual compares two evaluations of the stored right factor. J_norm gives the unscaled coordinate residual.

outputs.csv records the original binary64 accuracy checker at the split. Its temporal defect can differ slightly from d_returned because the Gram products use different precision. The rows after the split contain only the probes needed to check that the paths agree. check.log also gives the maximum scheduled errors of the coordinate-only control, from the original q = 4 records. The q = 12 requests form a subset of these prefixes.
