# OA-iSVD reproducibility

This repository accompanies *Orthogonality loss and pressure response errors in incremental singular value decomposition of flow snapshots*. The method updates the full singular spectrum at every arrival. It chooses how to apply the rotations that produce singular vectors at requested outputs. The diagnostics track how loss of orthogonality affects individual observables.

## Version 1.1.0

Please cite [Zenodo version 1.1.0](https://doi.org/10.5281/zenodo.25754552) for the combined package. The [numerical supplement](numerical/README.md) adds comparisons at all 200 ranks in the simulated wake, controls for basis construction and conversion, row permutations, finiteness checks and a second pressure record from periodic shear flow. It also documents the storage tests for both flows. The supplement maps the records to the current article. These tests quantify sensitivity of the pressure response on each record. They do not measure predictive error on a separate flow.

### Check the additional records

Run the following from the repository root with Python 3.11 or later and assertions enabled. No download or native build is needed for these checks. On Linux, replace `shasum -a 256` with `sha256sum` if necessary.

~~~sh
(
  cd numerical || exit 1
  set -e
  shasum -a 256 -c SHA256SUMS.txt
  python3 -B report.py
  python3 -B entry/report.py
  python3 -B forced/check.py
  python3 -B shear/compare_records.py
  python3 -B shear/sensitivity/two_records.py
  python3 -B shear/compact_audit.py .. .
)
~~~

### Recompute from source data

The additional instructions were written for separate directories. Their references to [version 1.0.0](https://doi.org/10.5281/zenodo.25681139) identify the original code at [8a5521708c7c](https://github.com/NahcnoB/OA-iSVD-reproducibility/tree/8a5521708c7ce58165ae799aa1e922b3ec885f2b). All computational files, inputs and timing records from that release are unchanged here. Use the absolute path to this repository as `ARCHIVE` and the absolute path to `numerical/` as the supplement. From inside `numerical/`, the archive is `..`. Use fresh output paths **outside the entire repository**, for example `../../wake-results` from that directory. Alternatively copy `numerical/` to a sibling directory before following its examples.

Use separate Python environments for the original workflow (mpmath 1.4.1) and the numerical supplement (mpmath 1.3.0). See the [native instructions](numerical/README.md) and [shear and wake instructions](numerical/shear/README.md). The output from `numerical/run.py` and the wake results from `numerical/shear/wake_check.py` serve different checks. Keep the original shear HDF5 file locally for the storage tests. The download option removes its temporary copy.

## Original workflow and figure numbering

The commands below retain the 15 figures and numbering from version 1.0.0. The additional pressure and storage results require the separate instructions above. The original plotting command alone does not recreate the revised article.

The strict replay targets Apple Silicon macOS with Python 3.11, the Apple command line tools, the macOS SDK, Accelerate, Homebrew libomp, GMP, MPFR, Poppler and curl. The complete figure run also uses pdfLaTeX with TikZ, standalone and newtx. Use a full MacTeX installation or equivalent. The reference machine used Apple Clang 21.0.0, libomp 19.1.4, GMP 6.3.0, MPFR 4.2.1 and Poppler 26.10.0. Use a filesystem with several GB of free space. Read [data sources and attribution](SOURCES.md) before downloading.

From the repository root, choose a new output directory **outside the checkout**.

~~~sh
brew install python@3.11 libomp gmp mpfr poppler
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -B reproduce.py ../oa-run --full
~~~

The command fetches the two cylinder datasets and the separate open-channel record, about 324 MB in total. It compiles the numerical kernels, restores the omitted diagnostics, verifies the numerical records, checks the synthetic vortex update and redraws all 15 figures. Read `../oa-run/report.json` and `../oa-run/figures/`. A report with `passed: true` is written only after all requested checks succeed. The restored `../oa-run/reproduction/` is the working archive referred to in the [detailed guide](reproduction/README.md). Keep downloaded files and generated outputs local.

Omit `--full` to skip the separate open-channel download and figure rendering. The default still runs the two cylinder reconstructions, the checked vortex example and the timing reanalysis. No timing benchmark runs in either mode.

### Download once, then run offline

~~~sh
python -B fetch_sources.py ../oa-inputs --channel
python -B reproduce.py ../oa-offline --full --offline --cache ../oa-inputs
~~~

If the default resolver cannot find the OSF storage host, the optional command `OSF_PUBLIC_DNS=1 python -B fetch_sources.py ../oa-inputs --channel` uses a public DNS lookup for that hostname. HTTPS certificate and file checks remain enabled. You may also obtain the three original files yourself under their source terms and put them in the cache using the names in [fetch_sources.py](fetch_sources.py).

## What the original checks establish

| Check | Evidence |
| --- | --- |
| Archive integrity | The workflow restores 352 compressed QR records and joins the two parts of one synthetic input. It checks 753 retained files, then recreates the [12 omitted products](derive.txt) in an empty working tree. All 765 files must match the fixed [manifest](reproduction/SHA256SUMS.txt). |
| Cylinder PIV | A fresh rank-six calculation, 192 output probes, phase-conditioned fields and 80 rows of phase statistics. |
| Simulated wake | A multiprecision reference, two 200 by 200 Gram defect matrices, per-mode errors, pressure diagnostics and three forced precision traces. The 31.42-fold change concerns the full-order response map with safeguards disabled. All 168 steps fail the temporal orthogonality criterion in each forced run. |
| Synthetic vortex | A checked 144-update example with 96 output probes and an independent final batch SVD. |
| Full figure run | The open-channel replay compares all 288 updates, 90 outputs and the 99% energy ranks. The figure checks compare 300 dpi RGB rasters, including the PPM headers. PDF metadata can differ. |
| Performance | [check_speed.py](check_speed.py) derives speed ratios from the stored timing records. The six-condition segmented comparison with the dense and HSSPACK direct implementations is separate from the two continuous comparisons with the faster eligible fixed H or R route in each condition. |

The [result index](reproduction/work/experiments/rev10/INDEX.md) links the two algorithms, figures and tables to the underlying files. Links to omitted products resolve inside the restored archive. The alternative portable plot scripts in that archive use different layouts. Use the top-level full command for the original layouts.

## Limits

The reference checks are deliberately strict. A different compiler, BLAS, numerical package, font set or rasterizer can change bytes. Investigate the first mismatch before drawing conclusions about numerical equivalence. Do not replace the reference hashes with those of a new run.

The archive supports reanalysis of the reported timing comparisons. Repeating the external HSSPACK benchmark would require the original kernels, adapter and scheduling environment. The figures combine fresh calculations with archived measurements and diagnostic records. A successful run does not mean that all timed streams were rerun or that the same speedups apply on another machine.
