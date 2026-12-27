# Diagnosing orthogonality loss in incremental singular value decomposition of flow snapshots

**Start at the repository root.** These notes apply to the complete archive created by
`reproduce.py`. The source checkout omits twelve files. The workflow also restores the
synthetic input and the QR timing logs before running these checks. Names such as
R7 and R10 identify versions of the numerical experiments.

## Verify the R10 numerical archive

Start with the [index of algorithms, figures and tables](work/experiments/rev10/INDEX.md). From a clean extraction, use Python 3.11 with NumPy and Poppler (pdfinfo, pdffonts and pdftohtml) and keep assertions enabled. Run the following commands in the materialized archive.

~~~sh
python3 -B verify_R10.py
~~~

This runs the earlier record checks and the new [timing sensitivity and energy rank analysis](work/experiments/rev10/timing/README.md). It needs neither the raw flow files nor a compiler. No timing trials are repeated. To run the [checked vortex example](work/experiments/rev10/driver/README.md) as well, use the following command on Apple Silicon with Accelerate, Apple Clang, the macOS SDK and Homebrew libomp.

~~~sh
python3 -B verify_R10.py --native-example
~~~

The example checks input dimensions and nonfinite values, compares 144 updates and 96 output fingerprints with the stored run, and tests the final factors against a new batch SVD. It uses the defensive implementation. The original timing records refer to the original implementation. For a new series, follow the example's input specification in a separate writable copy.

The archive excludes third-party raw PIV and CFD fields, external HSSPACK kernels and the timing adapter. The timing data support reanalysis. A new benchmark requires the original runtime environment and additional code. Bundled third-party notices and the figure-specific terms below apply to their respective material. No blanket license is granted here.

## Earlier checks and optional native replays

Use a clean extraction with Python 3.11, NumPy and Poppler (pdfinfo, pdffonts and pdftohtml). Keep assertions enabled and run these commands at the archive root.

~~~sh
python3 -B verify_R9.py
python3 -B verify_R4.py
~~~

The first command runs the R8, R7 and R6 checks, including SHA-256 and file membership for the entire extraction. It then checks Figure 15 against the archived schedule B records. The second runs the earlier suite. Both use stored records without any new timing, network access, compiler or source PIV files. The optional native checks from R8 remain available through verify_R9.py.

The legacy renderer and numbering for Figures 1–14 are unchanged. [Figure 15](work/experiments/rev9/fig/Figure15.pdf) has a [separate renderer](work/experiments/rev9/fig/README.md). It concerns the first output after the switch from H to R on schedule B. The first 176 snapshots required 117 modes to reach 99% energy. At the next output, both reconstructions use the **same 182 snapshots**, once with 117 modes and once with the updated count of 120. These are truncations for analysis. The update itself retains all modes. The rank test uses all 182 columns. A residual for the last column alone has a different denominator.

### Reproduce Figure 15 from the source data

Figure 15 is adapted from the planar PIV data of Trevisson, Akutina and Eiff (2023), [Zenodo version 1](https://doi.org/10.5281/zenodo.10426148). The changes include a common spatial mask, subtraction of the first 256 frames' mean at each site and component, POD reconstruction and visualization. The source data and this adapted figure are licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). See the [study notes](work/experiments/rev7/study/README.md) and the plotting engine's [MIT license](work/experiments/rev9/fig/engine/ENGINE_LICENSE.txt).

Obtain Hl_pPIV.mat from the source above, keep it **outside the clean extraction** and pass its local path. In addition to the offline requirements, use the R8 native toolchain below, Matplotlib, ContourPy, Pillow, pdfLaTeX and Poppler's pdftoppm.

~~~sh
python3 -B verify_R9.py --native-figure /path/to/Hl_pPIV.mat
~~~

The native check uses temporary copies, checks the MAT digest, repeats R7 preparation, compiles the schedule B driver and regenerates the figure and its layers from the replayed fields. It compares the archived and regenerated CSV and JSON records and compares the one-page PDFs at 300 dpi. Differences in library versions, compilers or fonts may affect exact matches. This is a strict reproduction check on the recorded platform. It never runs the timing loop. For editable outputs use the standalone instructions linked above in a second extraction.

The Figure 15 directory contains source code, the final PDF, a rank history, replay diagnostics and scalar summaries. It omits the PIV file, input matrix, factors, reconstructed arrays and individual contour layers. Earlier instructions below refer to their respective revisions.

## Verify the R8 numerical records

Start in a clean extraction with Python 3.11, NumPy and the Poppler commands pdfinfo, pdffonts and pdftohtml on PATH. Keep Python assertions enabled. Run the following before creating any files here.

~~~sh
python3 -B verify_R8.py
~~~

The default check runs the R7 checks below, including SHA-256 and membership for this entire extraction. It reruns targeted.py and mixed.py from the archived records and compares every field in their JSON files. It checks the two stored transition summaries against each other, the recorded route, the bound and the relative errors. It also checks the squared projections in neighbor.json. The optional commands below regenerate those summaries from the actual input or factors. The default check needs no compiler, network or raw data. Run verify_R4.py separately for the earlier suite. Figure numbering and the renderer are unchanged from R7.

### New files in work/experiments/rev8

- **Open-channel transition.** On schedule B, the 176th snapshot produced an H output. R was entered before appending snapshot 177. The estimate targets the defect of the stored representation immediately after conversion. The entry_result.json value dW_hypothetical refers to a separate expansion. The Python calculation in channel_entry.py uses integer products on a common dyadic scale before rounding the ratios and norms. The secondary C++ calculation uses two-component arithmetic and records its results in secondary/check.csv. Both checks use the same update implementation. This single post hoc comparison provides no prospective guarantee or interval certificate.
- **Simulated wake.** The batch spectrum in diagnostics/cfd/per_mode.csv under work/experiments has its smallest relative gap at the 128–129 split. The arrays in neighbor.json give the sign-aligned difference norm, its signed projection onto the normalized adjacent batch vector and the fraction of the squared vector difference along that direction. U and W identify spatial and temporal vectors. The label explicit denotes H. These fractions concern vector differences only. They do not partition the pressure-response discrepancy.
- **Recorded timings and pressure diagnostics.** targeted.py uses 50,000 paired resamples as a secondary check. The primary intervals in rev7/study/summary.json use 20,000 draws with a different seed. The script also checks rank-dependent pressure responses and the precision intervention. mixed.py chooses the faster fixed H or R by the full-stream mean within each case and sums the recorded block means in milliseconds. The order is fixed, D and OA. The 16 blocks with q=1 belong to the same eight streams as the 64-block totals. They share histories and do not constitute independent trials. Neither script launches a timing campaign.

### Optional native checks

Use a second, writable extraction. The recorded platform used Apple Silicon macOS, Apple Clang with the macOS SDK, Accelerate, Homebrew libomp, Python 3.11, NumPy and SciPy. Exact factor hashes, sample fingerprints and small residuals can change with the platform and libraries. The following examples assume the current directory is the clean extraction. Set WORK to the absolute path of the second extraction.

~~~bash
export WORK=/path/to/working/extraction
(
  cd "$WORK/work/experiments/rev7/study" &&
  python3 -B prepare.py > new_input.sha &&
  diff input.sha new_input.sha
) && python3 -B verify_R8.py --native-channel "$WORK/work/experiments/rev7/study/input.bin"
~~~

The preparation script uses a local Hl_pPIV.mat if present and otherwise downloads it with curl under the source terms in the study instructions. The checker verifies the input digest, builds in temporary directories and checks all 288 scheduled steps and 90 output fingerprints. The second driver stops before append 177, compares 54 outputs and rebuilds the two-component calculation from the arithmetic code in rev3/independent/entry320/dd.cpp. Neither driver runs timing trials.

For the adjacent-mode check, first complete native.sh in the working copy as explained below. Then run from the clean extraction

~~~bash
python3 -B verify_R8.py --native-neighbor "$WORK/work/experiments/diagnostics/cfd"
~~~

The factor files batch.bin, oa.bin and explicit.bin must match the hashes in rev6/ranktest/rank_curve.py. The additional --native-map option has the same requirements as the R7 instructions below. None of these input matrices or factor files are distributed here.

## Verify the R7 additions

From a clean extraction, use Python 3.11, NumPy, and Poppler with pdfinfo, pdffonts and pdftohtml on PATH. Keep Python assertions enabled. Run the following command before generating files in the archive.

~~~sh
python3 -B verify_R7.py
~~~

It checks every entry in SHA256SUMS.txt and rejects extra files. It also runs verify_R6.py, checks the stored pressure diagnostics and archived measurements, validates Figure 10, and runs the transfer analysis in read-only mode. It uses no network, input snapshots, compiler or timed trials. Run verify_R4.py separately to repeat the earlier statistical and numerical checks described below. Keep one clean extraction for verification and use another for new calculations. The tests apply to the recorded runs. They cannot establish the provenance of a manifest replaced together with all its files.

### Three checks in work/experiments/rev7

- [map](work/experiments/rev7/map/intervention.tex) records the precision intervention on the forced R path with DGESDD, including the signed change in the direct pressure map. The file map_review.json stores the independent calculation by audit_maps.py. The denominators in mismatch_J_over_observed_change, mismatch_L_over_observed_change and mismatch_G_over_observed_change are the norms of the observed changes between runs. Subtraction on the original path uses the original error as its denominator. The verifier checks the normalizations, rank thresholds and printed values against the recorded norms, the R4 dense solver table and the R6 precision results. It checks the 20 timing pairs against the hardware counters after excluding the three diagnostic runs.
- [plate](work/experiments/rev7/plate/README.md) contains Figure 10 for the **compressed solver**. It uses the 800 rank records in rev6/ranktest. The pressure comparison in map used a different solver. The verifier compares every curve and marker against the CSV and checks the plate, layer digests and stroke widths. The optional TeX excerpts in map and plate need the article's macros.
- [study](work/experiments/rev7/study/README.md) tests the frozen rule on a separate measurement record. Two output schedules reuse the same 320 columns. The protocol and input digests, crossover order, per-append audits, batch references, accepted and rejected attempts, hardware counters and summary accompany the scripts. The first counter column replaces the process ID with zero. The verifier recreates the schedule and checks the recorded attempts, eligibility, means and paired intervals. The raw MAT file and input.bin are excluded. To regenerate inputs and run fresh trials on compatible hardware, follow the study instructions in a working copy. The build uses the CPU headers in work/experiments/cross.

### Optional comparison with regenerated pressure factors

Use the replay instructions in [PRESSURE.md](PRESSURE.md) in a second extraction. Regenerate the native states through the rev6/precision step, which also repeats the precision timing experiment. From the **clean** extraction, run

~~~sh
python3 -B verify_R7.py --native-map /path/to/working/extraction
~~~

The extra step computes the signed map changes from the regenerated states and compares every value with map_review.json. Library changes can affect the last digits or fail the exact factor checks. The default offline check reads the recorded norms and needs no state binaries.

### Figure numbering

The portable renderer uses the R7 order. Figures 1–9 retain the R6 numbering. The file publicplots/order.json lists one source per R7 figure, starting at one. Integers refer to the legacy scripts in publicplots. The entry `plate` selects the reviewed Figure 10 PDF.

| R7 | R6 | Source | Quantity |
|---|---|---|---|
| 10 | — | plate | Pressure reconstruction and map discrepancies |
| 11 | 10 | 11 | Kinetic energy and enstrophy |
| 12 | 11 | 12 | Reconstructed vorticity |
| 13 | 12 | 13 | Phase-conditioned transverse velocity |
| 14 | 13 | 7 | Time saved by direct rotations |

By default publicplots/render.py copies the reviewed pressure plate unchanged. Add `--rebuild-pressure` to regenerate and verify Figure 10 in a temporary directory, or use the [standalone commands](work/experiments/rev7/plate/README.md). Rebuilding that plate requires Matplotlib, Pillow, pdfLaTeX and Poppler. Only Figure 7 requires the external MODULO archive.

## Earlier numerical records

See [PRESSURE.md](PRESSURE.md) for the new pressure and timing checks and instructions for verify_R6.py.


This numerical supplement contains the benchmark records, selected native drivers, error diagnostics and figure inputs for OA-iSVD. The directories under work/experiments identify experiment groups. R4 adds tests on temporal orthogonality, an output correction, a simulated cylinder wake, translating vortices and a measured wake. The tests reuse two of the earlier streams. Repeated runs quantify timing variability on the same inputs.

[BASE.md](BASE.md) describes the earlier experiments and their reproduction. [DATA.md](DATA.md) defines inputs, schedules, units, thresholds, accuracy tests and timing boundaries. No original PIV or simulated wake snapshot files are bundled. Two recorded synthetic vortex arrays are included to preserve their exact binary64 values. The archive also includes derived diagnostics, phase averages and contour values.

## Check the stored measurements

Use a clean extraction, Python 3.11 with NumPy and enabled assertions. Run commands from the directory containing this file. No network access, raw wake fields or compiler are required.

~~~sh
python3 -B verify_R4.py
~~~

This runs the original verifier, including checks of SHA256SUMS.txt and transfer identities. It also reruns the statistical analyses of the four-method comparison and checks the conversion estimates, operator errors, sensitivity ratios, decision margins, modal discrepancies, phase averages and enstrophy results against the stored records. The expected final message is “All R4 archive checks passed.” These checks use the recorded trials. Repeating a timed experiment requires the machine-specific steps below.

## Find the numerical evidence

All paths in this list start at work/experiments.

- rev4/post/tests/protocol.md specifies the supplementary timing experiment. H continues explicit accumulation, R uses recovery, N corrects the accumulated spatial rotation C once before forming Z, and O corrects only the returned temporal factor at each output. The first 320 snapshots are common. The elapsed times cover the remaining 192 appends. For each input and output period, 20 matched quartets compare the four methods. The records in rev4/post/verification include per-attempt wall times, accepted-core checks, paired summaries and the separate accuracy audit. Use each experiment's own controls.
- rev4/post/sign checks how the inner product of the residual with the first-order change in the reconstructed matrix affects the direction of the change in residual norm. rev4/post/precision re-evaluates temporal orthogonality with compensated dot products. The audit uses 96 distinct requests. Requests every 12 appends coincide with a subset of those every four.
- rev4/usecase/protocol.md describes the retrospective diagnostics. The entry estimates use 240 probes to cross-check the earlier paths. Prediction errors against stored and returned factors appear in chi_entry.csv. The measured bounds depend on rounding residuals. They are available only after the corresponding operations.
- diagnostics/field and diagnostics/projector.csv cover the two-component trajectories. diagnostics/cross decomposes streamwise velocity alone and projects the simultaneous transverse component. The records marked B are batch calculations. Z is the additional control defined in [DATA.md](DATA.md).
- diagnostics/cfd and rev4/usecase supply per-mode back-projection errors, pressure-response maps and worst-case gains. The fields marked forced bypass the normal safeguards, explicit denotes H and oa denotes OA-iSVD. The pressure is simultaneous with the velocity. A normalized sensitivity of the response map cannot establish forecast accuracy.
- rev4/margin.py checks the ranks required for kinetic energy and enstrophy, including a perturbation at the limiting rank. diagnostics/phase.csv and diagnostics/phasecheck.py give the PIV phase comparisons. These decisions refer to the recorded data. The phase and reconstruction use the same pair of modes.

- rev4/paired compares the structured update with a version that always selects the dense core solver. The normal and corrected entry estimates share each solver's own histories. The driver generates a temporary modified header in a separate directory.
- rev4/ledger separates the effects of the stored basis, core solver, coordinate updates and output rounding on the temporal Gram defect of the simulated wake. The 168 logged appends match the earlier forced path. sources.csv contains signed projections and entries as well as norms. The terms can cancel, so their individual norm ratios need not sum to one. The intervals in ledger.csv use the recorded contributions after the fact. The contour arrays in rev4/plots/terms.npz are in units of 10⁻⁶. Both residual images in the last column are magnified by 500 for display. The arrays in wake.npz retain the separate two-mode and dual-map diagnostics.
- The separate Z control changes only the coordinates at entry and restores the original spatial rotation for subsequent updates.
- rev4/kernels compares the original structured solver, uncompressed secular rotations and dense DGESDD cores for the entire simulated wake. Run bash run.sh inside that folder after the native and extended checks. The separate guard.sh tests a stricter check on nonfinite inputs. See the [kernel notes](work/experiments/rev4/kernels/README.md).
- rev4/pressure checks seven copies of the H state on correlated prefixes of the simulated wake. Diagnostic conversions to R and N take place on those copies only. [The pressure notes](work/experiments/rev4/pressure/README.md) explain construction of the response, the order of centering and the independent numerical checks. This experiment is distinct from bypassing the safeguards for the entire stream.
- rev4/monitor checks all 4,512 set II appends and another 168 set I appends on the same simulated wake. [The spectrum notes](work/experiments/rev4/monitor/README.md) describe the 90% rank and the comparison with the most recently requested rank. This audit checks the stored spectrum at each intervening append. It does not form or verify the unrequested vectors.
- rev4/qr compares OA-iSVD (plain), a QR update with SVD at requested outputs only (qr), and QR with spectrum evaluation also between requests (monitor). The two output periods are four and 60. Only the last control supplies a new QR spectrum at each append. The supplemental QR audit uses the first set II PIV stream. The label monitor here identifies a QR comparator, distinct from the separate OA spectrum audit in rev4/monitor.

## Draw the figures

The legacy renderers use NumPy and Matplotlib. [publicplots/README.md](publicplots/README.md) gives the installation details. For Figure 7, obtain [Ex_5_TR_PIV_Cylinder.zip](https://osf.io/47ftd/) from the [MODULO database](https://doi.org/10.17605/OSF.IO/5NA4H) under the source terms. Set PIV to its absolute path and leave it compressed. Omit the --piv option from both commands to skip that figure. All other figures need only the bundled numerical records, plotting arrays and scripts.

~~~bash
export PIV=/path/to/Ex_5_TR_PIV_Cylinder.zip
python3 -B publicplots/test_plots.py --piv "$PIV"
python3 -B publicplots/render.py --piv "$PIV" --out figures
~~~

Append --tex to the render.py command to use a local LaTeX installation. The portable scripts use independent layouts. Typesetting and interpolation may differ from the paper. The historical scripts under work/experiments in diagnostics/plot.py, rev4/plots/fields.py and rev4/plots/terms.py require KIT to point to an external drawing library. The portable scripts do not need it.

## Replay the additional numerical tests from the inputs

Use a second, writable extraction. Keep the first extraction unchanged. The replay writes intermediate matrices, builds executables and replaces tables. Reserve at least 3 GB of free disk space. The native scripts target Apple Silicon macOS, Apple Clang, the macOS SDK, Accelerate and Homebrew libomp. Install Python 3.11, NumPy and SciPy. Provide python and python3 on PATH for the same environment. The scripts use a single CPU thread. Confirm the source digests as described in [BASE.md](BASE.md). For the simulated wake, obtain [cylinder_nektar_wake.mat](https://github.com/maziarraissi/PINNs/blob/932f50a2d8ef4e80d1456bbae6887a73ff5166ef/main/Data/cylinder_nektar_wake.mat) under the source terms.

Run the following in the writable extraction.

~~~bash
export PIV=/path/to/Ex_5_TR_PIV_Cylinder.zip
export WAKE=/path/to/cylinder_nektar_wake.mat
bash native.sh
python3 -B /path/to/clean/extraction/compare_native.py "$PWD"
~~~

The replay rebuilds the input matrices and the order-320 transition, checks earlier conversion probes, runs the field and response calculations and audits all four output strategies. The comparison checks 29 regenerated files against the clean extraction. It checks array identity inside NPZ containers and byte identity for other files. All 29 matched in the original environment. A library change can affect the last bits and the signs of singular vectors. Use the numerical tests and library versions to investigate any differences. Process identifiers are replaced by zero in the R4 hardware counters. The original campaign digests in the verification folders may also refer to local executables or build inputs from those trials. SHA256SUMS.txt covers exactly the distributed files apart from the manifest itself.

To rerun only the additional timing comparison after the numerical replay, use a disposable working copy on compatible hardware. Close other compute-intensive applications before timing. The program saves the audit, generates the order and checks fingerprints before interpreting timings. Its counter checks depend on macOS. Elapsed times will vary.

~~~bash
(cd work/experiments/rev4/post && bash execute.sh && python3 -B tests/accuracy.py)
~~~

The earlier QR, segment and original paired experiments have separate instructions in [BASE.md](BASE.md). The published trial medians, changes of means and intervals refer to the logged runs. The numerical replay does not repeat those timing campaigns.
## Reproduce the additional controls

After native.sh finishes, you can extend the numerical replay on the same working copy. Allow for additional storage and time to generate the batch-reference cache. The following script runs the paired core-solver, simulated-pressure, monitoring and PIV QR accuracy controls. It builds any missing reference spectra and first six spatial modes in the working copy. No timed QR trials are started.

~~~bash
bash extend.sh
python3 -B /path/to/clean/extraction/compare_native.py "$PWD" --extended
~~~

The extended comparison covers the original 29 checks and ten further regenerated tables plus the six-panel contour arrays. The QR replay compares the numerical records of all six audits, excluding elapsed times and hardware counters. A different environment may give different diagnostics and should be investigated before reusing the reference tables.

For fresh QR timing, use the reference cache built by extend.sh. In particular, all 480 files for PIV prefixes 33 to 512 are needed. The runner writes logs and appends to the order and timing records. Always create a new sibling directory for a new timing run as shown below. Use the same compiler and device settings as for the native tests.

~~~bash
(
 source work/experiments/env.sh
 cd work/experiments/rev4
 mkdir qr-fresh &&
 cp qr/{bench.cpp,build.sh,run.py,analyze.py} qr-fresh/ &&
 cd qr-fresh &&
 bash build.sh && python3 -B run.py && python3 -B analyze.py
)
~~~

Each output period has 24 matched triplets with all six method orders equally represented. The checks in check_extra.py compare per-step and total elapsed times and probes against raw compressed CSV records, then verify the accepted attempts using the archived process-counter pairs. The program analyze.py uses 20,000 paired resamples per period. The primary comparison uses trials that passed the operating system counter checks. The first-attempt analysis includes failed counter checks to assess sensitivity to that choice.
