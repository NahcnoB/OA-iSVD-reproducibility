# OA-iSVD reproducibility index

The numbers below follow the R10 manuscript. Folder names identify the experiments that produced the records. Start with the [archive guide](../../../README.md) for verification commands and the [data dictionary](../../../DATA.md) for units, schedules and accuracy limits.

**Checking a result.** Use the archived measurements and numerical audits in a clean extraction. The verification scripts recompute statistics without running new timing trials. The [timing notes](timing/README.md) cover retries in Tables 11 and 15 and differences in the checks used in Table 14.

**Repeating a calculation.** The [example](driver/run.py) uses bundled vortex data. For full experiments, use a separate, writable copy. The [native instructions](../../../BASE.md) describe the original single-threaded Apple Silicon environment, Apple Clang, Accelerate and libomp. The [pressure guide](../../../PRESSURE.md) lists additional replay steps. Hardware, numerical libraries and system load can affect timings and exact matches.

## Algorithms

| Algorithm | Implementation | Evidence |
|---|---|---|
| 1. Update at each arrival | [Selection and conversion](../cross/build/pared.hpp), [direct update](../cross/build/update.hpp) and [accumulated updates](../cross/build/core.hpp) | [Recorded routes](../paper/verification/routes.csv) and [set II replay](../paper/demo.py). The [example driver](driver/README.md) adds checks for nonfinite values. Timings use the original implementation. |
| 2. Signed Gram error replay | [Local contributions](../rev4/ledger/transport.cpp) and [propagation](../rev4/ledger/split.py) | [Source terms](../rev4/ledger/sources.csv) and [closure and bounds](../rev4/ledger/ledger.csv). This retrospective replay uses stored states outside the update timer. |

## Figures

Use [render.py](../../../publicplots/render.py) for Figures 1–14. Its [ordering file](../../../publicplots/order.json) translates the older numbering in [plot.py](../../../publicplots/plot.py) and [extra.py](../../../publicplots/extra.py). Portable layouts can differ from the manuscript. Figure 15 has a separate renderer.

| Figure | Plotted result | Records and checks |
|---|---|---|
| 1 | Recovery after different histories | [Plot data](../../../publicplots/data/history.csv) and [450 matched requests](../paper/verification/matched.csv) |
| 2 | Correction at entry | [Plot data](../../../publicplots/data/correction.csv), [corrected runs](../rev2/analysis/polar.csv) and [perturbation control](../rev2/analysis/sham.csv) |
| 3 | Four branches after column 320 | [Plot data](../../../publicplots/data/branches.csv) and [output audits](../rev3/verification/check.csv) at `q=4` |
| 4 | Propagation of the temporal defect | [Three plotted intervals](../../../publicplots/data/bounds.csv) from the [full replay](../rev2/analysis/interval.csv) in Table 8 |
| 5 | Temporal Gram entries at column 200 | [Signed arrays](../../../publicplots/data/gram.npz) and [peak and tail statistics](../rev2/analysis/gram.csv) |
| 6 | Spectral crossing at column 541 | [Plot data](../../../publicplots/data/continuation.csv) and [continuation records](../paper/verification/extension.csv) |
| 7 | Six-mode wake reconstructions | [Reconstructed transverse fields](../../../publicplots/data/six_modes.npz) and [two-component residuals](../rev2/analysis/fields.csv). Redrawing requires `Ex_5_TR_PIV_Cylinder.zip` from MODULO. |
| 8 | Spatial modes recovered from temporal coefficients | [Curves](../rev4/plots/wake.npz) and [per-mode diagnostics](../diagnostics/cfd/per_mode.csv) |
| 9 | Mode 114 and its pressure response | [Fields](../rev4/plots/terms.npz) and [signed contributions](../rev4/ledger/wake.py). The last column magnifies residuals by 500. |
| 10 | Pressure residuals and maps by rank | [Rank sweep](../rev6/ranktest/rank_curve.csv) and [plate instructions](../rev7/plate/README.md). The renderer copies the [PDF](../rev7/plate/Figure10.pdf) unless given `--rebuild-pressure`. |
| 11 | Energy and enstrophy in velocity order | [Cumulative fractions](../rev4/plots/vortex.npz), [rank margins](../rev4/margin.csv) and [perturbation test](../rev4/margin.py) |
| 12 | Vorticity at snapshots 256 and 512 | [Six fields](../rev4/plots/two.npy) from the [curl and reconstruction calculation](../rev4/margin.py) |
| 13 | Phase-conditioned transverse velocity | [Phase averages](../rev4/plots/piv.npz), [statistics](../diagnostics/phase.csv) and [bin checks](../diagnostics/phasecheck.py) |
| 14 | Savings from direct rotations | [Plot data](../../../publicplots/data/blocks.csv) and [mean block times](../paper/verification/mixed.csv). The faster fixed comparator is chosen per block here and per stream in Table 11. |
| 15 | Open-channel PIV and the 99% energy rank | [PDF](../rev9/fig/Figure15.pdf), [rank history](../rev9/fig/ranks.csv), [deficits between requests](timing/summary.json), [residuals](../rev9/fig/metrics.json) and [replay instructions](../rev9/fig/README.md). Both truncations use the factors at column 182. Redrawing requires `Hl_pPIV.mat`. |

## Tables

The continuous and segmented experiments have different clocks. The reported update times exclude the initial batch SVD and acquisition waits. Accuracy audits run separately. See the [timing definitions](../../../DATA.md) before comparing results.

| Table | Comparison | Records and analysis |
|---|---|---|
| 1 | Conversions among D, H and R | [State transitions](../cross/build/pared.hpp) and [coordinate formation and recovery](../cross/build/core.hpp) define the operations. |
| 2 | Output schedules | [Block definitions](../../../DATA.md) and recorded requests for [set I](../paper/verification/ab_audit.csv) and [set II](../paper/verification/cross_audit.csv) |
| 3 | Accuracy at requests | Select `plain` in the two audits above. [Analysis](../paper/analyse.py) gives the [maxima](../paper/verification/summary.json). A [separate check](../rev4/monitor/summary.csv) covers spectra between requests. |
| 4 | Spectral weights and alignment | [Conversion records](../rev4/paired/effect.csv) and [estimates](../rev4/paired/effect.py). Use the eight IDs ending in `R` for each solver. |
| 5 | Conversion at column 320 | [Entry measurements](../rev3/independent/entry320/entry.csv) and [verification](../rev3/independent/entry320/verify.py). Use `d_stored` before output rounding. |
| 6 | H, R and N over 192 updates | [Timed triplets](../rev3/verification/attempt.csv), [analysis](../rev3/tests/report.py) and [results](../rev3/verification/table.csv) |
| 7 | Correction at each output | [Separate timed quartets](../rev4/post/verification/attempt.csv), [analysis](../rev4/post/tests/report.py) and [results](../rev4/post/verification/table.csv) |
| 8 | Bounds over 528 appends | [Bounds B1–B3](../paper/verification/bounds.csv) use `triangle`, `signed` and `directional`. [Local intervals](../rev2/analysis/interval.csv) give `upper` from the [recurrence](../rev2/budget.py). Separate the 168 forced `Craw` steps from the 360 controlled steps. |
| 9 | Pressure response at column 200 | [Gain and attained fraction](../rev4/usecase/sharp.csv) and [direct and dual maps](../rev4/usecase/map.csv). Select `block=all` and, for the maps, `norm=op`. |
| 10 | Three forced recovery paths | [Per-solver results](../rev4/kernels/maps.csv), [map calculation](../rev4/kernels/maps.py) and [solver settings](../rev4/kernels/README.md) |
| 11 | Continuous stream times | [Set I in milliseconds](../paper/verification/ab_times.csv), [set II in seconds](../paper/verification/cross_times.csv), [paired analysis](../paper/analyse.py) and [summary](../paper/verification/summary.json) |
| 12 | Cutoff sensitivity | [Accepted times](../rev2/analysis/times.csv), [counters](../rev2/analysis/counters.csv) and [analysis](../rev2/analysis_new.py). Cutoff `99` excludes R on this schedule. |
| 13 | QR at intervals 4 and 60 | [Attempts](../rev4/qr/attempts.csv), [accuracy audit](../rev4/qr/audit.csv), [analysis](../rev4/qr/analyze.py) and [results](../rev4/qr/report.csv). The QR runs compute spectra on request (`qr`) or at every append (`monitor`). |
| 14 | Direct implementations over six eligible conditions | [Segment attempts](../paper/verification/segment_counters.csv), [accepted totals](../paper/verification/seg_times.csv), [accuracy audit](../paper/verification/seg_audit.csv) and [recalculation](../../../verify.py). The HSSPACK kernels and adapter are external. The dense direct update failed the singular-value test on the simulated wake, so the comparison excludes that input. |
| 15 | Open-channel schedules A and B | [Protocol](../rev7/study/protocol.md), [timed attempts](../rev7/study/attempts.csv), [accuracy audit](../rev7/study/audit.csv), [analysis](../rev7/study/analyze.py) and [summary](../rev7/study/summary.json). Here `O` means OA-iSVD and `N` disables recovery. |

The **pressure precision experiment** in Section 8.1 uses forced recovery with DGESDD. The [three precision variants](../rev6/precision/results.json), [signed changes](../rev7/map/map_review.json) and [paired timings](../rev6/precision/times.csv) belong to this experiment. Figure 10 uses the compressed solver.

## Inputs and reuse

The archive includes [recorded synthetic vortex fields](../../vortex/recorded/) and derived diagnostics. For native replay, obtain the measured and simulated cylinder wake files from the sources in [BASE.md](../../../BASE.md) and the open-channel data from the [study guide](../rev7/study/README.md). Each source retains its own terms. Figure 15 adapts measurements by Trevisson, Akutina and Eiff under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The [plotting engine](../rev9/fig/engine/ENGINE_LICENSE.txt) carries its own MIT notice.
