# Sensitivity of the timing comparisons to retries

Run the following command from the archive root with Python 3.11 and assertions enabled.

```sh
python3 -B work/experiments/rev10/timing/check.py
```

The script uses the standard library and compares the recomputed values with [summary.json](summary.json). It reads stored results offline and leaves the archive unchanged. The [data guide](../../../../DATA.md) defines the inputs, schedules and five accuracy criteria. The checks below concern the 512-column PIV and vortex records and the 320-column open-channel record. The 200-column simulated wake is reported separately in the article.

## Continuous trials

Each timing slot corresponds to one input, schedule, repetition and method. The timer starts after the initial 32-column decomposition and includes every append, representation change, scheduled check, requested output, output probe and release of temporary storage. The fields are already available. These measurements exclude acquisition waits, disk access and the separate numerical audits.

The single-threaded runs used an Apple M1 Pro and Apple Accelerate. The operating system assigned the cores. An attempt passed the core check when user time, system time, instructions and cycles each matched their performance-core counts over the timed interval. After a failed check the same slot was repeated. Rejections below count attempts, so several rejections can belong to one slot.

| Set | Accepted per method | OA rejected / attempted | H | R | D |
| --- | ---: | ---: | ---: | ---: | ---: |
| I | 120 | 13/133 | 22/142 | 22/142 | 35/155 |
| II | 160 | 67/227 | 62/222 | 52/212 | 144/304 |

The [continuous records](../../paper/verification) give accepted elapsed times in milliseconds in `ab_times.csv` and seconds in `cross_times.csv`. The archive labels OA-iSVD as `plain`. For set I the author extracted [retry counts](set_I_retries.csv) from the counter logs, matching each accepted record and wall time to its slot. Only the counts accompany these times. For set II subtract one from `attempts`. The checker verifies the five limits at every scheduled output in the separate audits for all four methods.

For each condition, select H or R by the smaller mean over the 20 accepted trials. R wins throughout except on vortex schedule 2 in set II. Keep this choice fixed for the retrospective sensitivity test. A pair survives if both OA and its selected comparator passed the core check on their first attempt. Compute each method's mean on the surviving pairs **within each condition**, then sum the condition means. Savings equal 100 times one minus the ratio of the OA sum to the reference sum.

| Set | All accepted pairs | Saving | Pairs passing on the first attempt | Saving |
| --- | ---: | ---: | ---: | ---: |
| I | 120 | 10.09% | 93 | 10.02% |
| II | 160 | 4.73% | 102 | 4.88% |

The retained counts vary across conditions. The count for each appears under `by_case`. This subset still conditions on core assignment and cannot recover the elapsed times of rejected attempts in these records. A first attempt follows warm-up and carries no guarantee about cache state. Other processes can compete for shared resources even when the core check passes.

## Open-channel trials and the 99% energy rank

The [open-channel records](../../rev7/study) retain all attempts. O denotes OA, T uses a cutoff of two and N disables recovery. H and R are fixed. Each timing group contains one slot for each of the five methods. R was the faster fixed method on both schedules. The table gives the OA saving relative to R, with the number of matched repetitions in parentheses.

| Selection | Schedule A | Schedule B |
| --- | ---: | ---: |
| Accepted trials | 6.04% (20) | −5.17% (20) |
| First attempt regardless of core assignment | 6.04% (20) | −6.28% (20) |
| OA and R both passed on the first attempt | 6.04% (20) | −5.47% (19) |
| All five passed on the first attempt | 5.13% (17) | −5.60% (17) |

For schedule B the checker subtracts the rank at the most recent request from the current batch rank. It counts arrivals without a request after the first output at column 36. Across 195 arrivals the deficit was zero, one, two or three modes at 70, 90, 30 and 5 arrivals, respectively. Within the third block (columns 177–248, interval six), 17 of 60 arrivals had zero deficit, 31 lacked one mode and 12 lacked two. All five methods supplied the batch rank at every append. The deficit describes the effect of carrying forward an old rank.

## Separate segmented comparison

The direct implementations and OA were timed in segments of 20 appends. State copying preceded the timer and a retry used the same starting state. The [original analysis](../../paper/analyse.py) uses sums of accepted segment times. The direct dense and HSSPACK implementations returned before the sampled Gram check that OA performed every 16 appends. The output probes remained in all three timers. Separate accuracy replays applied the same five criteria. The archived comparison uses the original OA monitoring code. The [nonfinite sample check](../../rev4/kernels/README.md) belongs to a separate diagnostic build.

The dense direct update used DGESDD and dense products. The HSS implementation used the structured secular solver and the `cauchy2hss` and `fastHssmm` kernels from HSSPACK revision `61a222115c41b83cad8deee501cb3f93818961a9`. The C++ driver used Apple Clang with `-O3 -ffp-contract=off`. The HSSPACK sources used GNU Fortran with `-O2` and the Fortran adapter used `-O3 -fopenmp` with one thread.

For each rotation the adapter used a compression tolerance of 10⁻¹⁵. It doubled the leaf count from two until the mean width was at most 128. Each split moved by at most one quarter of the mean width to maximize the relative interlacing gap. A common shift by the middle pole was used when it reduced the maximum estimated cancellation between adjacent poles by at least half. The adapter rebuilt dense diagonal blocks from pole-relative shifts and corrected the adjacent entry across each split. It packed transposed panels of up to 96 right-hand sides for multiplication and replaced the final row of the right product with the secular normalizers.

The archived timings include this packing, correction and assembly work. The archive supports reanalysis of the recorded ratios. Repeating the original campaign also requires the external kernels, integration code and timing drivers. The ratios combine differences in solvers, rotations, memory traffic, checks and output handling.
