# Additional open-channel record

Trevisson, Akutina and Eiff (2023), Zenodo version 1, [data](https://doi.org/10.5281/zenodo.10426148), CC BY-SA 4.0 [licence](https://creativecommons.org/licenses/by-sa/4.0/). See also [the experiment](https://doi.org/10.1007/s00348-024-03797-x). This archive supplies download and preparation code. It omits both the original file and the velocity matrix. The planar PIV file contains streamwise and vertical components above the sphere crests. We stacked u then w in cm/s, flattened each 40 by 52 grid in C order on a common offline mask, and subtracted a per-component, per-site mean. The file's 0.2 s spacing applies to successive vector fields. Both schedules used the same observations. Refer to protocol.md for the frozen comparison, frame numbers, acceptance criteria and measurement boundaries. The time and checksum in lock.txt are local records.

## Verification from the preserved tables

Run from this directory using Python 3 with NumPy.

    python3 -B analyze.py --verify

This validates the order, pairing, counters, five limits, all arrival energy ranks and the bootstrap summaries. Zero PID entries in a distribution copy are placeholders. The digest comparison uses 17 entries per returned factor and the state path. It does not compare every stored bit. The initial prefix has 32 fields. The supplementary stale-rank diagnostic starts only after the first request, and counts intervening arrivals where the last requested rank differs from the current batch rank. It was added after protocol freeze.

## Repeating the experiment

Make a separate writable copy of the entire archive to preserve measured times. Use Apple Silicon macOS with Xcode command line tools, Homebrew libomp, Python 3, NumPy and SciPy. In the copy, run the following commands from this directory.

    export OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE KMP_BLOCKTIME=0 MKL_NUM_THREADS=1
    unset POD_CORE_RECORD
    python3 prepare.py > new_input.sha
    diff input.sha new_input.sha
    bash build.sh
    ./trial > newrun.log 2> counters.csv
    python3 analyze.py

The study uses the CPU kernels in the accompanying cross directory. Metal symbols are linked for compatibility with the common headers. GPU routines are never selected. prepare.py needs an internet connection unless the original MAT file is present. The logs include all attempts. Check the exit status before analysis. The program stops after 100 failed attempts in a slot. Timing values depend on the operating system and other processes. A quiet machine is preferable. Process counters verify core type during an accepted interval, with no control over use of shared resources by other jobs.

The order file contains one condition and five method identifiers per paired repetition. O is the unchanged rule, T allows screened recovery from q=2, N uses D for q=1 and H otherwise, H and R are fixed. The N identifier here is unrelated to the Newton correction in the main text. The two fixed methods retain the standard hard stops. Their path choices differ from the guarded policy. A and B differ only in the third block. Positive values of the vs entries in summary.json favor O. Each array contains a percentage, its lower and upper percentile limits and the count of paired wins over the comparator selected on the original sample. The fixed comparator is reselected within each bootstrap draw. No uncertainty interval represents variation over new flows.
