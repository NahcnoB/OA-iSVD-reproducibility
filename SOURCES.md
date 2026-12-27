# Data sources and attribution

The native run obtains third-party inputs from their original hosts. The source files and the twelve cylinder products in [derive.txt](derive.txt) stay outside this checkout. The repository includes algorithm diagnostics, summary statistics, performance logs, the synthetic vortex inputs and the two reference figures described below. Follow the terms of each data provider for subsequent use. A successful checksum confirms the file version only.

## Measured cylinder wake

M. A. Mendez, [MODULO Database](https://doi.org/10.17605/OSF.IO/5NA4H), [Ex_5_TR_PIV_Cylinder.zip, version 1](https://osf.io/47ftd/). See also the [experimental study](https://doi.org/10.1088/1361-6501/ab82be). The ZIP contains 13,200 two-component fields on a 71 by 30 grid. The replay uses selected windows. It reconstructs the transverse fields for the two rank-six panels and the phase-conditioned statistics. It does not interpret the software license of a separate library as permission to redistribute the measurements.

## Simulated cylinder wake

M. Raissi, [PINNs cylinder_nektar_wake.mat at revision 932f50a](https://github.com/maziarraissi/PINNs/blob/932f50a2d8ef4e80d1456bbae6887a73ff5166ef/main/Data/cylinder_nektar_wake.mat). The replay keeps the sites with x at most 5 and uses 200 snapshots. The [repository notice](PINNs-LICENSE.txt) is included for attribution. The workflow makes no separate grant of rights to the data. The two stored Gram defect matrices and the pressure error curves are numerical diagnostics. The MAT file, raw fields and modal arrays are omitted.

## Open-channel PIV

Michele Trevisson, Yulia Akutina and Olivier Eiff, [Zenodo record 10426148, version 1](https://doi.org/10.5281/zenodo.10426148), 2023. The full run obtains Hl_pPIV.mat and uses frames 1–576. [Figure 15](reproduction/work/experiments/rev9/fig/Figure15.pdf) is an adaptation under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The adaptation applies a common mask and a reference mean, computes truncated velocity reconstructions and residuals, and plots contours and rank histories. Preserve the credit, change notice and applicable share-alike terms when sharing this adaptation. See the [figure notes](reproduction/work/experiments/rev9/fig/README.md).

## Other records

Figure 10 displays rank-dependent diagnostics. Its [input curves](reproduction/work/experiments/rev7/plate/rank_curve.csv) and reference PDF accompany the plotting scripts. The two synthetic vortex binaries and the QR logs are study records. The [pressure](reproduction/work/experiments/rev7/plate/engine/ENGINE_LICENSE.txt) and [channel](reproduction/work/experiments/rev9/fig/engine/ENGINE_LICENSE.txt) rendering libraries retain their MIT notices. No single license is asserted over all of these materials.

[fetch_sources.py](fetch_sources.py) records all three URLs and expected SHA-256 values. It follows HTTPS redirects, verifies each file before use and rejects a mismatched cache entry without replacing it. The optional OSF_PUBLIC_DNS=1 lookup sends only the public OSF storage hostname to Google Public DNS. The signed download link is never passed to the DNS service.
