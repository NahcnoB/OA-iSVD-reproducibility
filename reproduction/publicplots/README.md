**Numbering.** The legacy numbers below refer to plot.py. Use render.py for R7 manuscript numbering. The pressure plate occupies Figure 10. See the [archive README](../README.md).

# Reproducing the OA-iSVD figures

The script draws Figures 1–8 from numerical outputs of the study. The exported PDFs are 166 mm wide. The principal curves and their legend samples use a line width of 0.75 points (1/96 inch). The script includes an independent Matplotlib layout. Fonts, interpolation on the display grid and PDF encoding can differ from those of the article. The script does not run the flow solver or rerun the timing experiments.

## Run

Use Python 3.10 or later with NumPy and Matplotlib. The tested versions were Python 3.11.15, NumPy 2.4.6 and Matplotlib 3.10.9. A display server is unnecessary. From the directory containing `plot.py`, run

```sh
python -m pip install "numpy>=1.24" "matplotlib>=3.8"
python test_plots.py
python plot.py --out figures
```

These commands check the tables and render all figures except Figure 6. To include Figure 6, obtain the original [Ex_5_TR_PIV_Cylinder.zip, version 1](https://osf.io/47ftd/) from M. A. Mendez, [MODULO Database](https://doi.org/10.17605/OSF.IO/5NA4H). Leave it compressed. Supply its local path to both commands.

```sh
python test_plots.py --piv Ex_5_TR_PIV_Cylinder.zip
python plot.py --piv Ex_5_TR_PIV_Cylinder.zip --out figures
```

Add `--tex` to the plotting command to use a local LaTeX installation with the Computer Modern fonts, type1cm and the Matplotlib TeX dependencies. The default uses Matplotlib mathtext. To draw specific figures, use e.g. `python plot.py --only 2 8 --out figures`. Existing PDFs of the selected names in the output directory are replaced. The script neither downloads the data nor extracts the archive to disk.

## Data and calculations

Floating-point columns in the CSV files store binary64 values as decimal text. The NumPy archives contain numerical arrays only. The right orthogonality defect is the Frobenius norm of the difference between the temporal Gram matrix and the identity. The symbols P and T identify measured wake windows, V identifies translating vortices, and C identifies the numerically simulated wake.

| Figure | Input in data/ | Plotted quantity |
|---|---|---|
| 1 | history.csv | At 450 requests, divide the OA-iSVD defect by the condition indicator or by the fixed-R defect of the identical prefix. Repeated points may coincide. |
| 2 | correction.csv | Each of eight transitions has 15 subsequent requests. Divide corrected and perturbation-control defects by the unmodified defect. For the control, plot the median of the four ratios at each offset within each input. |
| 3 | bounds.csv | The displayed replay intervals P3, V1 and Craw have 60, 60 and 168 updates. The columns B1, upper and delta give the final-scale bound, local bound and measured defect. |
| 4 | gram.npz | Two signed 200 by 200 Gram defects from the simulated wake. Plot the base-10 logarithm of the magnitude of each entry, with the first row at the bottom. Both panels use the range −21 to −10. |
| 5 | continuation.csv | At prefixes 512–640, scale the indicator before recovery by 10¹² and the two defects by 10¹³. The switch occurred at 541. |
| 6 | six_modes.npz and the external OSF ZIP | The arrays v540 and v544 are the transverse components of the six-mode reconstructions on a 30 by 71 grid, in m/s. See the processing details below. |
| 7 | blocks.csv | Columns q1–q4 are percentage savings calculated as 100 times one minus the ratio of the mean direct-rotation time to the faster mean time of H and R for the block. Each mean uses 20 repetitions. |
| 8 | branches.csv | At q = 4, plot 10¹³ times the right defect v at each of 48 requests per method per input, from 324 through 512. The scale is linear. H retains explicit temporal factors, R uses coordinate recovery, N applies a single spatial correction before conversion and Z changes only the coordinate embedding. The 48 open circles for Z in each panel nearly coincide with the solid line for N. |

For Figure 6, the script checks the SHA-256 of the OSF file against `cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908`. It reads MESH.dat in mm and the second velocity column of each required Res file. It subtracts the pointwise mean of frames 1–512 from frames 10268 and 10272. The bottom row subtracts the six-mode reconstruction from the corresponding centered field. All panels share the range −8 to 8 m/s. The colored background uses bilinear interpolation for display. Contours are computed on the measurement grid at −2 m/s (dashed) and +2 m/s (solid). This folder contains no measurement files, measured fields, residual fields or copies of the original images. The residual check in the test uses only the transverse component. The relative residuals reported for the two-component snapshots use a different norm.

The test checks input counts, selected numerical invariants and the ability to draw each panel. It does not establish the accuracy of the upstream factorization or the portability of hardware timings. OpenAI Codex (GPT-6) assisted with writing and checking these plotting scripts.
