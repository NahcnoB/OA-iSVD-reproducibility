# Figure 15

Figure 15 uses planar measurements by Michele Trevisson, Yulia Akutina and Olivier Eiff (2023), [Zenodo version 1](https://doi.org/10.5281/zenodo.10426148). The reference mean was removed, the fields were decomposed and truncated, and residuals and rank histories were plotted. Figure 15 is an adaptation under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). The plotting engine retains its own license.

## Reproduction in a writable copy

Use the documented Apple Silicon toolchain for the archived update, Python 3.11, NumPy, SciPy, Matplotlib, contourpy, Pillow, Poppler and pdfLaTeX with TikZ, standalone and newtx. Verify the unmodified archive first. From the directory containing this README, put the public Hl_pPIV.mat in ../../rev7/study, then run

    python3 -B replay/replay.py --bundle ../../../.. --mat ../../rev7/study/Hl_pPIV.mat --out replay
    python3 -B draw.py --study ../../rev7/study
    python3 -B verify.py --study ../../rev7/study

If the manual script is run outside the distributed archive, pass an extracted archive root as --bundle. Use the supplied R9 archive verifier for the alternative temporary-directory workflow. No timings are collected. The raw MAT file, NPZ, mask and field layers are generated locally or supplied separately. Sampling 17 elements per factor checks selected entries only. Tests on unmodified native factors and exact probe agreement can depend on platform and numerical libraries.

## Reading the figure

The recorded output at n=182 (file frame 438, one-based) in schedule B supplies both truncated reconstructions. Only the integer rank from n=176 is carried forward for the counterfactual. The current factors are used for both. The plotted components use velocity in cm/s and coordinates in cm. The MATLAB array y represents height z. All four panels have equal physical horizontal and vertical scales. The two symmetric color scales cover all plotted values. Gray cells touch at least one missing site, using all 576 fields for the offline mask. mask.dat records this mask in the row order of the field layers. A finite zero placeholder at a masked node is excluded by the renderer and contour generator and must never be interpreted as an observation.

The 99% criterion and relative norms labelled prefix or column use both components at the 2,024 valid sites. Signed fields show the streamwise component only. The steps use r99 at each individual update. Red squares pick out the last request of block two and the first of block three. They do not identify every output in the complete record. r99 is the first rank at which the cumulative squared singular values reach 99% of their sum. Missing held values before the first request are blank. The offline count tests whether a previous rank would be too small for the current spectrum. It does not use a previous basis.

The local engine uses Python numerical layers and TeX. Its project-specific mask extension is in engine/mpl_layers.py. verify.py checks the field data against an independent batch SVD, the gray mask pixel by pixel, all 288 ranks, all line and marker coordinates, the effective line width and the files covered by Figure15.check.json.
