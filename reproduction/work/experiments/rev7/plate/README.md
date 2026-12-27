# Figure 10. Pressure reconstruction and response maps

The reviewed vector plate is `Figure10.pdf` at 166 mm. The files `Figure10.png` and `Figure10_gray.png` are proofs. The optional manuscript text in `insertion.tex` uses the existing OA-iSVD macro. The figure applies to the compressed solver on the final 200-snapshot simulated wake. R was forced from initialization for the diagnostic trajectory. OA-iSVD used the usual safeguards. Each rank is a truncation of the same final state.

The local copy of `rank_curve.csv` is identical to `work/experiments/rev6/ranktest/rank_curve.csv` in the R6 numerical archive. The archived `rank_curve.py` defines the residuals and rankwise batch reference. The direct pressure reconstruction uses the first r columns. The full dual is formed before selecting columns. The two curves in panel (a) agree visually through rank 199, with different endpoints at rank 200. In (b) each comparator is the direct batch map at the same rank. In (c) the dash-dotted curve compares the two OA-iSVD maps with each other. All four discrepancies in panels (b,c) are divided by the spectral norm of the direct batch map at the same rank.

## Reproduction

Use Python with NumPy, Matplotlib and Pillow, pdfLaTeX with standalone, TikZ and newtx, and Poppler command-line tools. The engine and its MIT notice are included. No Tecplot installation or machine-specific path is required.

Check the existing files by running `python3 -B verify.py`. This verifies the manifest, every plotted value and marker against the CSV, and stroke widths in the reviewed PDF. The last test expects the stream layout used by this Matplotlib and pdfLaTeX build.

To regenerate in a separate copy of this directory, run `python3 -B draw.py` followed by `python3 -B verify.py`. Regeneration replaces the copy's plate and manifest. The three DAT files contain all ranks and separate zones for the markers. The generated `Figure10.tex` and adjacent layer PDFs are sufficient for typesetting. The generated `metrics.json` contains selected full-precision values. PDF metadata can differ after rebuilding.
