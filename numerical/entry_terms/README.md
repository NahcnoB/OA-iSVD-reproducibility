# Change in the full pressure map at entry

Run these commands from the root of the numerical supplement. Use the archive and velocity and pressure file specified in the entry instructions. Choose a new output directory. If the first command has already run with `--keep-states`, run only the second.

```sh
python3 -Bu entry/run.py ARCHIVE WAKE_MAT NEW_OUTPUT --keep-states
python3 -Bu entry_terms/entry_terms.py NEW_OUTPUT
```

The second command reads `reference.csv` and the retained states in `NEW_OUTPUT`. It writes `NEW_OUTPUT/entry_terms.csv`. It uses the existing integer products in `shear/response.py`. The seven comparisons use overlapping prefixes of one simulated wake. The spectral screen excludes recovery at each of these prefixes.

At each prefix, H retains the incoming temporal factor V. R recovers W from the same spatial factors, with no intervening append. Write

```text
D_C = C^T C - I
J_Z = Z - C Sigma V^T
E   = W Sigma - Z^T C
(W - V) Sigma = V Sigma D_C + J_Z^T C + E.
```

The script checks this last identity exactly after representing the stored binary64 arrays as integers times powers of two. Premultiplication by the centered pressure P' and postmultiplication by Sigma^(-2) U^T give the change in the full direct map, M_R − M_H. The script verifies that H and R share U, C and Sigma. The corrected branch N changes U and is excluded from this identity.

The pressure file has the spatial mean removed from each column. The script subtracts the temporal mean within each prefix. It sums the signed terms on the integer grid before rounding, then applies the singular value weights and evaluates the spectral norm using thin QR reductions of P' and U in binary64.

| CSV column | Quantity |
|---|---|
| n | Number of snapshots in the prefix |
| exact_matrix_identity | Equality of the two integer matrices before map formation |
| old_components_relative_difference | Largest relative Frobenius difference from the separate two-component calculations of D_C, J_Z^T C Sigma^(-1) and E Sigma^(-1) |
| change_over_reference | Norm of M_R − M_H divided by the norm of the high-precision reference map |
| D_over_change, J_over_change, E_over_change | Norm of each signed map term divided by the norm of M_R − M_H |
| JE_over_change | Relative residual when retaining only the spatial term. The formation and output terms are added before taking the norm. |
| h | Spectral indicator from the stored extreme singular values |

The median of `JE_over_change` is 7.80% and its range is 4.98% to 21.77%. The three separate norm ratios need not sum to one. This residual measures the change from H to R. The corrected and uncorrected map errors against the high-precision reference are reported separately in `entry/reference.csv`.
