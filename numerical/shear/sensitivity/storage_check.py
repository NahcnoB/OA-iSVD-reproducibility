"""Construct two velocity arrays that round to the same binary32 data."""
import argparse
import hashlib
from pathlib import Path

import h5py
import numpy as np
from scipy.linalg import svd, svdvals

from records_io import report

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('hdf5', type=Path)
parser.add_argument('shear', type=Path)
parser.add_argument('--output', type=Path)
args = parser.parse_args()
inp, data = args.hdf5, args.shear

with inp.open('rb') as file:
    sha = hashlib.file_digest(file, 'sha256').hexdigest()
    assert sha == '9a9be873a7802ed60c7733020967b4a02529b99ef06f98dfcfb3747478e2eac0'
h = np.load(data / 'high.npz')
s, U, W = h['s'], h['U'], h['W']
X = np.fromfile(data / 'X.bin', '<f8').reshape(200, 4096).T


def block(v):
    return v.astype('<f8').reshape(32, 8, 64, 8).mean(axis=(1, 3)).reshape(-1)


def norm2(matrix):
    return float(svdvals(matrix)[0])


def angle(cosine):
    return float(np.degrees(np.arccos(np.clip(abs(cosine), 0, 1))))


# Target a 45-degree rotation of both left and right singular vectors in the pair.
p = slice(138, 140)
R = np.array([[1, -1], [1, 1]]) / np.sqrt(2.)
D = np.diag(s[p])
delta = U[:, p] @ (R @ D @ R.T - D) @ W[:, p].T
change = np.empty_like(delta)
diffs = clipped = count = 0
with h5py.File(inp) as f:
    for j in range(200):
        vel = f['t1_fields/velocity'][0, j]
        for k in range(2):
            raw = vel[:, :, k].copy()
            assert raw.dtype == np.float32
            r = slice(2048*k, 2048*(k+1))
            assert np.array_equal(X[r, j], block(raw))
            y = raw.astype(float)
            # Use the smaller half-spacing for a symmetric interval inside each cell.
            b = np.minimum(np.nextafter(raw, np.float32(np.inf)) - y,
                           y - np.nextafter(raw, np.float32(-np.inf))) * .5
            c = block(b)
            prop = np.divide(delta[r, j], c, out=np.zeros_like(c), where=c > 0)
            clipped += int(np.sum(np.abs(prop) > .95))
            frac = np.clip(prop, -.95, .95).reshape(32, 1, 64, 1)
            y2 = y + (frac * b.reshape(32, 8, 64, 8)).reshape(256, 512)
            back = y2.astype(np.float32)
            diffs += int(np.sum(back.view('u4') != raw.view('u4')))
            count += raw.size
            change[r, j] = block(y2) - block(raw)
            assert np.array_equal(X[r, j] + change[r, j], block(y2))
assert count == 52428800 and diffs == 0
print('entries', count, 'bit differences', diffs, 'blocks capped', clipped)
gap = s[138] - s[139]
test = dict(num_velocity_entries=count, binary32_changed=diffs, capped_blocks=clipped,
            sigma1=float(s[0]), sigma139=float(s[138]), sigma140=float(s[139]),
            sigma139_over_first=float(s[138] / s[0]), absolute_gap=float(gap),
            gap_over_first=float(gap / s[0]), target_norm_over_gap=norm2(delta) / gap,
            actual_change_norm_over_first=norm2(change) / s[0],
            actual_minus_target_norm_over_gap=norm2(change - delta) / gap)
for drv in ('gesvd', 'gesdd'):
    for key, matrix in [('stored', X), ('witness', X + change)]:
        _, ss, wt = svd(matrix, full_matrices=False, lapack_driver=drv)
        B = W[:, p].T @ wt[p, :].T
        test[drv + '_' + key] = dict(
            angle_139=angle(B[0, 0]),
            outside_pair_139=float(np.linalg.norm(wt[138] - W[:, p] @ B[:, 0])),
            gap=float(ss[138] - ss[139]),
            max_pair_sigma_delta_over_original_gap=float(max(abs(ss[p] - s[p])) / gap))

# Work in the reference coordinates, with a separate perpendicular residual.
# Start from the GESDD vectors of the second candidate. Use binary64 throughout.
Z = change @ W
T = U.T @ Z
K = np.vstack((np.diag(s) + T, Z - U @ T))
A = K / s
for idx in [138, 139]:
    x = wt[idx] @ W
    for step in range(5):
        lam = np.linalg.norm(K @ x)**2
        off = A.T @ A - np.diag(lam / s**2)
        v = np.linalg.solve(off, x / s) / s
        x = v / np.linalg.norm(v)
    lam = np.linalg.norm(K @ x)**2
    rel = np.linalg.norm(K.T @ (K @ x) - lam*x) / lam
    test['refine_right_' + str(idx + 1)] = dict(
        angle_deg=angle(x[idx]), outside_pair=float(np.linalg.norm(np.delete(x, [138, 139]))),
        singular_value=float(np.sqrt(lam)), scaled_residual=float(rel))
for driver in ('gesvd', 'gesdd'):
    degrees = test[driver + '_witness']['angle_139']
    assert abs(test['refine_right_139']['angle_deg'] - degrees) < .05
    print(driver, 'original and perturbed angles (degrees)', test[driver + '_stored']['angle_139'], degrees)
print('Reference coordinates (degrees)', test['refine_right_139']['angle_deg'])
report('storage_check.json', test, args.output)
