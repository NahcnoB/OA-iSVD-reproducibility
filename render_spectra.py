"""Render the simulated-wake error spectrum and the translating-vortex ranks."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


# SHA-256 of the complete 300 dpi P6 streams, including headers.
EXPECTED = {
    "8": "dcca7ffa4e00314c04e31122745680bb71226c5902c20370b757bc28d1da8f8e",
    "11": "39e4d8587980ff183088714c0a4b1d71a2599f942dcc04dc0ae14dbc2925d4fb",
}


def _check_data(data: Path):
    with np.load(data / "wake.npz", allow_pickle=False) as wake:
        curves = wake["Y"]
        if curves.shape != (3, 200) or not (np.isfinite(curves) & (curves > 0)).all():
            raise ValueError("Invalid simulated-wake reprojection errors")
        if curves[0].argmax() + 1 != 114:
            raise ValueError("Unexpected peak of the forced R reprojection error")
    with np.load(data / "vortex.npz", allow_pickle=False) as vortex:
        for key, rank in (("vel", 260), ("ens", 328)):
            y = vortex[key]
            if y.shape != (512,) or not np.isfinite(y).all() or (y >= .9).argmax() + 1 != rank:
                raise ValueError(f"Unexpected 90% crossing for {key}")


def render(root: Path, piv: Path, out: Path) -> dict:
    """Use the restored cylinder and vortex arrays. Neither plot needs the PIV ZIP."""
    base = root.resolve() / "work/experiments"
    source = base / "diagnostics"
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as scratch:
        work = Path(scratch)
        data = work / "plate_data"
        data.mkdir()
        for name in ("wake.npz", "vortex.npz"):
            shutil.copyfile(source / "plate_data" / name, data / name)
        _check_data(data)
        shutil.copyfile(source / "plot.py", work / "plot.py")
        env = dict(os.environ, KIT=str(base / "rev9/fig/engine"),
                   KOO_FIGURES_BACKEND="matplotlib", PYTHONDONTWRITEBYTECODE="1",
                   MPLBACKEND="Agg")
        env.setdefault("MPLCONFIGDIR", str(work / "mpl"))
        subprocess.run([sys.executable, "-B", "plot.py", "spectrum", "ranks"],
                       cwd=work, env=env, check=True)
        generated = {"8": work / "figures/spectrum.pdf", "11": work / "figures/ranks.pdf"}
        digests = {}
        for number, pdf in generated.items():
            ppm = subprocess.check_output(["pdftoppm", "-singlefile", "-r", "300", pdf])
            digests[number] = hashlib.sha256(ppm).hexdigest()
            if not ppm.startswith(b"P6") or digests[number] != EXPECTED[number]:
                raise ValueError(f"Figure {number} raster changed: {digests[number]}")
        for number, pdf in generated.items():
            pdf.replace(out / f"Figure{int(number):02d}.pdf")
    return digests
