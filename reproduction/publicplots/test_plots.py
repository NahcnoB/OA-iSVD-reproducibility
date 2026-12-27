"""Check plot inputs and panel counts without a display or an SVD run."""
import argparse
from collections import Counter
import numpy as np
from matplotlib import pyplot as plt
import plot


def check(piv):
    plot.style(False)
    table = plot.rows("history")
    ratio = plot.col(table, "v_OA") / plot.col(table, "h")
    assert len(table) == 450 and np.sum(ratio > 1) == 157 and np.sum(ratio > 5) == 10
    np.testing.assert_allclose(ratio.max(), 8.895800021973905, rtol=1e-13)

    table = plot.rows("correction")
    after = plot.col(table, "corrected")
    before = plot.col(table, "base")
    assert len(after) == 120 and np.all(after < before)
    assert np.all(after < plot.col(table, "control"))
    np.testing.assert_allclose(np.median(after/before), .5171917454317778, rtol=1e-13)
    bounds = plot.rows("bounds")
    assert Counter(r["case"] for r in bounds) == {"P3": 60, "V1": 60, "Craw": 168}
    assert np.all(plot.col(bounds, "upper") >= plot.col(bounds, "delta"))

    with np.load(plot.DATA / "gram.npz", allow_pickle=False) as g:
        for k, norm in [("oa", 1.0145056881931779e-13), ("forced", 6.191669243456115e-10)]:
            np.testing.assert_array_equal(g[k], g[k].T)
            np.testing.assert_allclose(np.linalg.norm(g[k]), norm, rtol=1e-12, atol=0)

    ext = plot.rows("continuation")
    np.testing.assert_array_equal(plot.col(ext, "n"), np.arange(512, 641))
    assert int(next(r["n"] for r in ext if float(r["hbefore"]) > 2e-12)) == 541
    with np.load(plot.DATA / "six_modes.npz", allow_pickle=False) as store:
        assert sorted(store.files) == ["v540", "v544"]
        assert all(store[k].shape == (30, 71) for k in store)
    if piv:
        x, y, panels = plot.load_wake(piv)
        assert len(x) == 71 and len(y) == 30
        ratios = [np.linalg.norm(residual)/np.linalg.norm(measured)
                  for measured, _, residual in panels]
        np.testing.assert_allclose(ratios, [.5363790783902118, .5087277710341829], rtol=1e-12)

    table = plot.rows("blocks")
    assert len(table) == 16 and sum(plot.col(table, "q1") > 0) == 12
    assert all(np.all(plot.col(table, k) < 0) for k in ("q2", "q3", "q4"))
    table = plot.rows("branches")
    assert len(table) == 384 and all(r["q"] == "4" for r in table)
    assert all(float(r["v"]) > 0 for r in table)

    expected = [2, 2, 3, 3, 2, 7, 2, 2]  # Includes the two color scales.
    for index, factory in plot.PLOTS.items():
        if index == 6 and not piv:
            print("Skipping Figure 6 rendering. Supply --piv for the full check.")
            continue
        fig = factory(piv) if index == 6 else factory()
        assert len(fig.axes) == expected[index-1]
        np.testing.assert_allclose(fig.get_figwidth()*25.4, 166)
        fig.canvas.draw()
        plt.close(fig)
        print(f"Figure {index} passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--piv", type=str)
    check(parser.parse_args().piv)
