"""Evaluate each condition at each method's peak and count singular value failures."""
import argparse
from pathlib import Path

from records_io import HERE, read_csv, report

LIMITS = dict(e_X=1e-12, e_U=1e-11, e_V=1e-11, e_sub6=1e-11, e_sigma=1e-10)


def wake_orders(curves, order):
    records = read_csv(HERE.parent.parent / 'data' / 'reorder.csv')
    assert len(records) == 200 and order[0] == 127
    for row, ref in zip(records, curves):
        assert int(row['rank']) == int(ref['rank'])
        assert float(row['sigma']) == float(ref['sigma'])
    for i in range(8):
        e = [float(row[f'{i}_OA']) for row in records]
        j = e.index(max(e))
        yield dict(seed=1226+i, peak=j+1, gap_order=order.index(j)+1,
                   e128=e[127], e129=e[128], ratio_128_129=e[127]/e[128],
                   ratio_peak_next=e[j]/e[j+1], peak_at_128=j == 127)


def evaluate(output):
    distances = {(x['flow'], x['method']): x for x in read_csv(HERE / 'map_distance.csv')}
    assert len(distances) == 8
    for flow, sub in [('wake', 'wake_records'), ('shear', 'records')]:
        folder = HERE.parent / sub
        curves = read_csv(folder / 'curves.csv')
        assert [int(x['rank']) for x in curves] == list(range(1, 201))
        order = sorted(range(199), key=lambda i: float(curves[i]['next_gap']))
        g = order[0]
        if flow == 'wake':
            report('wake_permutations.csv', list(wake_orders(curves, order)), output)
        else:
            modes = read_csv(folder / 'modes.csv')
        quality = {v['method']: v for v in read_csv(folder / 'quality.csv')}
        counts = [0] * 4
        for method in ('batch', 'oa', 'H', 'cgs'):
            q = quality[method]
            match = distances[flow, method]
            e = [float(x[method]) for x in curves]
            j = e.index(max(e))
            assert j < 199 and j+1 == int(match['k'])
            gap = order.index(j) + 1
            dual = float(curves[j][method+'_dual']) / e[j]
            reduction = e[j] / e[j+1]
            tests = [gap <= 5, dual >= .90, reduction >= 3]
            counts = [a + b for a, b in zip(counts, tests + [all(tests)])]
            passed = all(float(q[name]) <= limit for name, limit in LIMITS.items())
            assert str(passed) == q['passes']
            bad = [int(v) for v in match['failed_sigma_indices'].split()]
            assert bad == sorted(set(bad)) and all(1 <= v <= 200 for v in bad)
            assert len(bad) == int(q['n_bad_sigma']) == int(match['failed_sigma_count'])
            assert float(q['e_sigma']) == float(match['max_sigma_error'])
            retained = sum(v <= j+1 for v in bad)
            assert retained == int(match['failed_sigma_in_retained'])
            if flow == 'shear':
                assert bad == [int(x['mode']) for x in modes
                               if x['method'] == method and float(x['relative_sigma']) > LIMITS['e_sigma']]
            # Evaluate the isolated-pair expression at the minimum gap only.
            pred = ((float(curves[g]['sigma']) / float(curves[g+1]['sigma']) - 1)
                    * float(curves[g]['denominator']) / float(curves[g+1]['denominator']))
            yield dict(flow=flow, method=method, peak=j+1, e_peak=e[j], gap_order=gap,
                       dual_ratio=dual, reduction=reduction,
                       ABC=''.join('Y' if t else 'N' for t in tests), combined=all(tests),
                       e_sigma=float(q['e_sigma']), final_quality_pass=passed,
                       failed_sigma_count=len(bad), failed_sigma_in_retained=retained,
                       minimum_gap_cut=g+1, e_min_cut=e[g], e_after=e[g+1],
                       reduction_min_cut=e[g]/e[g+1], e_min_cut_over_peak=e[g]/e[j],
                       min5_max_over_peak=max(e[i] for i in order[:5])/e[j],
                       pair_only_next_over_current=pred, observed_next_over_current=e[g+1]/e[g],
                       ratio_measured_predicted=e[g+1]/e[g]/pred)
        print(flow, 'A B C joint', *counts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report('two_records.csv', list(evaluate(args.output)), args.output)
