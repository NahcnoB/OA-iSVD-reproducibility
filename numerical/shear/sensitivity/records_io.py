"""Compare diagnostic tables with the saved records and optionally write copies."""
import csv
import json
from math import isclose
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_csv(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def check(actual, expected, label):
    if isinstance(expected, list):
        assert len(actual) == len(expected), label
        for i, (a, e) in enumerate(zip(actual, expected)):
            check(a, e, f'{label}[{i}]')
    elif isinstance(expected, dict):
        assert actual.keys() == expected.keys(), label
        for key in expected:
            check(actual[key], expected[key], f'{label}.{key}')
    elif isinstance(actual, float):
        # Compare numerical values across runs on the reference software stack.
        assert isclose(actual, float(expected), rel_tol=1e-9, abs_tol=1e-16), (label, actual, expected)
    else:
        assert str(actual) == str(expected), (label, actual, expected)


def report(filename, values, output):
    path = HERE / filename
    table = path.suffix == '.csv'
    if output:
        output.mkdir(parents=True, exist_ok=True)
        assert output.resolve() != HERE, 'Choose a separate output directory'
        with (output / filename).open('w', newline='') as stream:
            if table:
                writer = csv.DictWriter(stream, fieldnames=values[0])
                writer.writeheader()
                writer.writerows(values)
            else:
                json.dump(values, stream, indent=2, allow_nan=False)
                stream.write('\n')
    check(values, read_csv(path) if table else json.loads(path.read_text()), filename)
    print('Verified', filename)
