"""Locate the first positivity failure of the energy rows used on the 2.30 wall."""

import csv
import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
trace = import_module("162-trace")
banks = {
    "fitted": "296-fitted-rows.json",
    "rear": "298-rear-rows.json",
    "high": "298-fringe-rows.json",
    "tail": "296-center-rows.json",
}


def energy_rows():
    with (directory / "296-fitted-replay.tsv").open() as source:
        uses = {(r["method"], r["panel"]) for r in csv.DictReader(source, delimiter="\t")}
    rows = []
    for method, name in banks.items():
        table = json.loads((directory / name).read_text())
        for selected, panel in sorted(uses):
            if selected == method:
                rows.extend((int(panel), *v[:2]) for v in table[panel])
    return rows


def failing_rows(radius, rows):
    table = trace.bessel_rows(radius, 24)
    assert all(jl > 0 for (jl, _), _ in table)
    # The recurrence keeps Y_n negative beyond order 24; J_n stays positive.
    assert table[-1][1][1] < table[-2][1][0] < 0 and 48 / radius > 2
    upper = max(yh / (jl if yh >= 0 else jh) for (jl, jh), (_, yh) in table[1:])
    (_, jh), (yl, _) = table[1]
    assert yl > 0
    lower = yl / jh
    # Enclose by dyadics before evaluating all quadratic forms.
    upper = F((upper * 2**40).__ceil__(), 2**40)
    lower = F((lower * 2**40).__floor__(), 2**40)
    failed = []
    for panel, lnum, enum in rows:
        lam, eta = F(lnum, 256), F(enum, 2048)
        assert lam > (1 + eta) * upper and 0 <= eta < 1

        def determinant(s):
            return (lam - (1 + eta) * s) * (lam - (1 - eta) * s) - eta**2

        if determinant(upper) <= 0:
            assert determinant(lower) < 0  # proves failure at angular order one
            failed.append((panel, lnum, enum))
    return sorted(failed)


if __name__ == "__main__":
    rows = energy_rows()
    assert not failing_rows(F(2300824, 1000000), rows)
    assert failing_rows(F(2300825, 1000000), rows) == [(46, 265, 1911)]
    failed = failing_rows(F(461, 200), rows)
    assert [panel for panel, _, _ in failed] == [46, 47, 48, 48]
    print("All selected rows are positive at 2.300824. Panel 46 fails at 2.300825.")
    print(f"At 2.305 these {len(failed)} rows fail at angular order one: {failed}")
