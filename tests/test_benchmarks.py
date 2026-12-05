from __future__ import annotations

import sys
from pathlib import Path

import pytest

pytest.importorskip("scipy")
pytest.importorskip("cma")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))


def test_benchmark_quick_run(tmp_path):
    import run as bench

    rows = bench.run([2], seeds=1, budget_per_dim=40, out_dir=tmp_path)
    assert len(rows) == len(bench.FUNCTIONS) * 2 * len(bench.METHODS)
    text = bench.summarize(rows, 40, 1, tmp_path)
    assert "cma-es" in text and (tmp_path / "results.csv").exists()
