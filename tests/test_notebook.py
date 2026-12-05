"""Execute the example notebook's code cells so it cannot silently break (#103)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

NOTEBOOK = Path(__file__).resolve().parents[1] / "examples" / "example.ipynb"


def test_example_notebook_runs(monkeypatch):
    import matplotlib.pyplot as plt

    monkeypatch.setattr(plt, "show", lambda *a, **k: None)
    nb = json.loads(NOTEBOOK.read_text())
    namespace: dict = {"__name__": "__notebook__"}
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        source = "".join(cell["source"])
        lines = [ln for ln in source.splitlines() if not ln.lstrip().startswith(("%", "!"))]
        exec(compile("\n".join(lines), str(NOTEBOOK), "exec"), namespace)
    plt.close("all")
    assert namespace["res"].x.shape == (2,)
