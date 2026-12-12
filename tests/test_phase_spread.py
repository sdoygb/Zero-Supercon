"""JARVIS 批量示例中的成分归组、警告和计算值范围。"""
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from examples.phase_spread import batch_rows, group_by_composition, warn_if_shared  # noqa: E402


def test_composition_warning(capsys):
    def row(elements, tc=1.0, lam=0.5):
        return {"Tc": tc, "lamb": lam, "atoms": {"elements": elements}}

    first = row(["Mg", "B", "B"])
    other = row(["Mg", "Mg", "B"])
    doubled = row(["B", "Mg", "B", "B", "Mg", "B"])
    rows = batch_rows([first, other, doubled, row(["B"], tc=0.05),
                       row(["B"], lam=0.02), row([])])
    assert rows == [first, other, doubled]
    assert group_by_composition(rows)[(("B", 2), ("Mg", 1))] == [first, doubled]
    warn_if_shared([first, other])
    assert capsys.readouterr().err == ""
    warn_if_shared(rows)
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "2 rows across 1 shared" in captured.err


@pytest.mark.skipif(not (ROOT / "data" / "jarvis_supercon.json").exists(), reason="缺 JARVIS 数据")
def test_jarvis_examples():
    def run(script):
        return subprocess.run([sys.executable, str(ROOT / "examples" / script)],
                              capture_output=True, text=True, check=True)

    batch = run("batch_jarvis.py")
    assert "141 rows across 64 shared" in batch.stderr
    assert batch.stdout.strip() == "n=845  median=0.8844  [0.5,2]=0.920  corr(ln)=0.9943"

    result = run("phase_spread.py").stdout
    assert "845 rows, 768 compositions, 64 shared" in result
    assert "451 rows, 413 compositions, 34 shared" in result
    assert "74.04x" in result and "12.10x" in result
    rows = [line.split() for line in result.splitlines() if "JVASP-" in line]
    assert [(r[0], r[2]) for r in rows[:2]] == [
        ("JVASP-117955", "unstable"), ("JVASP-117964", "unstable")]
    assert len(rows[2:]) == 4 and all(r[2] == "stable" for r in rows[2:])
    assert rows[2][0] == "JVASP-36667" and rows[-1][0] == "JVASP-13861"
