"""Sampling and phonon controls for the strong-coupling benchmark."""

import csv
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench.strong_coupling import coarse_modes, compare, mesh


def test_signed_modes_separate_gamma_and_count_each_point_once():
    def matrix(q, frequencies):
        return dict(
            q_point=q,
            q_point_units="2pi/lattice_parameter",
            frequencies=frequencies,
            frequencies_units="cm-1",
        )

    attrs = dict(
        number_of_qpoints=3,
        number_of_atoms=1,
        dynamical_matrix_1=matrix([0.5, 0, 0], [4, 0, 2]),
        dynamical_matrix_2=matrix([0, 0, 0], [-9, -9, -8]),
        dynamical_matrix_3=matrix([0, -0.01, 0], [-3, -4, 1]),
    )
    r = coarse_modes.summarize(attrs, 1)
    assert (r["gamma_min_cm1"], r["non_gamma_min_cm1"]) == (-9, -4)
    assert (r["non_gamma_q"], r["negative_non_gamma_q"]) == (2, 1)
    assert r["qy"] == -0.01
    for key, bad in [
        ("q_point", [0, 0, 0]),
        ("frequencies", [1, np.nan, 3]),
        ("frequencies_units", "meV"),
        ("frequencies", [1, 2]),
    ]:
        changed = {**attrs["dynamical_matrix_3"], key: bad}
        with pytest.raises(ValueError):
            coarse_modes.summarize({**attrs, "dynamical_matrix_3": changed}, 1)


def test_bound_with_and_without_soft_centers():
    x = np.arange(1, 501) * 0.03213747
    omega = np.array([0.13, 0.71, 1.0, 1.12, 2.4, 4.0])
    scale = 2 / np.arange(1, 501)
    for sigma in (0.142461534, 0.223293557, 0.673293557):
        lines = np.exp(-(((x[:, None] - omega) / sigma) ** 2)) / (
            np.sqrt(np.pi) * sigma
        )
        for soft in (False, True):
            areas = np.array([0.043, 0.12, 0.23, 0.04, 0.13, 0.25])
            if not soft:
                areas[:2] = 0
            contrib = lines * areas
            y = contrib.sum(axis=1)
            weights = contrib[x < 1] * scale[x < 1, None]
            true_share = weights[:, :2].sum() / weights.sum()
            lower = mesh.soft_bound(x.round(7), y.round(7), round(sigma, 7))
            assert 0 <= lower <= true_share + 1.0e-12
            assert bool(lower > 0) == soft


def read(name):
    with (mesh.HERE / name).open() as f:
        return list(csv.DictReader(f))


def test_mesh_provenance_and_model_results():
    cases = list(mesh.inputs())
    results = read("mesh_results.csv")
    assert len(cases) == len(results) == 62
    assert len(set(r["sha256"] for r, _ in cases)) == len(cases)
    for (r, spec), saved in zip(cases, results):
        assert r["workflow"] == saved["workflow"] and r["mesh"] == saved["mesh"]
        x, y = spec[:, 0], spec[:, 1]
        assert spec.shape == (500, 11) and np.isfinite(spec).all()
        assert np.all(np.diff(x) > 0) and np.all(spec[:, 1:] >= 0)
        w = 2 * y / np.arange(1, len(x) + 1)
        lam, g, rms = compare.moments(x, w)
        assert compare.allen_dynes(lam, g, 0.13) == pytest.approx(
            float(r["epw_K"]), abs=1e-6
        )
        assert compare.allen_dynes(lam, g, 0.13, rms) == pytest.approx(
            float(saved["AD_K"]), abs=1e-7
        )
    panel = {r["workflow"] for r in read("comparison.csv")}
    coarse = read("coarse_modes.csv")
    assert {r["workflow"] for r in coarse} == panel
    assert sorted(r["cell"] for r in coarse if float(r["non_gamma_min_cm1"]) < 0) == [
        "CuTe2",
        "In",
    ]
    pairs = read("mesh_pairs.csv")
    assert len(pairs) == 26
    assert all(r["workflow"] in panel for r in pairs)
    passed = [r for r in pairs if float(r["delta_epw_K"]) < 0.5]
    assert len(passed) == 23
    for key in (
        "delta_ME_K",
        "delta_ME_half_step_K",
        "min_delta_ME_K",
        "max_delta_ME_K",
    ):
        assert sum(float(r[key]) >= 0.5 for r in passed) == 6
