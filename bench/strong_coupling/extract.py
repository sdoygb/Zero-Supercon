"""Extract the strong-coupling panel from Bercx et al., Materials Cloud v4.

Input is a *local* EPW-screening.aiida ZIP. No AiiDA installation, external
services, or electronic-structure calculations are required.
"""

import argparse
from collections import Counter
import csv
import hashlib
from io import BytesIO
import json
from pathlib import Path
import shutil
import sqlite3
import tempfile
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent

# Group membership and link labels, rather than archive-local primary keys,
# select the final workflow outputs. Not every final job exports its inputs.
QUERY = """
SELECT w.uuid, st.attributes, a.uuid, a.repository_metadata,
       t.attributes, e.repository_metadata, p.attributes, c.repository_metadata
FROM db_dbgroup g
JOIN db_dbgroup_dbnodes m ON g.id=m.dbgroup_id
JOIN db_dbnode w ON m.dbnode_id=w.id
JOIN db_dblink s ON s.output_id=w.id AND s.label='structure'
JOIN db_dbnode st ON st.id=s.input_id
JOIN db_dblink la ON la.input_id=w.id AND la.label='a2f'
JOIN db_dbnode a ON a.id=la.output_id
JOIN db_dblink lt ON lt.input_id=w.id AND lt.label='Tc'
JOIN db_dbnode t ON t.id=lt.output_id
LEFT JOIN db_dblink lc ON lc.output_id=t.id AND lc.type='create'
LEFT JOIN db_dbnode c ON c.id=lc.input_id
JOIN db_dblink le ON le.input_id=w.id AND le.label='max_eigenvalue'
JOIN db_dbnode e ON e.id=le.output_id
JOIN db_dblink f ON f.input_id=w.id AND f.label='epw_final'
LEFT JOIN db_dblink lp ON lp.output_id=f.output_id AND lp.label='parameters'
LEFT JOIN db_dbnode p ON p.id=lp.input_id
WHERE g.label='paper/workchains/scon'
ORDER BY w.uuid
"""


def array(read, metadata, name):
    digest = json.loads(metadata)["o"][name + ".npy"]["k"]
    raw = read("repo/" + digest)
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Bad array digest for " + name)
    values = np.load(BytesIO(raw), allow_pickle=False)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite " + name)
    return values


def formula(structure):
    # Keep cell multiplicities. The workflow UUID identifies the record.
    structure = json.loads(structure)
    elements = {k["name"]: k["symbols"][0] for k in structure["kinds"]}
    counts = Counter(elements[site["kind_name"]] for site in structure["sites"])
    return "".join(e + (str(n) if n > 1 else "") for e, n in sorted(counts.items()))


def trace_audit(trace, tc):
    """Recover the pair used by inverse interpolation. Never infer a new Tc."""
    temp, value = trace.T
    if not np.isfinite(trace).all() or not np.all(np.diff(temp) > 0):
        raise ValueError("Unordered temperature trace")
    info = dict(
        max_abs_trace=np.max(abs(value)),
        trace="subunit",
        T_above_K="",
        eig_above="",
        T_below_K="",
        eig_below="",
    )
    if np.max(np.abs(value)) < 1:
        return info
    # The archived workflow interpolates temperature as a function of
    # eigenvalue. Neighbours in that ordering can be far apart in temperature.
    order = np.argsort(value, kind="stable")
    j = np.searchsorted(value[order], 1)
    if not 0 < j < len(order):
        raise ValueError("No bracket of +1")
    lo, hi = order[j - 1 : j + 1]
    estimate = np.interp(1, value[order], temp[order])
    np.testing.assert_allclose(estimate, tc, atol=1e-8, rtol=0)
    local = lo == hi + 1 and value[lo] >= 0
    info.update(
        trace="bracket" if local else "check",
        T_above_K=temp[hi],
        eig_above=value[hi],
        T_below_K=temp[lo],
        eig_below=value[lo],
    )
    return info


def extract(db, read, dest):
    rows, panel, replay = [], {}, {}
    for uid, st, aid, md, t, emd, p, creator in db.execute(QUERY):
        x = array(read, md, "frequency")
        y = array(read, md, "a2f")
        lam = array(read, md, "lambda")
        widths = array(read, md, "degaussq")
        trace = array(read, emd, "max_eigenvalue")
        tc = json.loads(t)["value"]
        if (
            x.shape != (500,)
            or y.shape != (500, 20)
            or lam.shape != (10,)
            or widths.shape != (10,)
            or np.any(np.diff(widths) <= 0)
            or np.any(y < 0)
            or x[0] <= 0
            or np.any(np.diff(x) <= 0)
        ):
            raise ValueError("Unexpected spectrum " + aid)
        bins = np.arange(1, 501)
        np.testing.assert_allclose(np.diff(widths), 0.05, atol=2e-7, rtol=0)
        np.testing.assert_allclose(x, x[-1] * bins / len(x), atol=2e-7, rtol=0)
        # Columns 10:20 are the cumulative integrals corresponding to 0:10.
        weights = 2 * y[:, :10] / bins[:, None]
        np.testing.assert_allclose(weights.cumsum(axis=0), y[:, 10:], atol=1e-6, rtol=0)
        np.testing.assert_allclose(y[-1, 10:], lam, atol=1e-7, rtol=0)
        if p:
            params = json.loads(p)["INPUTEPW"]
            np.testing.assert_allclose(
                [params["degaussq"], params["muc"], params["wscut"]],
                [widths[0], 0.13, 0.5],
                atol=1e-6,
                rtol=0,
            )
            expected = dict(
                tc_linear=True,
                liso=True,
                tc_linear_solver="power",
                conv_thr_iaxis=0.01,
                nsiter=500,
                nstemp=40,
                temps="1 40",
            )
            if any(params.get(k) != v for k, v in expected.items()) or params.get(
                "nswi"
            ):
                raise ValueError("Unexpected solver settings " + uid)
            np.testing.assert_array_equal(trace[:, 0], np.arange(1, len(trace) + 1))
            # Some archived traces stop before 40 K. Keep only observed samples.
            replay[uid] = trace[:, 1]
            if lam[0] <= 1.5:
                replay[uid + "_control"] = np.column_stack([x, y[:, 0]])
        script = json.loads(creator)["o"]["source_file"]["k"] if creator else ""
        rows.append(
            dict(
                workflow=uid,
                cell=formula(st),
                spectrum=aid,
                lambda_first=lam[0],
                lambda_min=lam.min(),
                lambda_max=lam.max(),
                width_meV=widths[0],
                parameters_present=int(bool(p)),
                archive_Tc_K=tc,
                script_sha256=script,
                **trace_audit(trace, tc),
            )
        )
        if lam[0] > 1.5:
            panel[uid] = np.column_stack([x, y[:, :10]])
    if len(rows) != 250 or len(set(r["workflow"] for r in rows)) != 250:
        raise ValueError("Expected 250 distinct workflow results from v4")
    dest.mkdir(exist_ok=True, parents=True)
    with (dest / "screen.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savez_compressed(dest / "spectra.npz", **panel)
    np.savez_compressed(dest / "replay.npz", **replay)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    with zipfile.ZipFile(args.archive) as z, tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "db.sqlite3"
        with z.open("db.sqlite3") as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        db = sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
        try:
            extract(db, z.read, args.out)
        finally:
            db.close()
