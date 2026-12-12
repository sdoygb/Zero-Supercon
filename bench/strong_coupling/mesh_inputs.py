"""Add coarse DFPT and interpolation provenance to the strong-coupling panel."""

import argparse
from contextlib import closing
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
# A second indium geometry from the same archive, outside the selected panel.
CONTROL = "599f16b1-22da-456a-8aa5-4d6b5060f7e5"

STEPS = """
SELECT c.uuid, l.label, c.attributes, k.attributes, q.attributes,
       p.attributes, o.attributes, f.repository_metadata
FROM db_dbnode w
JOIN db_dblink l ON l.input_id=w.id AND l.label IN ('epw_interp','epw_final')
JOIN db_dbnode c ON c.id=l.output_id
JOIN db_dblink kl ON kl.output_id=c.id AND kl.label='kfpoints'
JOIN db_dbnode k ON k.id=kl.input_id
JOIN db_dblink ql ON ql.output_id=c.id AND ql.label='qfpoints'
JOIN db_dbnode q ON q.id=ql.input_id
JOIN db_dblink pl ON pl.output_id=c.id AND pl.label='parameters'
JOIN db_dbnode p ON p.id=pl.input_id
LEFT JOIN db_dblink ol ON ol.input_id=c.id AND ol.label='output_parameters'
LEFT JOIN db_dbnode o ON o.id=ol.output_id
LEFT JOIN db_dblink fl ON fl.input_id=c.id AND fl.label='retrieved'
LEFT JOIN db_dbnode f ON f.id=fl.output_id
WHERE w.uuid=? ORDER BY c.ctime, c.uuid
"""

SETTINGS = """
SELECT l.label, a.attributes FROM db_dbnode w
JOIN db_dblink l ON l.output_id=w.id
JOIN db_dbnode a ON a.id=l.input_id
WHERE w.uuid=? AND l.label IN ('convergence_threshold','always_run_final')
"""


def read_spectrum(raw, digest, first_width):
    """Validate raw EPW output, including the distinct direct mode sum."""
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError("Unexpected aiida.a2f digest")
    lines = raw.splitlines()
    data = np.loadtxt(BytesIO(b"\n".join(lines[1:501])))
    if (
        data.shape != (500, 21)
        or not np.isfinite(data).all()
        or np.any(data < 0)
        or not lines[-1].startswith(b"Summed el-ph coupling")
    ):
        raise ValueError("Unexpected EPW spectrum")
    widths = np.asarray(lines[-4].split()[1:], float)
    np.testing.assert_allclose(
        widths, first_width + 0.05 * np.arange(10), atol=1e-7, rtol=0
    )
    index = np.arange(1, 501)
    np.testing.assert_allclose(
        data[:, 0], data[-1, 0] * index / 500, atol=1.1e-7, rtol=0
    )
    np.testing.assert_allclose(
        (2 * data[:, 1:11] / index[:, None]).cumsum(axis=0),
        data[:, 11:],
        atol=1e-6,
        rtol=0,
    )
    return data[:, :11], float(lines[-1].split()[-1])


def interpolation(db, uid, cell):
    """Identify the last reused spectrum by content, not by mesh size alone."""
    settings = {k: json.loads(a)["value"] for k, a in db.execute(SETTINGS, (uid,))}
    if settings != {"convergence_threshold": 0.5, "always_run_final": True}:
        raise ValueError("Unexpected interpolation settings for " + uid)
    steps = []
    final = None
    for job, kind, attrs, k, q, params, out, folder in db.execute(STEPS, (uid,)):
        k, q = json.loads(k), json.loads(q)
        p = json.loads(params)["INPUTEPW"]
        info = json.loads(out or "{}")
        status = json.loads(attrs)["exit_status"]
        files = json.loads(folder or "{}").get("o", {})
        digest = files.get("aiida.a2f", {}).get("k", "")
        if (
            k["mesh"] != q["mesh"]
            or k["offset"] != q["offset"]
            or any(q["offset"])
            or p["degaussw"] != 0.1
            or p["eps_acustic"] != 1
            or p.get("shortrange", False)
            or p["muc"] != 0.13
            or p["wscut"] != 0.5
            or p["fsthick"] != 0.8
        ):
            raise ValueError("Unexpected parameters " + job)
        if (status == 0) != bool(digest) or (not status and "allen_dynes" not in info):
            raise ValueError("Unexpected job status or missing file " + job)
        row = dict(
            workflow=uid,
            cell=cell,
            calculation=job,
            version=info.get("code_version", ""),
            status=status,
            mesh="x".join(map(str, k["mesh"])),
            width_meV=p["degaussq"],
            epw_K=info.get("allen_dynes", ""),
            sha256=digest,
        )
        if kind == "epw_final":
            if final is not None:
                raise ValueError("Multiple final jobs")
            final = row
        else:
            steps.append(row)
    last = [r for r in steps if r["status"] == 0][-1]
    if final is None or any(
        last[k] != final[k] for k in ("mesh", "width_meV", "sha256")
    ):
        raise ValueError("Final did not reuse the last successful mesh " + uid)
    for step in steps:
        step["role"] = (
            "failed"
            if step["status"]
            else "final"
            if step is last
            else "matched"
            if step["width_meV"] == final["width_meV"]
            else "initial"
        )
    return steps


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def extract_meshes(db, read, source, dest):
    with (source / "screen.csv").open() as f:
        panel = [
            row
            for row in csv.DictReader(f)
            if (float(row["lambda_first"]) > 1.5 and row["parameters_present"] == "1")
            or row["workflow"] == CONTROL
        ]
    packed, records = {}, []
    with np.load(source / "spectra.npz") as spectra:
        for sample in panel:
            uid = sample["workflow"]
            for r in interpolation(db, uid, sample["cell"]):
                r["direct_lambda"] = ""
                if r["role"] in ("matched", "final"):
                    key = r["sha256"]
                    data, r["direct_lambda"] = read_spectrum(
                        read("repo/" + key), key, r["width_meV"]
                    )
                    if uid in spectra and r["role"] == "final":
                        np.testing.assert_array_equal(data, spectra[uid])
                    else:
                        packed[r["calculation"]] = data
                records.append(r)
    if len(records) != 104 or len(packed) != 35:
        raise ValueError("Unexpected interpolation coverage")
    write_csv(dest / "meshes.csv", records)
    np.savez_compressed(dest / "meshes.npz", **packed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(args.archive) as z:
        path = Path(tmp) / "db.sqlite3"
        with z.open("db.sqlite3") as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        with closing(
            sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
        ) as db:
            extract_meshes(db, z.read, HERE, args.out)


if __name__ == "__main__":
    main()
