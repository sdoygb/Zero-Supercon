"""Audit signed coarse DFPT frequencies in Bercx et al., Materials Cloud v4.

Use the local EPW-screening.aiida archive or its extracted db.sqlite3.
No AiiDA installation, network access, or DFT calculation is required.
"""

import argparse
from contextlib import closing
import csv
import json
import math
from pathlib import Path
import shutil
import sqlite3
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent

# Trace the actual EPW stash consumed by the superconductivity workflow.
# A lookup by structure alone can give the wrong EPW run. Several stashes
# were moved by a provenance-recorded function before being used.
# SQLite CROSS JOIN keeps the indexed traversal starting at one workflow.
QUERY = """
SELECT e.uuid, ph.uuid, a.uuid, a.attributes, q.attributes,
       st.attributes, moved.id IS NOT NULL
FROM db_dbnode w
CROSS JOIN db_dblink sw ON sw.output_id=w.id AND sw.label='structure'
CROSS JOIN db_dbnode st ON st.id=sw.input_id
CROSS JOIN db_dblink sf ON sf.output_id=w.id AND sf.label='epw_folder'
LEFT JOIN db_dblink r ON r.output_id=sf.input_id AND r.label='result'
LEFT JOIN db_dbnode moved ON moved.id=r.input_id
    AND moved.process_type='controllers.move_stash'
LEFT JOIN db_dblink old ON old.output_id=moved.id AND old.label='stash_data'
CROSS JOIN db_dblink ef ON ef.output_id=COALESCE(old.input_id, sf.input_id)
    AND ef.label='epw_folder' AND ef.type='return'
CROSS JOIN db_dbnode e ON e.id=ef.input_id
CROSS JOIN db_dblink se ON se.output_id=e.id AND se.label='structure'
    AND se.input_id=st.id
CROSS JOIN db_dblink lp ON lp.input_id=e.id AND lp.label='ph_base'
CROSS JOIN db_dbnode ph ON ph.id=lp.output_id
CROSS JOIN db_dblink la ON la.input_id=ph.id AND la.label='output_parameters'
CROSS JOIN db_dbnode a ON a.id=la.output_id
CROSS JOIN db_dblink lq ON lq.output_id=ph.id AND lq.label IN ('ph__qpoints','qpoints')
CROSS JOIN db_dbnode q ON q.id=lq.input_id
CROSS JOIN db_dblink job ON job.input_id=e.id AND job.label='epw'
CROSS JOIN db_dblink jq ON jq.output_id=job.output_id AND jq.label='qpoints'
    AND jq.input_id=q.id
WHERE w.uuid=?
"""


def summarize(attrs, n_atoms):
    """Separate Gamma from all other representatives without weighting stars."""
    count = attrs["number_of_qpoints"]
    if attrs["number_of_atoms"] != n_atoms or count < 2:
        raise ValueError("Unexpected DFPT cell size or q count")
    keys = {f"dynamical_matrix_{i}" for i in range(1, count + 1)}
    if keys != {k for k in attrs if k.startswith("dynamical_matrix_")}:
        raise ValueError("Incomplete or inconsistent set of dynamical matrices")
    points = {}
    for key in sorted(keys):
        matrix = attrs[key]
        q = tuple(matrix["q_point"])
        freq = matrix["frequencies"]
        if (
            matrix["q_point_units"] != "2pi/lattice_parameter"
            or matrix["frequencies_units"] != "cm-1"
            or len(q) != 3
            or len(freq) != 3 * n_atoms
            or not all(map(math.isfinite, [*q, *freq]))
            or q in points
        ):
            raise ValueError("Invalid DFPT data in " + key)
        points[q] = freq
    # The archived Gamma coordinates are exactly zero, with no tolerance.
    gamma = points.pop((0, 0, 0))
    q_min = min(points, key=lambda q: (min(points[q]), q))
    return dict(
        gamma_min_cm1=min(gamma),
        non_gamma_q=len(points),
        negative_non_gamma_q=sum(min(freq) < 0 for freq in points.values()),
        non_gamma_min_cm1=min(points[q_min]),
        qx=q_min[0],
        qy=q_min[1],
        qz=q_min[2],
    )


def audit(db, screen):
    with screen.open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if float(r["lambda_first"]) > 1.5]
    if len(rows) != 28 or len({r["workflow"] for r in rows}) != 28:
        raise ValueError("Expected the 28 distinct strong-coupling workflows in v4")
    results = []
    for row in sorted(rows, key=lambda r: r["workflow"]):
        uid = row["workflow"]
        matches = db.execute(QUERY, (uid,)).fetchall()
        if len(matches) != 1:
            raise ValueError(f"{uid}: expected one DFPT source, got {len(matches)}")
        epw, ph, params, data, mesh, structure, moved = matches[0]
        q = json.loads(mesh)
        attrs = json.loads(data)
        if q["offset"] != [0, 0, 0] or len(q["mesh"]) != 3:
            raise ValueError(f"{uid}: unexpected coarse grid")
        results.append(
            dict(
                workflow=uid,
                cell=row["cell"],
                epw_workflow=epw,
                ph_workflow=ph,
                ph_output=params,
                moved_stash=moved,
                ph_version=attrs["code_version"],
                mesh="x".join(map(str, q["mesh"])),
                **summarize(attrs, len(json.loads(structure)["sites"])),
            )
        )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--screen", type=Path, default=HERE / "screen.csv")
    parser.add_argument("--out", type=Path, default=HERE / "coarse_modes.csv")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = args.archive.resolve()
        if zipfile.is_zipfile(path):
            path = Path(tmp) / "db.sqlite3"
            with zipfile.ZipFile(args.archive) as z:
                with z.open("db.sqlite3") as src, path.open("wb") as dst:
                    shutil.copyfileobj(src, dst)
        uri = path.as_uri() + "?mode=ro&immutable=1"
        with closing(sqlite3.connect(uri, uri=True)) as db:
            results = audit(db, args.screen)
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    flagged = sum(r["negative_non_gamma_q"] > 0 for r in results)
    print(f"{flagged}/{len(results)} workflows with a negative non-Gamma frequency")


if __name__ == "__main__":
    main()
