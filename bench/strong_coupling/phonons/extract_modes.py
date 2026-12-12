"""Rebuild the small unmodified input subset from the local v4 archive."""

import argparse
from contextlib import closing
import hashlib
import json
import re
from pathlib import Path
import shutil
import sqlite3
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
CASES = {
    "CuTe2": "46ce1b48-0cf8-47ad-95eb-b3f234b5ed61",
    "In": "935b7ab5-9c22-41f6-9c82-caa7963b9ce2",
    "In-control": "599f16b1-22da-456a-8aa5-4d6b5060f7e5",
}


def extract(db, read, dest):
    db.row_factory = sqlite3.Row

    def one(sql, *args):
        (row,) = db.execute(sql, args)
        return row

    def parent(node, label):
        return one(
            """SELECT n.* FROM db_dblink l JOIN db_dbnode n ON l.input_id=n.id
        WHERE l.output_id=? AND l.label=?""",
            node["id"],
            label,
        )

    def child(node, label):
        return one(
            """SELECT n.* FROM db_dblink l JOIN db_dbnode n ON l.output_id=n.id
        WHERE l.input_id=? AND l.label=?""",
            node["id"],
            label,
        )

    def files(job):
        return json.loads(child(job, "retrieved")["repository_metadata"])["o"]

    def attrs(n):
        return json.loads(n["attributes"])

    def original(stash):
        moved = db.execute(
            """SELECT n.* FROM db_dblink l JOIN db_dbnode n ON l.input_id=n.id
               WHERE l.output_id=? AND l.label='result'
               AND n.process_type='controllers.move_stash'""",
            (stash["id"],),
        ).fetchall()
        if not moved:
            return stash
        (func,) = moved
        return parent(func, "stash_data")

    manifest = {}
    for name, uid in CASES.items():
        w = one("SELECT * FROM db_dbnode WHERE uuid=?", uid)
        stash = parent(w, "epw_folder")
        origin = original(stash)
        epw = parent(origin, "epw_folder")
        ph = child(epw, "ph_base")
        final = child(w, "epw_final")
        interp = parent(parent(final, "parent_folder_epw"), "remote_folder")
        if parent(interp, "parent_folder_epw")["id"] != stash["id"]:
            raise ValueError("Interpolation did not use workflow stash")
        # The band job and superconducting interpolation can use separate
        # relocations of exactly the same original stash.
        candidates = db.execute(
            """SELECT b.* FROM db_dbgroup g
        JOIN db_dbgroup_dbnodes m ON m.dbgroup_id=g.id
        JOIN db_dbnode b ON m.dbnode_id=b.id
        JOIN db_dblink l ON l.output_id=b.id AND l.label='qpoints'
        WHERE g.label='paper/workchains/bands-int' AND l.input_id=?""",
            (parent(interp, "qpoints")["id"],),
        )
        (band,) = [
            b
            for b in candidates
            if original(parent(b, "parent_folder_epw"))["id"] == origin["id"]
        ]
        params = attrs(parent(interp, "parameters"))["INPUTEPW"]
        q = attrs(parent(interp, "qfpoints"))
        version = attrs(child(interp, "output_parameters"))["code_version"]
        if (
            not params["ephwrite"]
            or params["etf_mem"] != 1
            or params.get("use_ws", False)
            or params["eps_acustic"] != 1
            or q["offset"] != [0, 0, 0]
            or parent(interp, "qfpoints")["id"] != parent(final, "qfpoints")["id"]
            or version != attrs(child(band, "output_parameters"))["code_version"]
        ):
            raise ValueError(f"Unexpected EPW inputs for {uid}")
        for job in (epw, band):
            log = read("repo/" + files(job)["aiida.out"]["k"])
            if job is epw and b"Imposing acoustic sum rule" not in log:
                raise ValueError("No ASR confirmation")
            if b"Use zone-centred Wigner-Seitz cells" not in log:
                raise ValueError("Unconfirmed Wigner-Seitz convention")
        ws = int(re.search(rb"Number of WS vectors for phonons\s+(\d+)", log)[1])
        matrices = files(ph)["DYN_MAT"]["o"]
        hashes = {k: v["k"] for k, v in matrices.items()}
        hashes["phband.freq"] = files(band)["phband.freq"]["k"]
        manifest[name] = dict(
            workflow=uid,
            epw_workflow=epw["uuid"],
            ph_workflow=ph["uuid"],
            band_job=band["uuid"],
            interpolation_job=interp["uuid"],
            final_job=final["uuid"],
            interpolation_version=version,
            ws_vectors=ws,
            use_ws=params.get("use_ws", "default"),
            eps_acustic_cm1=params["eps_acustic"],
            mesh=q["mesh"],
            sha256=hashes,
        )
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    with zipfile.ZipFile(dest / "phonons.zip", "w") as z:
        for d in sorted(
            {v for case in manifest.values() for v in case["sha256"].values()}
        ):
            data = read("repo/" + d)
            if hashlib.sha256(data).hexdigest() != d:
                raise ValueError("Bad archive member " + d)
            z.writestr(
                zipfile.ZipInfo("repo/" + d), data, compress_type=zipfile.ZIP_DEFLATED
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, default=ROOT)
    args = parser.parse_args()
    with zipfile.ZipFile(args.archive) as z, tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "db.sqlite3"
        with z.open("db.sqlite3") as src, path.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        with closing(
            sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
        ) as db:
            extract(db, z.read, args.out)
