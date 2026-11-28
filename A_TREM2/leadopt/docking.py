"""Fixed-receptor pose sensitivity using the original project's pinned smina and box."""
import hashlib
import itertools
import json
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree

from leadopt.chemistry import make_structure
from leadopt.files import ROOT, create_run, digest, finish, search_run
from source.candidates import CONTROL, atom_lookup

sys.path.insert(0, str(ROOT / "source"))
from pose_sensitivity import SEEDS, pdbqt, xyz

ARCHIVE = ROOT / "source/poses"
PINNED = {
    "receptor_input.pdb": "0db57bafae7ceaee7870016dc640afad053b118a0489c1dac4f8d0eb66c4281e",
    "receptor.pdbqt": "bd816b3e4da116bc288cacba49088de31f21c5e7711bd5fc7d4c4ec863351a82",
    "protocol.json": "55dc4e59931d6f1dbc6379900291bf1a16e907116d57e196ba5d40af9646ee7e",
}


def optimized_start(scaffold, mask, seed):
    m = Chem.AddHs(make_structure(scaffold, mask, ion=True))
    params = AllChem.ETKDGv3()
    params.useMacrocycleTorsions = True
    params.useMacrocycle14config = True
    params.randomSeed = seed
    params.useRandomCoords = True
    params.maxIterations = 80
    params.timeout = 45
    params.numThreads = 1
    if AllChem.EmbedMolecule(m, params) != 0:
        raise ValueError("ETKDGv3 failed for this seed")
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    if props is None:
        raise ValueError("Missing MMFF94s parameters")
    ff = AllChem.MMFFGetMoleculeForceField(m, props)
    status = ff.Minimize(maxIts=800)
    if status:
        status = ff.Minimize(maxIts=1200)
    return m, int(status), float(ff.CalcEnergy())


def dock_one(task):
    row, seed, out, exe, config = task
    name, scaffold, mask = row
    job = out / f"{name}_s{seed}"
    job.mkdir()
    try:
        m, status, energy = optimized_start(scaffold, mask, seed)
        m.SetProp("_Name", name)
        with Chem.SDWriter(str(job / "conformer.sdf")) as writer:
            writer.write(m)
        if status:
            raise ValueError("MMFF94s did not converge within the A_03 iteration budget")
        records = pdbqt(m)
        atoms = [s for s in records if s.split()[-1] not in ("H", "HD", "HS")]
        heavy = m.GetNumHeavyAtoms()
        points = m.GetConformer().GetPositions()[:heavy]
        dist, ix = cKDTree(points).query(np.stack([xyz(s) for s in atoms]))
        if len(atoms) != heavy or max(dist) >= .002 or len(set(ix)) != heavy:
            raise ValueError("Open Babel PDBQT atom mapping failed")
        ids = {int(s[6:11]): int(i) for s, i in zip(atoms, ix, strict=True)}
        ligand = job / "ligand.pdbqt"
        ligand.write_text("ROOT\n" + "\n".join(records) + "\nENDROOT\nTORSDOF 0\n")
        pose = job / "pose.pdbqt"
        cmd = [str(exe), "--receptor", str(ARCHIVE / "receptor.pdbqt"), "--ligand", str(ligand),
               "--cpu", "1", "--seed", str(seed), "--exhaustiveness", str(config["exhaustiveness"]),
               "--num_modes", "1", "--out", str(pose)]
        for axis, center, width in zip("xyz", config["center"], config["box"], strict=True):
            cmd += ["--center_" + axis, str(center), "--size_" + axis, str(width)]
        with (job / "smina.log").open("w") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT, timeout=480)
        raw = pose.read_text()
        match = re.search(r"^REMARK minimizedAffinity\s+([-+0-9.eE]+)", raw, re.M)
        if not match:
            raise ValueError("Missing smina score")
        score = float(match.group(1))
        coords = {ids[int(s[6:11])]: xyz(s) for s in raw.splitlines()
                  if s.startswith(("ATOM", "HETATM")) and int(s[6:11]) in ids}
        if set(coords) != set(range(heavy)) or not np.isfinite(score):
            raise ValueError("Invalid pose atom coverage or score")
        receptor = [s for s in (ARCHIVE / "receptor_input.pdb").read_text().splitlines() if s.startswith(("ATOM", "HETATM"))]
        rec_tree = cKDTree(np.stack([xyz(s) for s in receptor]))
        neighbours = rec_tree.query_ball_point(np.stack([coords[i] for i in range(heavy)]), 4.5)
        contacts = sorted({int(receptor[j][22:26]) for nearby in neighbours for j in nearby})
        if not contacts:
            raise ValueError("No receptor heavy-atom contact within 4.5 angstrom")
        lookup = atom_lookup(m)
        backbone = np.stack([coords[lookup[pos, key]] for pos in range(1, 12) for key in ["N", "CA", "C"]])
        result = dict(compound=name, seed=seed, success=True, smina_score=score, contacts=contacts,
                      backbone=backbone.tolist(), mmff_energy=energy, mmff_status=status,
                      patch_contacts=len(set(contacts) & {60, 62, 111, 116, 117}))
    except (ValueError, RuntimeError, AssertionError, KeyError, OSError, subprocess.SubprocessError) as exc:
        result = dict(compound=name, seed=seed, success=False, error=f"{type(exc).__name__}: {exc}")
    (job / "result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def summarize(attempts):
    rows = []
    for name in dict.fromkeys(a["compound"] for a in attempts):
        planned = [a for a in attempts if a["compound"] == name]
        good = [a for a in planned if a["success"]]
        rmsds, jaccards = [], []
        for u, v in itertools.combinations(good, 2):
            delta = np.array(u["backbone"]) - np.array(v["backbone"])
            rmsds.append(np.sqrt(np.mean((delta**2).sum(axis=1))))
            a, b = set(u["contacts"]), set(v["contacts"])
            jaccards.append(len(a & b) / len(a | b))
        scores = [r["smina_score"] for r in good]
        rows.append(dict(compound=name, attempts=len(planned), valid_seeds=len(good),
                         smina_median=np.median(scores) if scores else None,
                         smina_range=max(scores)-min(scores) if len(scores) >= 2 else None,
                         backbone_rmsd_A=np.median(rmsds) if rmsds else None,
                         contact_jaccard=np.median(jaccards) if jaccards else None,
                         median_patch_contacts=np.median([r["patch_contacts"] for r in good]) if good else None))
    return pd.DataFrame(rows)


def protocol_inputs():
    for name, expected in PINNED.items():
        if hashlib.sha256((ARCHIVE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != expected:
            raise ValueError(f"Archived A_03 receptor/protocol differs: {name}")
    config = json.loads((ARCHIVE / "protocol.json").read_text())
    exe = ROOT / "cache/smina"
    subprocess.run([sys.executable, str(ROOT / "source/fetch_smina.py"), str(exe)], check=True)
    if digest(exe) != config["smina_binary_sha256"]:
        raise ValueError("smina executable hash mismatch")
    return exe, config


def run_starts(frame, seeds, out, exe, config):
    tasks = [((r.compound, r.scaffold, int(r.mask)), s, out, exe, config) for r in frame.itertuples() for s in seeds]
    attempts = []
    with ProcessPoolExecutor(max_workers=2) as pool:
        for i, res in enumerate(pool.map(dock_one, tasks), 1):
            attempts.append(res)
            print(f"Pose {i}/{len(tasks)} {res['compound']} seed={res['seed']} valid={int(res['success'])}", flush=True)
    return attempts


def main(search):
    src, info = search_run(search)
    exe, config = protocol_inputs()
    frame = pd.read_csv(src / "shortlist.csv")
    out = create_run("lead_poses")
    attempts = run_starts(frame, SEEDS, out, exe, config)
    summary = summarize(attempts)
    summary.to_csv(out / "pose_summary.csv", index=False)
    nvalid = sum(a["success"] for a in attempts)
    complete = int(summary.valid_seeds.eq(len(SEEDS)).sum())
    finish(out, stage="poses", search=src.name, shortlist_sha256=info["shortlist_sha256"],
           attempted=len(attempts), valid=nvalid, complete_candidates=complete, seeds=list(SEEDS),
           archived_protocol_sha256=PINNED["protocol.json"], smina_sha256=digest(exe),
           failures=[a for a in attempts if not a["success"]])
    if not complete or not summary.loc[summary.compound.eq(CONTROL), "valid_seeds"].eq(len(SEEDS)).all():
        raise SystemExit(f"A_LEAD_POSES_REVIEW valid={nvalid}/{len(attempts)} complete={complete} (see summary.json)")
    print(f"A_LEAD_POSES_OK valid={nvalid}/{len(attempts)} complete={complete}/{len(summary)}")
