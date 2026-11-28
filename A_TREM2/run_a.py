"""Rebuild the private TREM2-12 candidate structures and score them with the v0.1.0 baseline."""

import argparse
import csv
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path
from tempfile import TemporaryDirectory, mkdtemp
from zipfile import ZipFile

PROJECT = Path(__file__).resolve().parent
SOURCE = PROJECT / "source"
ORIGINAL_SHA = "8316b1878b4744843e5aa06749f09a46bc85745daa8661e5e89ac5cf5b4818bf"


def original():
    archive = PROJECT / "resources/Cyclic-Peptide-AI.zip"
    with archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != ORIGINAL_SHA:
            raise ValueError(f"Unexpected v0.1.0 input: {archive}")
    cache = PROJECT / "cache"
    cache.mkdir(exist_ok=True)
    dest = cache / "Cyclic-Peptide-AI"
    if not dest.is_dir():
        with TemporaryDirectory(dir=cache) as temp:
            with ZipFile(archive) as z:
                z.extractall(temp)
            try:
                (Path(temp) / "Cyclic-Peptide-AI").rename(dest)
            except OSError:
                if not dest.is_dir():
                    raise
    return dest


def run(script, *args):
    subprocess.run([sys.executable, "-X", "utf8", "-u", str(script), *map(str, args)],
                   cwd=SOURCE, check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", nargs="?", default="candidates", choices=["candidates","dock","neural"])
    p.add_argument("--b-project", type=Path, default=PROJECT.parent / "B_PAMPA",
                   help="B project path for the optional neural scoring task")
    p.add_argument("--distro", default="Ubuntu-22.04", help="WSL distribution for optional Windows docking")
    args=p.parse_args()
    print(f"A | TREM2-12 candidate optimization | {sys.executable}", flush=True)
    if args.task == "dock" and platform.system() == "Windows":
        wsl = shutil.which("wsl.exe")
        if not wsl:
            raise SystemExit("Install WSL2 Ubuntu to run optional docking. See the A section of the guide.")
        launcher = [wsl, "-d", args.distro, "--exec"]
        mapped = subprocess.check_output(launcher + ["wslpath", "-u", str(PROJECT)],
                                         text=True, encoding="utf-8").strip()
        subprocess.run(launcher + ["bash", mapped + "/run_docking_linux.sh"], check=True)
        return
    if args.task == "dock" and (platform.system() != "Linux" or platform.machine() != "x86_64"):
        raise SystemExit("Optional docking uses the pinned Linux x86-64 smina build. See the guide.")
    upstream = original()
    base = PROJECT / "runs"
    base.mkdir(exist_ok=True)
    out = Path(mkdtemp(prefix=datetime.now().strftime(args.task+"_%Y%m%d_%H%M%S_"),dir=base))
    print(f"New private results: {out}",flush=True)
    run(SOURCE/"candidates.py","--upstream",upstream,"--output",out/"results")
    shutil.copyfile(SOURCE/"TREM2_candidates.csv",out/"TREM2_candidates.csv")
    (out/"b_external").mkdir()
    if args.task=="neural":
        method=args.b_project.resolve()
        if not (method/"scripts/fetch_edit_encoders.py").is_file():
            raise SystemExit("Supply the B_PAMPA folder with --b-project. All private outputs stay under A_TREM2.")
        weights=PROJECT/"cache/encoder_weights"
        run(method/"scripts/fetch_edit_encoders.py","--weights",weights)
        run(SOURCE/"b_external/score_with_edit_head.py","--method",method,"--weights",weights,
            "--cache",PROJECT/"cache/private_features","--candidates",out/"results/chemical_predictions.csv",
            "--out",out/"b_external/b_head_predictions.csv")
    else:
        shutil.copyfile(SOURCE/"b_external/b_head_predictions.csv",out/"b_external/b_head_predictions.csv")
    if args.task=="dock":
        exe=PROJECT/"cache/smina"
        run(SOURCE/"fetch_smina.py",exe)
        run(SOURCE/"pose_sensitivity.py","--upstream",upstream,"--output",out/"poses","--smina",exe,"--workers","2")
    else:
        shutil.copyfile(SOURCE/"results/pose_summary.csv",out/"results/pose_summary.csv")
    run(SOURCE/"build_table.py","--root",out)
    provenance={"original_zip_sha256":ORIGINAL_SHA,"structures_and_tree_and_neighbors":"recomputed",
                "neural_predictions":"recomputed" if args.task=="neural" else "archived",
                "docking":"recomputed" if args.task=="dock" else "archived",
                "new_wet_lab_measurements":0,"binding_and_Caco2":"literature values from the staged table"}
    (out/"run_info.json").write_text(json.dumps(provenance,indent=2)+"\n",encoding="utf-8")
    with (out/"results/chemical_predictions.csv").open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    n_edits=sum(bool(r["edit_1based"]) for r in rows)
    if (len(rows),n_edits)!=(5,3):
        raise ValueError("Expected two controls and three modified candidates")
    print(f"A_CANDIDATES_OK  structures={len(rows)}  edits={n_edits}  new_wet_lab=0\n{out/'TREM2_candidates.csv'}")


if __name__=="__main__":
    main()
