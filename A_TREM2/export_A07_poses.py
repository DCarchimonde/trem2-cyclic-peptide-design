"""Copy the scored poses from the matching local A_07 run into a shareable ZIP."""
import argparse
import csv
import hashlib
import json
import tempfile
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


PROJECT = Path(__file__).resolve().parent
RUN_NAME = "lead_poses_20261127_231743_623276_rbtt0y5k"
SHORTLIST_SHA = "a0d0530fb4e4a191720be4bfb1fae7f37b7fcfd84c8898792539728267bd23d4"
POSE_SUMMARY_SHA = "7156baaaedc871c94ed6d4e270a408ab891c7e715c152b97b913b6cc6408733e"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, nargs="?", default=Path(r"D:\Research\rp-private\A_TREM2\runs") / RUN_NAME)
    src = parser.parse_args().run
    meta = json.loads((src / "summary.json").read_text(encoding="utf-8-sig"))
    if meta.get("stage") != "poses" or meta.get("shortlist_sha256") != SHORTLIST_SHA:
        raise ValueError("This A_07 run does not match the published shortlist.")
    pose_table = src / "pose_summary.csv"
    if hashlib.sha256(pose_table.read_bytes()).hexdigest() != POSE_SUMMARY_SHA:
        raise ValueError("The local pose summary does not match the table used in this A_09 decision.")
    with (PROJECT / "examples/shortlist.csv").open(encoding="utf-8-sig", newline="") as f:
        names = [r["compound"] for r in csv.DictReader(f)]
    seeds = meta["seeds"]
    if len(set(names)) != 13 or len(names) != 13 or set(seeds) != {123, 2026, 3407} or len(seeds) != 3:
        raise ValueError("Expected the 13 shortlisted compounds and the three archived pose seeds.")
    target = PROJECT / "examples/A07_poses.zip"
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        built = Path(tmp) / target.name
        with ZipFile(built, "w", ZIP_DEFLATED) as out:
            for name in names:
                if Path(name).name != name or "/" in name or "\\" in name:
                    raise ValueError("Unexpected compound name in the shortlist")
                for seed in seeds:
                    folder = src / f"{name}_s{seed}"
                    status = json.loads((folder / "result.json").read_text(encoding="utf-8-sig"))
                    if status.get("compound") != name or status.get("seed") != seed or not status.get("success"):
                        raise ValueError(f"Missing completed pose for {name}, seed {seed}")
                    out.write(folder / "pose.pdbqt", f"{name}_s{seed}/pose.pdbqt")
            out.write(pose_table, "pose_summary.csv")
            out.write(src / "summary.json", "summary.json")
        built.replace(target)
    print(f"A_SHARE_POSES_OK poses={len(names)*len(seeds)} file={target}")


if __name__ == "__main__":
    main()
