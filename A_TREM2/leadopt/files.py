"""Run selection and provenance for the local private project."""
import hashlib
import json
import tempfile
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCHEMA = 1


def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def create_run(stage):
    root = ROOT / "runs"
    root.mkdir(exist_ok=True)
    prefix = datetime.now().strftime(stage + "_%Y%m%d_%H%M%S_%f_")
    out = Path(tempfile.mkdtemp(prefix=prefix, dir=root))
    print(f"New private results: {out}", flush=True)
    return out


def finish(out, **info):
    data = {"schema": SCHEMA, "run": out.name, **info}
    temp = out / "summary.tmp"
    temp.write_text(json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(out / "summary.json")


def search_run(explicit=None):
    base = ROOT / "runs"
    if explicit:
        paths = [Path(explicit) if Path(explicit).is_absolute() else base / explicit]
    else:
        paths = sorted(base.glob("lead_search_*"), reverse=True)
    for path in paths:
        marker = path / "summary.json"
        if not marker.is_file():
            continue
        info = json.loads(marker.read_text(encoding="utf-8"))
        if info.get("stage") == "search" and info["schema"] == SCHEMA:
            if digest(path / "shortlist.csv") != info["shortlist_sha256"]:
                raise ValueError(f"Shortlist changed since completion: {path}")
            return path, info
    raise SystemExit("Run A_05_Lead_Search first or set --search to a completed A_05 run.")


def matched_run(prefix, about, required=True, **provenance):
    criteria = {"search": about["run"], "shortlist_sha256": about["shortlist_sha256"], **provenance}
    for folder in sorted((ROOT / "runs").glob(prefix + "_*"), reverse=True):
        marker = folder / "summary.json"
        if marker.is_file():
            info = json.loads(marker.read_text(encoding="utf-8"))
            if all(info.get(key) == value for key, value in criteria.items()):
                return folder
    if required:
        raise SystemExit(f"Missing '{prefix}' results for {about['run']}. Check the preceding configuration.")
    return None
