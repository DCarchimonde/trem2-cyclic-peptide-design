"""Pinned PeptiVerse SMILES regressors. Setup downloads public files; scoring runs offline."""
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

from leadopt.files import ROOT, create_run, digest, finish, search_run

ASSETS = ROOT / "cache/lead_peptiverse"
ENV_DIR = ROOT / "cache/lead_peptiverse_env"
REQ = ROOT / "leadopt/peptiverse-requirements.txt"
RELEASE = "8cf0b21dae356278ae96b414a088e4360357d16c"
HEAD_DIRS = {"permeability_pampa": "permeability_pampa/cnn_chemberta",
             "halflife": "half_life/xgb_peptideclm", "binding_affinity": "binding_affinity/chemberta_smiles_pooled"}
ENCODERS = {
    "chem": ("DeepChem/ChemBERTa-77M-MLM", "ed8a5374f2024ec8da53760af91a33fb8f6a15ff", "pytorch_model.bin"),
    "clm": ("aaronfeller/PeptideCLM-23M-all", "a0847d8231d236645a2c4f629590118716c6fdda", "pytorch_model.bin"),
    "esm": ("biohub/esm2_t33_650M_UR50D", "08e4846e537177426273712802403f7ba8261b6c", "model.safetensors"),
}


def interpreter():
    return ENV_DIR / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def setup():
    ASSETS.mkdir(parents=True, exist_ok=True)
    if not interpreter().is_file():
        subprocess.run([sys.executable, "-m", "venv", str(ENV_DIR)], check=True)
    stamp = ENV_DIR / "lead-requirements.sha256"
    if not stamp.is_file() or stamp.read_text().strip() != digest(REQ):
        subprocess.run([str(interpreter()), "-m", "pip", "install", "-r", str(REQ)], check=True)
        stamp.write_text(digest(REQ), encoding="ascii")
    subprocess.run([str(interpreter()), "-B", "-X", "utf8", str(ROOT / "run_lead.py"), "fetch-models"], check=True)


def fetch():
    from huggingface_hub import snapshot_download
    heads = ASSETS / "heads"
    patterns = ["inference.py", "basic_models.txt", "tokenizer/*"]
    for folder in HEAD_DIRS.values():
        patterns.extend("training_classifiers/" + folder + "/" + f for f in
                        ["best_model*", "model.json", "model.ubj", "final_model.json", "seed_1986/model.pt"])
    snapshot_download("ChatterjeeLab/PeptiVerse", revision=RELEASE, local_dir=heads, allow_patterns=patterns)
    for key, (repo, rev, weight) in ENCODERS.items():
        dest = ASSETS / key
        snapshot_download(repo, revision=rev, local_dir=dest,
                          allow_patterns=[weight, "config.json", "tokenizer*.json", "special_tokens_map.json",
                                          "vocab.*", "added_tokens.json", "merges.txt"])
        if not (dest / weight).is_file():
            raise FileNotFoundError(dest / weight)
    # Keep only the three published SMILES heads in the manifest to avoid loading unrelated models.
    selected = []
    with (heads / "basic_models.txt").open(encoding="utf-8-sig", newline="") as f:
        for row in csv.reader(f, skipinitialspace=True):
            if row and row[0].strip().lower() in HEAD_DIRS:
                selected.append([row[0].strip(), "-", row[2].strip(), "Regression", "-", "-"])
    if len(selected) != 3:
        raise ValueError("Public model manifest does not match the pinned three endpoints")
    with (ASSETS / "lead_manifest.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["Properties", "Best_Model_WT", "Best_Model_SMILES", "Type", "Threshold_WT", "Threshold_SMILES"])
        writer.writerows(selected)
    for folder in HEAD_DIRS.values():
        path = heads / "training_classifiers" / folder
        if not any(p.is_file() for p in path.rglob("*")):
            raise FileNotFoundError(f"No public checkpoint downloaded at {path}")
    (ASSETS / "release.json").write_text(json.dumps(dict(heads=RELEASE, encoders=ENCODERS), indent=2))
    print("A_PUBLIC_MODELS_READY heads=3 encoders=3")


def offline_search(search, task="models-offline"):
    if not (ASSETS / "release.json").is_file() or not interpreter().is_file():
        raise SystemExit("Use A_08a_Prepare_Models once before A_08b_Public_Scores.")
    src, _ = search_run(search)
    env = dict(os.environ, HF_HUB_OFFLINE="1", TRANSFORMERS_OFFLINE="1", HF_HUB_DISABLE_TELEMETRY="1", WANDB_MODE="disabled")
    subprocess.run([str(interpreter()), "-B", "-X", "utf8", "-u", str(ROOT / "run_lead.py"),
                    task, "--search", src.name], check=True, env=env)


def domain_sequence():
    three = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
    letters = dict(zip(three, "ARNDCQEGHILKMFPSTWYV", strict=True))
    pdb = ROOT / "source/poses/receptor_input.pdb"
    lines = pdb.read_text().splitlines()
    ca = [l for l in lines if l.startswith("ATOM") and l[21] == "A" and l[12:16].strip() == "CA"]
    if [int(l[22:26]) for l in ca] != list(range(21, 130)):
        raise ValueError("Expected the 109 ordered WT 5UD7-A positions 21 through 129")
    return "".join(letters[l[17:20]] for l in ca)


def token_info(embedder, smiles):
    tok = embedder.tokenizer
    ids = tuple(tok(smiles, add_special_tokens=True, truncation=False)["input_ids"])
    problems = []
    if len(ids) > embedder.max_len:
        problems.append("truncation")
    if tok.unk_token_id in ids:
        problems.append("unknown_token")
    # Detect complete loss of stereochemical markers at this model input.
    stripped = re.sub(r"@+|[/\\]", "", smiles)
    stereo_blind = stripped != smiles and ids == tuple(tok(stripped, truncation=False)["input_ids"])
    return ids, problems, stereo_blind


def offline_predictor():
    import torch
    if os.environ.get("HF_HUB_OFFLINE") != "1":
        raise SystemExit("Launch through the Windows offline model configuration.")
    heads = ASSETS / "heads"
    sys.path.insert(0, str(heads))
    from inference import PeptiVersePredictor
    torch.set_num_threads(min(4, os.cpu_count() or 1))
    return PeptiVersePredictor(manifest_path=ASSETS / "lead_manifest.csv", classifier_weight_root=heads,
                               esm_name=str(ASSETS / "esm"), clm_name=str(ASSETS / "clm"),
                               chemberta_name=str(ASSETS / "chem"), device="cpu")


def main(search):
    import pandas as pd
    src, about = search_run(search)
    out = create_run("lead_public")
    model = offline_predictor()
    target = domain_sequence()
    shortlist = pd.read_csv(src / "shortlist.csv")
    rows = [{"compound": r.compound, "smiles": r.neutral_smiles} for r in shortlist.itertuples()]
    for tag, emb in [("chem", model.chemberta_embedder), ("clm", model.smiles_embedder)]:
        grouped = defaultdict(list)
        for row in rows:
            ids, issues, blind = token_info(emb, row["smiles"])
            grouped[ids].append(row)
            row[tag + "_issues"] = issues
            row[tag + "_no_stereo_signal"] = blind
        for group in grouped.values():
            if len(group) > 1:
                for row in group:
                    row[tag + "_issues"].append("identical_tokens_to_another_structure")
    for i, row in enumerate(rows, 1):
        for endpoint, tag, column in [("permeability_pampa", "chem", "public_pampa"),
                                      ("halflife", "clm", "public_stability"),
                                      ("binding_affinity", "chem", "public_binding")]:
            row[column] = None
            reason = "|".join(row[tag + "_issues"])
            if not reason:
                try:
                    if endpoint == "binding_affinity":
                        score = model.predict_binding_affinity("smiles", target, row["smiles"])["affinity"]
                    else:
                        score = model.predict_property(endpoint, "smiles", row["smiles"])["score"]
                    if not math.isfinite(score):
                        raise ValueError("nonfinite score")
                    row[column] = float(score)
                except (ValueError, TypeError, RuntimeError, KeyError) as exc:
                    reason = f"{type(exc).__name__}: {exc}"
            row[column + "_reason"] = reason
        print(f"Public properties {i}/{len(rows)}", flush=True)
    frame = pd.DataFrame(rows).drop(columns=["smiles", "chem_issues", "clm_issues"])
    frame.to_csv(out / "model_scores.csv", index=False)
    scores = ["public_pampa", "public_stability", "public_binding"]
    complete = int(frame[scores].notna().all(axis=1).sum())
    finish(out, stage="public", search=src.name, shortlist_sha256=about["shortlist_sha256"],
           heads_revision=RELEASE, encoders=ENCODERS, target="5UD7-A coordinate-covered Ig domain, 21-129",
           target_sha256=hashlib.sha256(target.encode()).hexdigest(), heads_model_sha256={
               key: digest(Path(model.meta[(key,"smiles")]["artifact"])) for key in HEAD_DIRS},
           supported={k: int(frame[k].notna().sum()) for k in scores}, complete=complete, total=len(frame))
    if not complete:
        raise SystemExit("A_LEAD_MODELS_REVIEW complete=0 (see model_scores.csv)")
    print(f"A_LEAD_MODELS_OK complete={complete}/{len(frame)}")
