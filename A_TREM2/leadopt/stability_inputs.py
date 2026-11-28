"""Audit the native half-life input and score one fixed alternative spelling of the same graph."""
import json
import math
from collections import defaultdict
from pathlib import Path

import pandas as pd
from rdkit import Chem

from leadopt.files import create_run, digest, finish, matched_run, search_run
from leadopt.public_models import ASSETS, ENCODERS, RELEASE, offline_predictor, token_info


def kekule_smiles(original):
    mol = Chem.MolFromSmiles(original)
    if mol is None:
        raise ValueError("invalid_native_smiles")
    key = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    alternate = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True, kekuleSmiles=True)
    back = Chem.MolFromSmiles(alternate)
    if back is None or Chem.MolToSmiles(back, canonical=True, isomericSmiles=True) != key:
        raise ValueError("different_isomeric_graph_after_roundtrip")
    return key, alternate


def input_details(embedder, smiles):
    ids, issues, stereo_blind = token_info(embedder, smiles)
    tok = embedder.tokenizer
    pieces = tok.tokenize(smiles)
    piece_ids = tok.convert_tokens_to_ids(pieces)
    unknown = sorted({piece for piece, idx in zip(pieces, piece_ids, strict=True) if idx == tok.unk_token_id})
    if "".join(pieces) != smiles:
        issues.append("unrepresented_characters")
    if stereo_blind:
        issues.append("all_stereo_markers_lost")
    return ids, issues, json.dumps(unknown, ensure_ascii=False)


def main(search):
    src, about = search_run(search)
    public = matched_run("lead_public", about)
    native = json.loads((public / "summary.json").read_text(encoding="utf-8"))
    if native["heads_revision"] != RELEASE or tuple(native["encoders"]["clm"]) != ENCODERS["clm"]:
        raise ValueError("The A_08b run uses a different stability model or encoder revision.")
    score_path = public / "model_scores.csv"
    score_hash = digest(score_path)
    short = pd.read_csv(src / "shortlist.csv", usecols=["compound", "neutral_smiles"])
    scores = pd.read_csv(score_path, usecols=["compound", "public_stability", "public_stability_reason"])
    if set(short.compound) != set(scores.compound):
        raise ValueError("The A_08b compound set differs from this shortlist.")
    panel = short.merge(scores, on="compound", validate="one_to_one")

    predictor = offline_predictor()
    embedder = predictor.smiles_embedder
    head_hash = digest(Path(predictor.meta[("halflife", "smiles")]["artifact"]))
    if head_hash != native["heads_model_sha256"]["halflife"]:
        raise ValueError("The local stability head differs from the one used by A_08b.")

    out = create_run("lead_stability_inputs")
    grouped = defaultdict(list)
    audit = []
    # Use the same RDKit writing rule throughout. Input checks precede all score calculations.
    for row in panel.itertuples():
        ids, native_issues, unknown = input_details(embedder, row.neutral_smiles)
        entry = dict(compound=row.compound, native_stability=row.public_stability,
                     native_reason=row.public_stability_reason, native_token_count=len(ids),
                     native_unknown_pieces=unknown, native_input_check="|".join(native_issues),
                     kekule_smiles="", kekule_token_count=None, kekule_unknown_pieces="",
                     kekule_stability_score=None, kekule_issues=[])
        audit.append(entry)
        try:
            key, alternative = kekule_smiles(row.neutral_smiles)
            alt_ids, issues, pieces = input_details(embedder, alternative)
        except (ValueError, RuntimeError) as exc:
            entry["kekule_issues"].append(f"{type(exc).__name__}: {exc}")
            continue
        entry.update(kekule_smiles=alternative, kekule_token_count=len(alt_ids),
                     kekule_unknown_pieces=pieces, kekule_issues=issues)
        grouped[alt_ids].append((key, entry))

    for group in grouped.values():
        if len({key for key, _ in group}) > 1:
            for _, entry in group:
                entry["kekule_issues"].append("identical_tokens_to_another_structure")

    for entry in audit:
        issues = entry.pop("kekule_issues")
        if not issues:
            try:
                value = float(predictor.predict_property("halflife", "smiles", entry["kekule_smiles"])["score"])
                if not math.isfinite(value):
                    raise ValueError("nonfinite_score")
                entry["kekule_stability_score"] = value
            except (ValueError, TypeError, RuntimeError, KeyError) as exc:
                issues.append(f"{type(exc).__name__}: {exc}")
        entry["kekule_stability_reason"] = "|".join(issues)
    frame = pd.DataFrame(audit)
    table_path = out / "stability_inputs.csv"
    frame.to_csv(table_path, index=False)
    native_n = int(frame.native_stability.notna().sum())
    alt_n = int(frame.kekule_stability_score.notna().sum())
    parent_score = frame.loc[frame.compound.eq("TREM2-12"), "kekule_stability_score"].item()
    parent_scored = bool(pd.notna(parent_score))
    tok_dir = ASSETS / "heads/tokenizer"
    if digest(score_path) != score_hash:
        raise ValueError("The A_08b scores changed during the stability check. Run A_08c again.")
    finish(out, stage="stability_inputs", search=src.name, shortlist_sha256=about["shortlist_sha256"],
           public_run=public.name, public_scores_sha256=score_hash, stability_csv_sha256=digest(table_path),
           head_sha256=head_hash, encoder_revision=ENCODERS["clm"][1],
           tokenizer_sha256={f: digest(tok_dir / f) for f in ("new_splits.txt", "new_vocab.txt")},
           native_scored=native_n, kekule_scored=alt_n, total=len(frame), kekule_parent_scored=parent_scored,
           note="Kekule is a model-input sensitivity analysis on the same stereochemical graph.")
    print(f"A_STABILITY_INPUTS_CHECKED native={native_n}/{len(frame)} kekule={alt_n}/{len(frame)} "
          f"parent_kekule={int(parent_scored)}")
