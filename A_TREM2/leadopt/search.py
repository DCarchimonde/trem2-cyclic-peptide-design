"""Enumerate a finite chemical library and prioritize whole molecules on CPU."""
import importlib.util
import json
from itertools import islice

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import rdFingerprintGenerator

from run_a import original
from source.candidates import CONTROL, set_microstate
from leadopt.chemistry import (
    NATIVE, REFERENCE, SECOND_CONTROL, design_label, design_space, make_structure,
    methyl_sites, native_trypsin_contexts, space_size, substitutions,
)
from leadopt.files import ROOT, create_run, digest, finish
from leadopt.ranking import nondominated


def load_permeability():
    base = original()
    check = json.loads((ROOT / "source/results/checks.json").read_text(encoding="utf-8-sig"))
    for name, sha in check["inputs_sha256"].items():
        if digest(base / name) != sha:
            raise ValueError(f"Frozen A_01 baseline hash mismatch: {name}")
    spec = importlib.util.spec_from_file_location("private_frozen_pampa", base / "scripts/run_baseline.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    folder = base / "outputs/baseline"
    tree = joblib.load(folder / "baseline.joblib")
    data = pd.read_csv(folder / "split_assignments.csv", usecols=["canonical_smiles", "record_id", "target", "split"])
    train = data.loc[data.split.eq("train")].sort_values("record_id", kind="stable").drop_duplicates("canonical_smiles")
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    train_fp = [fp.GetFingerprint(Chem.MolFromSmiles(s)) for s in train.canonical_smiles]
    return module.molecular_features, tree, fp, train_fp, train.target.to_numpy(dtype=float), check


def structure_row(scaffold, mask):
    mol = make_structure(scaffold, mask)
    ref6 = scaffold == SECOND_CONTROL
    ion = set_microstate(SECOND_CONTROL if ref6 else CONTROL, mol)
    nsub = 0 if ref6 else len(substitutions(scaffold))
    nme = mask.bit_count()
    contexts, altered = (None, "") if ref6 else native_trypsin_contexts(scaffold, mask)
    if ref6 or (scaffold == NATIVE and mask in REFERENCE):
        family = "reference"
    elif nsub:
        family = f"substitution_{nsub}"
    else:
        family = "methyl_1_2" if nme <= 2 else "methyl_3_10"
    return dict(compound=design_label(scaffold, mask), scaffold=scaffold, mask=mask,
                methyl_sites="|".join(map(str, methyl_sites(mask))), n_methyl=nme, n_sub=nsub,
                edit_count=nsub+nme, family=family, native_RK_bonds=contexts, altered_RK_context=altered,
                neutral_smiles=Chem.MolToSmiles(mol), ionic_smiles=Chem.MolToSmiles(ion))


def score_chunk(chunk, model):
    features, tree, fp, refs, targets, _ = model
    for field, col in [("neutral_smiles", "tree"), ("ionic_smiles", "tree_ion")]:
        vectors = [features(row[field], fp)[1] for row in chunk]
        for row, value in zip(chunk, tree.predict(np.stack(vectors)), strict=True):
            row[col] = float(value)
    for row in chunk:
        query = fp.GetFingerprint(Chem.MolFromSmiles(row["neutral_smiles"]))
        sims = np.asarray(DataStructs.BulkTanimotoSimilarity(query, refs))
        near = np.argsort(-sims, kind="stable")[:5]
        row["max_train_tanimoto"] = float(sims[near[0]])
        row["nn5"] = float(np.average(targets[near], weights=sims[near]))


def verify_controls(frame):
    refs = pd.read_csv(ROOT / "source/results/chemical_predictions.csv").set_index("compound")
    ref_names = set(REFERENCE.values()) | {SECOND_CONTROL}
    if set(refs.index) != ref_names:
        raise ValueError("Reference compound set differs from A_01")
    current = frame.set_index("compound").loc[refs.index]
    for new, old in [("neutral_smiles", "neutral_smiles"), ("ionic_smiles", "sensitivity_smiles")]:
        if not current[new].eq(refs[old]).all():
            raise ValueError(f"Reference structure differs: {new}")
    errors = {}
    for new, old in [("tree", "ET_neutral_PAMPA_log10_cm_s"), ("tree_ion", "ET_ionic_PAMPA_log10_cm_s"),
                     ("nn5", "all_nn5_PAMPA_log10_cm_s")]:
        errors[new] = float((current[new] - refs[old]).abs().max())
        if errors[new] > 1e-6:
            raise ValueError(f"Reference {new} prediction differs from A_01: {errors[new]}")
    return errors


def prioritize(frame):
    source = frame.set_index(["scaffold", "mask"])
    for col in ["tree", "nn5", "tree_ion"]:
        frame["delta_" + col] = frame[col] - source.loc[(NATIVE, 0), col]
    for row in frame.itertuples():
        neighbours = [(row.scaffold, row.mask ^ (1 << (p-2))) for p in methyl_sites(row.mask)]
        if row.scaffold not in (NATIVE, SECOND_CONTROL):
            subs = substitutions(row.scaffold)
            for sub in subs:
                neighbours.append(("+".join(s for s in subs if s != sub) or NATIVE, row.mask))
        if neighbours:
            for col in ["tree", "nn5"]:
                best = max(source.at[k, col] for k in neighbours)
                frame.loc[row.Index, "gain_over_best_one_edit_back_" + col] = getattr(row, col) - best
    frame["both_pampa_gain"] = frame[["delta_tree", "delta_nn5"]].round(6).gt(0).all(axis=1)
    design = frame[~frame.compound.eq(SECOND_CONTROL)]
    obj = {"tree": 1, "nn5": 1, "edit_count": -1}
    frame["pareto_in_library"] = False
    frame.loc[design.index, "pareto_in_library"] = nondominated(design, obj)
    selected = frame[frame.family.eq("reference")].copy()
    selected["reason"] = "fixed_reference"
    picks = [selected]
    for family, items in frame[~frame.family.eq("reference")].groupby("family", sort=True):
        items = items.copy()
        items["family_front"] = nondominated(items, obj)
        ranks = items[["tree", "nn5"]].round(6).rank(ascending=False, method="min")
        items["worst_model_rank"] = ranks.max(axis=1)
        order = items.sort_values(["family_front", "worst_model_rank", "max_train_tanimoto", "edit_count", "compound"],
                                  ascending=[False, True, False, True, True])
        first = order.iloc[0]
        # Prefer a different substitution scaffold or methyl pattern for the second review slot.
        if family.startswith("substitution"):
            diverse = order[order.scaffold.ne(first.scaffold)]
        else:
            other_masks = order["mask"].astype(int).map(lambda x: (x ^ int(first["mask"])).bit_count())
            diverse = order[other_masks >= 2]
        second = diverse.iloc[0] if not diverse.empty else order.iloc[1]
        pair = order.loc[[first.name, second.name]].copy()
        pair["reason"] = ["best_balanced_family_rank", "diversity_comparator"]
        picks.append(pair)
    return pd.concat(picks, ignore_index=True)


def main():
    out = create_run("lead_search")
    model = load_permeability()
    library = design_space()
    rows = []
    while batch := list(islice(library, 64)):
        chunk = [structure_row(scaffold, mask) for scaffold, mask in batch]
        score_chunk(chunk, model)
        rows.extend(chunk)
        print(f"Whole molecules scored {len(rows)}/{space_size()}", flush=True)
    control = structure_row(SECOND_CONTROL, 0)
    score_chunk([control], model)
    frame = pd.DataFrame([*rows, control])
    if len(rows) != space_size() or not frame.neutral_smiles.is_unique or not frame.compound.is_unique:
        raise ValueError("Incomplete or duplicated chemical space")
    ref_errors = verify_controls(frame)
    shortlist = prioritize(frame)
    frame.to_csv(out / "library.csv", index=False)
    shortlist.to_csv(out / "shortlist.csv", index=False)
    check = model[-1]
    finish(out, stage="search", designed_structures=len(rows), methyl_only_including_parent=2**10,
           one_substitution=int(frame.n_sub.eq(1).sum()), two_substitutions=int(frame.n_sub.eq(2).sum()),
           outside_control=SECOND_CONTROL, shortlist=len(shortlist), controls=len(REFERENCE) + 1,
           controls_verified=sorted(set(REFERENCE.values()) | {SECOND_CONTROL}), baseline_max_error=ref_errors,
           train_ring_disulfides=check["train_ring_disulfide"], train_records=check["train_records"],
           global_pareto=int(frame.pareto_in_library.sum()), shortlist_sha256=digest(out / "shortlist.csv"),
           baseline_input_sha256=check["inputs_sha256"], rdkit=rdBase.rdkitVersion,
           new_measurements=0)
    print(f"A_LEAD_SEARCH_OK designs={len(rows)} methyl_scaffold={2**10} shortlist={len(shortlist)} controls=5")
