"""Screen up to three backbone N-methylations using the installed private A project."""

import hashlib
import importlib.util
import json
from datetime import datetime
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from run_a import original
from source.candidates import CONTROL, RES, append_atom, atom_lookup, reconstruct, set_microstate


ROOT = Path(__file__).resolve().parent
MAX_METHYLS = 3
METHODS = ("tree", "nn5")


def site_label(sites):
    return "+".join(f"{RES[CONTROL][i - 1]}{i}" for i in sites) or "parent"


def backbone_sites(parent, atoms):
    sites = []
    for pos in range(2, len(RES[CONTROL]) + 1):
        nitrogen = parent.GetAtomWithIdx(atoms[pos, "N"])
        neighbours = {atom.GetIdx() for atom in nitrogen.GetNeighbors()}
        if (neighbours == {atoms[pos - 1, "C"], atoms[pos, "CA"]}
                and nitrogen.GetTotalNumHs() == 1 and nitrogen.GetFormalCharge() == 0):
            sites.append(pos)
    return sites


def build_variant(parent, atoms, sites, parent_smiles):
    variant = Chem.RWMol(parent)
    for pos in sites:
        append_atom(variant, atoms[pos, "N"], pos, "CME", RES[CONTROL][pos - 1])
    Chem.SanitizeMol(variant)
    if sites:
        recovered = Chem.RWMol(variant)
        for idx in range(variant.GetNumAtoms() - 1, parent.GetNumAtoms() - 1, -1):
            recovered.RemoveAtom(idx)
        Chem.SanitizeMol(recovered)
        if Chem.MolToSmiles(recovered) != parent_smiles:
            raise ValueError(f"Demethylation did not recover the parent for {site_label(sites)}.")
    return Chem.Mol(variant)


def enumerate_graphs():
    parent = reconstruct(CONTROL, 0)
    parent_smiles = Chem.MolToSmiles(parent)
    atoms = atom_lookup(parent)
    positions = backbone_sites(parent, atoms)
    rows = {}
    seen = set()
    for size in range(MAX_METHYLS + 1):
        for sites in combinations(positions, size):
            variant = build_variant(parent, atoms, sites, parent_smiles)
            neutral = Chem.MolToSmiles(variant)
            if neutral in seen:
                raise ValueError(f"Duplicate structure at {site_label(sites)}.")
            seen.add(neutral)
            ion = Chem.MolToSmiles(set_microstate(CONTROL, variant))
            rows[sites] = dict(sites=site_label(sites), n_methyl=size,
                               neutral_smiles=neutral, sensitivity_smiles=ion)

    previous = pd.read_csv(ROOT / "source/results/chemical_predictions.csv")
    for ref in previous[previous.parent.eq(CONTROL)].itertuples():
        sites = () if pd.isna(ref.edit_1based) else (int(ref.edit_1based),)
        row = rows[sites]
        if (row["neutral_smiles"], row["sensitivity_smiles"]) != (ref.neutral_smiles, ref.sensitivity_smiles):
            raise ValueError(f"Structure differs from A_01 for {ref.compound}.")
    return positions, rows


def read_frozen_baseline():
    base = original()
    checks = json.loads((ROOT / "source/results/checks.json").read_text(encoding="utf-8-sig"))
    for relative, expected in checks["inputs_sha256"].items():
        with (base / relative).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != expected:
                raise ValueError(f"Archived baseline input differs: {relative}")
    spec = importlib.util.spec_from_file_location("a04_frozen_baseline", base / "scripts/run_baseline.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    folder = base / "outputs/baseline"
    model = joblib.load(folder / "baseline.joblib")
    train = pd.read_csv(folder / "split_assignments.csv", usecols=["canonical_smiles", "record_id", "target", "split"])
    # Match the A_01 five-neighbour tie break before selecting distinct structures.
    train = train[train.split.eq("train")].sort_values("record_id", kind="stable").drop_duplicates("canonical_smiles")
    return module.molecular_features, model, train, checks


def score_whole_molecules(rows):
    features, model, train, checks = read_frozen_baseline()
    fp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    refs = [fp.GetFingerprint(Chem.MolFromSmiles(s)) for s in train.canonical_smiles]
    targets = train.target.to_numpy(dtype=float)
    for structure, column in [("neutral_smiles", "tree"), ("sensitivity_smiles", "tree_ion")]:
        vectors = [features(row[structure], fp)[1] for row in rows.values()]
        for row, estimate in zip(rows.values(), model.predict(np.stack(vectors)), strict=True):
            row[column] = float(estimate)
    for row in rows.values():
        query = fp.GetFingerprint(Chem.MolFromSmiles(row["neutral_smiles"]))
        sim = np.asarray(DataStructs.BulkTanimotoSimilarity(query, refs))
        nearest = np.argsort(-sim, kind="stable")[:5]
        row["max_train_tanimoto"] = float(sim[nearest[0]])
        row["nn5"] = float(np.average(targets[nearest], weights=sim[nearest]))
    return checks


def compare_subsets(rows):
    for sites, row in rows.items():
        for col in (*METHODS, "tree_ion"):
            row[f"delta_{col}"] = row[col] - rows[()][col]
        if not sites:
            continue
        subsets = [sub for n in range(len(sites)) for sub in combinations(sites, n)]
        for method in METHODS:
            best = max(subsets, key=lambda sub: rows[sub][method])
            row[f"best_subset_{method}"] = rows[best]["sites"]
            row[f"gain_over_best_subset_{method}"] = row[method] - rows[best][method]
        # Six decimal places treat numerical noise as equality.
        row["improves_all_subsets_both"] = all(
            round(row[f"gain_over_best_subset_{method}"], 6) > 0 for method in METHODS
        )
    return pd.DataFrame(rows.values())


def review_table(frame):
    variants = frame[frame.n_methyl.gt(0)].copy()
    rank_cols = []
    for method in METHODS:
        col = f"rank_{method}"
        variants[col] = variants[method].round(6).groupby(variants.n_methyl).rank(ascending=False, method="min")
        rank_cols.append(col)
    variants["worse_rank"] = variants[rank_cols].max(axis=1)
    variants["rank_sum"] = variants[rank_cols].sum(axis=1)
    ordered = variants.sort_values(
        ["n_methyl", "improves_all_subsets_both", "worse_rank", "rank_sum", "sites"],
        ascending=[True, False, True, True, True]
    )
    selected = ordered.groupby("n_methyl", sort=False).head(3).copy()
    selected["reason"] = "order_review"
    # Always report the two earlier leads and their combination for direct comparison.
    anchors = {site_label(sites) for sites in [(5,), (10,), (5, 10)]}
    selected.loc[selected.sites.isin(anchors), "reason"] = "order_review_and_prior_comparison"
    extra = ordered[ordered.sites.isin(anchors - set(selected.sites))].copy()
    extra["reason"] = "prior_comparison"
    review = pd.concat([selected, extra], ignore_index=True)
    return review[[
        "sites", "n_methyl", "reason", "delta_tree", "delta_nn5", "delta_tree_ion",
        "best_subset_tree", "gain_over_best_subset_tree", "best_subset_nn5",
        "gain_over_best_subset_nn5", "improves_all_subsets_both", "max_train_tanimoto", *rank_cols
    ]]


def main():
    positions, rows = enumerate_graphs()
    print(f"Scoring {len(rows)} whole structures on CPU.", flush=True)
    checks = score_whole_molecules(rows)
    frame = compare_subsets(rows)
    review = review_table(frame)
    counts = {int(n): int(count) for n, count in frame.n_methyl.value_counts().items()}
    summary = {
        "parent": CONTROL, "eligible_sites": [site_label((i,)) for i in positions],
        "structures_including_parent": len(frame), "counts_by_methyls": counts,
        "both_methods_improve_over_every_subset": {
            str(n): int(frame.loc[frame.n_methyl.eq(n), "improves_all_subsets_both"].sum()) for n in range(1, MAX_METHYLS + 1)
        },
        "endpoint": "predicted log10 PAMPA permeability (cm/s)",
        "models": "A_01 frozen ExtraTrees and five nearest neighbours on neutral graphs; ionised ExtraTrees for sensitivity",
        "shortlist": "Three review rows per methyl count; prefer both predicted gains above every proper subset, then minimise worse within-order rank, rank sum, and site label. Includes the prior pair and constituent singles.",
        "original_train_records": checks["train_records"],
        "original_train_ring_disulfide_records": checks["train_ring_disulfide"],
        "original_train_nonzero_charge_records": checks["train_nonzero_charge"],
        "baseline_inputs_sha256": checks["inputs_sha256"],
        "new_wet_lab": 0,
    }
    base = ROOT / "runs"
    base.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix=".a04_", dir=base) as temp:
        staging = Path(temp) / "out"
        staging.mkdir()
        frame.to_csv(staging / "all_candidates.csv", index=False, encoding="utf-8-sig")
        review.to_csv(staging / "shortlist.csv", index=False, encoding="utf-8-sig")
        (staging / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        tag = Path(temp).name.removeprefix(".a04_")
        out = base / f"combinations_{datetime.now():%Y%m%d_%H%M%S}_{tag}"
        staging.rename(out)
    print(f"Private results: {out}", flush=True)
    print(f"A_COMBINATIONS_OK sites={len(positions)} single={counts.get(1, 0)} "
          f"double={counts.get(2, 0)} triple={counts.get(3, 0)} structures={len(frame)} new_wet_lab=0", flush=True)


if __name__ == "__main__":
    main()
