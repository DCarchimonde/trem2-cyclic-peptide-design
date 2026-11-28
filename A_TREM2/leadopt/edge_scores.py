"""Run in cyc_b with private cache/output and read-only B model inputs."""
import ast
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem
from source.candidates import atom_lookup
from leadopt.chemistry import NATIVE, SECOND_CONTROL, design_label, make_structure, methyl_sites
from leadopt.files import ROOT, create_run, digest, finish, search_run


def indexed_smiles(scaffold, mask, site):
    m = make_structure(scaffold, mask, ion=True)
    atom_id = atom_lookup(m)[site, "N"]
    s = Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)
    return s, ast.literal_eval(m.GetProp("_smilesAtomOutputOrder")).index(atom_id)


def edges_for(shortlist):
    molecules = {(NATIVE, 1 << k) for k in range(10)}
    molecules.update((r.scaffold, int(r.mask)) for r in shortlist.itertuples() if r.scaffold != SECOND_CONTROL)
    for scaffold, mask in sorted(molecules):
        for site in methyl_sites(mask):
            prev = mask ^ (1 << (site - 2))
            p, pn = indexed_smiles(scaffold, prev, site)
            v, vn = indexed_smiles(scaffold, mask, site)
            product = design_label(scaffold, mask)
            yield dict(pair_id=f"{product}_N{site}", group_id=design_label(scaffold, prev), compound=product,
                       added_site=site, parent_smiles=p, variant_smiles=v, parent_n_idx=pn, variant_n_idx=vn)


def main(search, b_project):
    source, info = search_run(search)
    b = Path(b_project).resolve()
    if not (b / "scripts/fit_edits.py").is_file():
        raise SystemExit(f"Set --b-project to your extracted B_PAMPA directory: {b}")
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(b / "scripts"))
    import torch
    from fetch_edit_encoders import verify
    from fit_edits import HEADS, eligible, make_head, make_x, molecule_bank, normalize_prediction_pairs, scaling

    out = create_run("lead_edges")
    # Prefer the distributed frozen heads for comparability to A_02. The B_04 fit is a fallback.
    candidates = [b / "results/model/fitted"] + [p / "model/fitted" for p in sorted((b / "runs").glob("train_*"), reverse=True)]
    fitted = next((p for p in candidates if all((p / f"{h}.pt").is_file() for h in HEADS)), None)
    if fitted is None:
        raise FileNotFoundError("No full B head set found. Use your same B_04 project folder.")
    weights = None
    for p in [b / "cache/weights", ROOT / "cache/encoder_weights"]:
        try:
            verify(p)
            weights = p
            break
        except (FileNotFoundError, ValueError):
            continue
    if weights is None:
        weights = ROOT / "cache/encoder_weights"
        verify(weights, fetch=True)

    inputs = list(edges_for(pd.read_csv(source / "shortlist.csv")))
    normalized, skipped = [], []
    for edge in inputs:
        try:
            normalized.append(normalize_prediction_pairs(pd.DataFrame([edge])))
        except (ValueError, KeyError) as err:
            skipped.append({"pair_id": edge["pair_id"], "group_id": edge["group_id"], "reason": str(err)})
    if normalized:
        df = pd.concat(normalized, ignore_index=True)
        bank = molecule_bank(df, weights, out / "private_features", 2)
        ok, dropped = eligible(df, bank, complete=False)
        skipped.extend(dropped.to_dict("records") if isinstance(dropped, pd.DataFrame) else dropped)
    else:
        ok = pd.DataFrame()
    pd.DataFrame(skipped, columns=["pair_id", "group_id", "reason"]).to_csv(out / "excluded.csv", index=False)
    if ok.empty:
        raise SystemExit(f"No encodable verified one-methyl edges. Inspect {out / 'excluded.csv'}")
    for head in HEADS:
        state = torch.load(fitted / f"{head}.pt", map_location="cpu", weights_only=True)
        net = make_head(state["weight_dims"])
        net.load_state_dict(state["state"])
        net.eval()
        scale = {k: v.numpy() for k, v in state["scale"].items()}
        with torch.inference_mode():
            ok[head + "_delta"] = net(scaling(make_x(ok, bank, head), scale)).numpy()
    score_cols = [h + "_delta" for h in HEADS]
    if not np.isfinite(ok[score_cols].to_numpy()).all() or len(ok) + len(skipped) != len(inputs):
        raise ValueError("Incomplete B edge accounting")
    ok.to_csv(out / "edge_scores.csv", index=False)
    finish(out, stage="edges", search=source.name, shortlist_sha256=info["shortlist_sha256"], requested=len(inputs),
           scored=len(ok), excluded=len(skipped), fitted_path=str(fitted),
           weights_sha256={h: digest(fitted / f"{h}.pt") for h in HEADS}, microstate="A_02 ionic",
           score_semantics="one specified N-methylation from the actual precursor")
    print(f"A_LEAD_EDGES_OK requested={len(inputs)} scored={len(ok)} excluded={len(skipped)}")
