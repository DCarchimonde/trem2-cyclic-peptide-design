"""Compare shortlisted designs with their parent using actual, matched stage outputs."""
import json

import numpy as np
import pandas as pd
from leadopt.chemistry import CONTROL, SECOND_CONTROL
from leadopt.files import ROOT, create_run, digest, finish, matched_run, search_run
from leadopt.ranking import nondominated


def record_front(frame, eligible_poses, directions, complete_col, front_col):
    finite = np.isfinite(frame[list(directions)].to_numpy(dtype=float)).all(axis=1)
    complete = eligible_poses & finite
    frame[complete_col] = complete
    parent_ok = bool(complete.loc[frame.compound.eq(CONTROL)].item())
    can_rank = parent_ok and bool((complete & frame.compound.ne(CONTROL)).any())
    front = pd.Series(pd.NA, index=frame.index, dtype="boolean")
    count = None
    if can_rank:
        front.loc[complete] = nondominated(frame.loc[complete], directions)
        count = int((front.fillna(False) & frame.compound.ne(CONTROL)).sum())
    frame[front_col] = front
    return dict(eligible_including_parent=int(complete.sum()), parent_eligible=parent_ok,
                can_rank=can_rank, pareto_designs_excluding_parent=count, directions=directions)


def main(search):
    src, info = search_run(search)
    poses = matched_run("lead_poses", info)
    public = matched_run("lead_public", info)
    edge = matched_run("lead_edges", info, required=False)
    inputs = [src / "shortlist.csv", poses / "pose_summary.csv", public / "model_scores.csv"]
    stability = matched_run("lead_stability_inputs", info, required=False, stage="stability_inputs",
                            public_run=public.name, public_scores_sha256=digest(inputs[2]))
    if stability:
        table = stability / "stability_inputs.csv"
        evidence = json.loads((stability / "summary.json").read_text(encoding="utf-8"))
        if digest(table) != evidence["stability_csv_sha256"]:
            raise ValueError(f"Stability sensitivity results changed since completion: {table}")
        inputs.append(table)
    frame = pd.read_csv(inputs[0])
    for table in inputs[1:]:
        if stability and table.parent == stability:
            more = pd.read_csv(table, usecols=["compound", "native_unknown_pieces", "kekule_unknown_pieces",
                                               "kekule_stability_score", "kekule_stability_reason"])
        else:
            more = pd.read_csv(table)
        if set(frame.compound) != set(more.compound):
            raise ValueError(f"Compound set differs in {table}")
        frame = frame.merge(more, on="compound", validate="one_to_one")
    # Shared PAMPA data mean the three regressors are sensitivity views, not independent replicates.
    pampa = ["tree", "nn5", "public_pampa"]
    parent = frame.set_index("compound").loc[CONTROL]
    for field in [*pampa, "public_binding", "public_stability", "smina_median", "contact_jaccard", "backbone_rmsd_A"]:
        frame["vs_parent_" + field] = frame[field] - parent[field]
    frame["pampa_gain_floor"] = frame[["vs_parent_" + c for c in pampa]].min(axis=1, skipna=False)
    pb_fields = {"pampa_gain_floor": 1, "public_binding": 1, "smina_median": -1}
    fields = {**pb_fields, "public_stability": 1}
    panel = frame.compound.ne(SECOND_CONTROL)
    eligible_poses = panel & frame.valid_seeds.eq(3)
    full = record_front(frame, eligible_poses, fields, "complete_three_objectives_and_poses", "pareto_complete_panel")
    pb = record_front(frame, eligible_poses, pb_fields, "complete_permeability_binding", "pareto_permeability_binding")
    sensitivity = None
    if stability:
        alt_fields = {**pb_fields, "kekule_stability_score": 1}
        sensitivity = record_front(frame, eligible_poses, alt_fields, "complete_kekule_sensitivity",
                                   "pareto_kekule_sensitivity")
        parent_alt = frame.loc[frame.compound.eq(CONTROL), "kekule_stability_score"].item()
        frame["vs_parent_kekule_stability"] = frame.kekule_stability_score - parent_alt
    # Report confidence and disagreements separately, without a made-up numerical affinity threshold.
    cols = ["vs_parent_public_binding", "vs_parent_smina_median"]
    reliable = frame[cols].notna().all(axis=1) & frame.valid_seeds.eq(3) & (parent.valid_seeds == 3)
    frame["binding_models_both_favour_variant"] = pd.Series(pd.NA, index=frame.index, dtype="boolean")
    frame.loc[reliable, "binding_models_both_favour_variant"] = (
        frame.loc[reliable, cols[0]].round(6).gt(0) & frame.loc[reliable, cols[1]].round(6).lt(0)
    )
    frame["all_three_predicted_gains"] = pd.Series(pd.NA, index=frame.index, dtype="boolean")
    if full["can_rank"]:
        complete = frame.complete_three_objectives_and_poses
        frame.loc[complete, "all_three_predicted_gains"] = (
            frame.loc[complete, "pampa_gain_floor"].round(6).gt(0)
            & frame.loc[complete, "vs_parent_public_stability"].round(6).gt(0)
            & frame.loc[complete, "binding_models_both_favour_variant"]
        )
    if edge:
        edges_file = edge / "edge_scores.csv"
        inputs.append(edges_file)
        # Last-step evidence is auxiliary; combining edges numerically would silently assume additivity.
        edges = pd.read_csv(edges_file)
        marginal = edges.groupby("compound").agg(
            n_one_step_edges=("pair_id", "size"), chem_only_step_min=("chem_only_delta", "min"),
            chem_only_step_max=("chem_only_delta", "max"), explicit_step_min=("explicit_edit_delta", "min"),
            explicit_step_max=("explicit_edit_delta", "max")
        ).reset_index()
        frame = frame.merge(marginal, how="left", on="compound", validate="one_to_one")
    controls = pd.read_csv(ROOT / "source/TREM2_candidates.csv", encoding="utf-8-sig")
    kds = controls.set_index("分子")["实测KD_µM"]
    frame["reference_published_KD_uM"] = frame.compound.map(kds)
    ref = frame.set_index("compound").loc[[CONTROL, SECOND_CONTROL]]
    order = {}
    for name, sign in [("public_binding", 1), ("smina_median", -1)]:
        vals = ref[name].to_numpy(dtype=float)
        if np.isfinite(vals).all():
            diff = round(sign * (vals[0] - vals[1]), 6)
            order[name] = "TREM2-12" if diff > 0 else ("TREM2-6" if diff < 0 else "tie")
        else:
            order[name] = "unknown"
    out = create_run("lead_decision")
    frame.drop(columns=["neutral_smiles", "ionic_smiles"]).to_csv(out / "decision.csv", index=False)
    count = full["pareto_designs_excluding_parent"]
    n_full = full["eligible_including_parent"]
    n_pb = pb["eligible_including_parent"]
    n_panel = int(panel.sum())
    n_gains = int(frame.all_three_predicted_gains.sum()) if full["can_rank"] else None
    status = "full" if full["can_rank"] else ("partial" if pb["can_rank"] else "review")
    finish(out, stage="decision", search=src.name, poses=poses.name, public=public.name,
           edges=edge.name if edge else None, source_sha256={p.name: digest(p) for p in inputs},
           reference_order_by_proxy=order, parent_complete=full["parent_eligible"],
           designs_with_complete_evidence=n_full, pareto_designs_excluding_parent=count, higher_is_better=fields,
           all_three_predicted_gains=n_gains, decision_status=status, panel_including_parent=n_panel,
           native_three_objectives=full, permeability_binding=pb, kekule_sensitivity=sensitivity,
           stability_run=stability.name if stability else None,
           shortlist_total=len(frame), public_endpoint_coverage={c: int(frame[c].notna().sum()) for c in
                                                                 ("public_pampa", "public_binding", "public_stability")},
           note="Each front compares the parent and eligible shortlisted variants on identical objectives. "
                "The two-property front omits stability. Kekule sensitivity is reported separately.")
    if status == "full":
        print(f"A_LEAD_DECISION_OK complete={n_full} pareto_designs={count} new_experiments=0")
    elif status == "partial":
        alt = f"{sensitivity['eligible_including_parent']}/{n_panel}" if sensitivity is not None else "not_run"
        print(f"A_LEAD_DECISION_PARTIAL full={n_full}/{n_panel} permeability_binding={n_pb}/{n_panel} "
              f"kekule_sensitivity={alt} new_experiments=0")
    else:
        raise SystemExit(f"A_LEAD_DECISION_REVIEW full={n_full}/{n_panel} permeability_binding={n_pb}/{n_panel} "
                         f"parent_complete={full['parent_eligible']}")
