"""Check shortlisted docking trends on fresh starting conformers, with the A_07 protocol."""
import json

import numpy as np
import pandas as pd

from leadopt.chemistry import CONTROL, SECOND_CONTROL
from leadopt.docking import PINNED, protocol_inputs, run_starts, summarize
from leadopt.files import ROOT, create_run, digest, finish, search_run


PANEL = (CONTROL, SECOND_CONTROL, "T12-NMe-Abu10", "native_287", "LNva10_204")
SEEDS = (4101, 4153, 4229, 4297, 4357, 4421, 4493, 4567, 4637)


def previous_run(search, shortlist_hash):
    for folder in sorted((ROOT / "runs").glob("lead_decision_*"), reverse=True):
        marker = folder / "summary.json"
        if not marker.is_file():
            continue
        decision = json.loads(marker.read_text(encoding="utf-8"))
        source = decision.get("source_sha256", {})
        if (decision.get("stage") != "decision" or decision.get("search") != search or source.get("shortlist.csv") != shortlist_hash
                or decision.get("decision_status") not in ("partial", "full")):
            continue
        old = ROOT / "runs" / decision["poses"]
        if digest(old / "pose_summary.csv") != source["pose_summary.csv"]:
            raise ValueError("The original pose table no longer matches the A_09 inputs.")
        meta = json.loads((old / "summary.json").read_text(encoding="utf-8"))
        if (meta["stage"] != "poses" or meta["search"] != search or meta["shortlist_sha256"] != shortlist_hash
                or meta["archived_protocol_sha256"] != PINNED["protocol.json"]
                or set(meta["seeds"]).intersection(SEEDS)):
            raise ValueError("The A_07 protocol, shortlist or original seed set does not match.")
        return folder, old, meta
    raise SystemExit("Use the updated A_09 decision for this shortlist before running A_10.")


def parent_comparisons(attempts):
    parent = {a["seed"]: a for a in attempts if a["compound"] == CONTROL}
    rows = []
    for trial in attempts:
        ref = parent[trial["seed"]]
        matched = trial["success"] and ref["success"]
        row = dict(compound=trial["compound"], seed=trial["seed"], candidate_valid=trial["success"],
                   parent_valid=ref["success"], paired=matched, score_difference=np.nan,
                   contact_jaccard_to_parent=np.nan)
        if matched:
            row["score_difference"] = trial["smina_score"] - ref["smina_score"]
            a, b = set(trial["contacts"]), set(ref["contacts"])
            row["contact_jaccard_to_parent"] = len(a & b) / len(a | b)
        rows.append(row)
    return pd.DataFrame(rows)


def main(search):
    src, info = search_run(search)
    decision, old, old_meta = previous_run(src.name, info["shortlist_sha256"])
    shortlist = pd.read_csv(src / "shortlist.csv").set_index("compound", verify_integrity=True)
    frame = shortlist.loc[list(PANEL)].reset_index()
    baseline = pd.read_csv(old / "pose_summary.csv").set_index("compound", verify_integrity=True).loc[list(PANEL)]
    exe, config = protocol_inputs()
    if old_meta["smina_sha256"] != config["smina_binary_sha256"]:
        raise ValueError("The A_07 and current smina executables differ.")
    out = create_run("lead_pose_repeat")
    attempts = run_starts(frame, SEEDS, out, exe, config)
    pairs = parent_comparisons(attempts)
    pairs.to_csv(out / "seed_pairs.csv", index=False)
    summary = summarize(attempts).set_index("compound").add_prefix("fresh_")
    summary = summary.join(baseline[["valid_seeds", "smina_median", "backbone_rmsd_A", "contact_jaccard"]]
                           .add_prefix("original_"), validate="one_to_one")
    paired = pairs.loc[pairs.paired].groupby("compound")
    summary["paired_seeds"] = paired.size().reindex(summary.index, fill_value=0)
    summary["paired_score_delta_median"] = paired.score_difference.median()
    summary["paired_contact_jaccard_to_parent_median"] = paired.contact_jaccard_to_parent.median()
    summary["lower_score_than_parent"] = paired.score_difference.agg(lambda d: int(d.lt(0).sum()))
    summary.loc[CONTROL, ["paired_score_delta_median", "lower_score_than_parent",
                          "paired_contact_jaccard_to_parent_median"]] = np.nan
    summary.to_csv(out / "pose_review.csv")
    complete = int(summary.fresh_valid_seeds.eq(len(SEEDS)).sum())
    valid = int(summary.fresh_valid_seeds.sum())
    status = "OK" if complete == len(PANEL) else "PARTIAL"
    if not summary.loc[list(PANEL[2:]), "paired_seeds"].gt(0).any():
        status = "REVIEW"
    finish(out, stage="pose_repeat", search=src.name, shortlist_sha256=info["shortlist_sha256"],
           decision=decision.name, original_poses=old.name, original_pose_summary_sha256=digest(old / "pose_summary.csv"),
           archived_protocol_sha256=PINNED["protocol.json"], smina_sha256=config["smina_binary_sha256"],
           compounds=list(PANEL), original_seeds=old_meta["seeds"], fresh_seeds=list(SEEDS),
           attempted=len(attempts), valid=valid, complete=complete, status=status,
           failures=[a for a in attempts if not a["success"]])
    marker = f"A_POSE_REPEAT_{status} valid={valid}/{len(attempts)} complete={complete}/{len(PANEL)}"
    if status == "REVIEW":
        raise SystemExit(marker)
    print(marker)
