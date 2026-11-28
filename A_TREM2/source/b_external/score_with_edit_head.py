"""Apply a B fit to the three private ionised TREM2-12 edits."""
import argparse, ast, sys
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from rdkit import Chem,DataStructs
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from candidates import CONTROL, atom_lookup, reconstruct, set_microstate

def ion_site(modification,site):
    m=set_microstate(CONTROL,reconstruct(CONTROL,modification))
    i=atom_lookup(m)[site,"N"]
    sm=Chem.MolToSmiles(m,canonical=True,isomericSmiles=True)
    return sm,ast.literal_eval(m.GetProp("_smilesAtomOutputOrder")).index(i)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("method","weights","cache","candidates","out"):ap.add_argument("--"+n,required=True,type=Path)
    a=ap.parse_args();sys.path.insert(0,str(a.method.resolve()/"scripts"))
    from fit_edits import normalize_prediction_pairs,molecule_bank,eligible,make_x,make_head,scaling,HEADS
    from encoder_graph import MORGAN
    cs=pd.read_csv(a.candidates);parent=cs.loc[cs.compound.eq(CONTROL)].iloc[0]
    edges=[]
    for row in cs[cs.edit_1based.notna()].itertuples():
        site=int(row.edit_1based);ps,pi=ion_site(0,site);vs,vi=ion_site(site,site)
        assert ps==parent.sensitivity_smiles and vs==row.sensitivity_smiles
        edges.append(dict(pair_id=row.compound,group_id=CONTROL,parent_smiles=ps,variant_smiles=vs,parent_n_idx=pi,variant_n_idx=vi))
    edges=normalize_prediction_pairs(pd.DataFrame(edges))
    bank=molecule_bank(edges,a.weights,a.cache,1)
    valid,excluded=eligible(edges,bank)
    assert len(valid)==len(edges),excluded
    train=pd.read_csv(a.method/"results/pairs/edits.csv")
    common=set(pd.read_csv(a.method/"results/model/common_support.csv").pair_id)
    train=train[train.split.eq("train")&train.pair_id.isin(common)]
    ref=sorted(set(train.parent_smiles)|set(train.variant_smiles))
    fps=[MORGAN.GetFingerprint(Chem.MolFromSmiles(s)) for s in ref]
    for head in HEADS:
        state=torch.load(a.method/"results/model/fitted"/(head+".pt"),map_location="cpu",weights_only=True)
        net=make_head(state["weight_dims"]);net.load_state_dict(state["state"]);net.eval()
        with torch.inference_mode():valid[head+"_predicted_delta"]=net(scaling(make_x(valid,bank,head),{k:v.numpy() for k,v in state["scale"].items()})).numpy()
    for key in ("parent_smiles","variant_smiles"):
        valid[key.replace("_smiles","_max_train_tanimoto")]=[max(DataStructs.BulkTanimotoSimilarity(MORGAN.GetFingerprint(Chem.MolFromSmiles(s)),fps)) for s in valid[key]]
    valid["measured_candidate_pampa_delta"]=np.nan
    valid.to_csv(a.out,index=False)
if __name__=="__main__":main()
