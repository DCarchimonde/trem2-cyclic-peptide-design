"""Build verified Fuchs structures and compare their passive-permeability predictions."""
import argparse, hashlib, importlib.util, json
from pathlib import Path
import joblib
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Lipinski, rdDepictor, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

CONTROL="TREM2-12"
SERIES=[(CONTROL,CONTROL,0),("T12-NMe-Ala5",CONTROL,5),("T12-NMe-Asn7",CONTROL,7),("T12-NMe-Abu10",CONTROL,10),("TREM2-6","TREM2-6",0)]
RES={CONTROL:"Cys Arg Lys Trp Ala Gln Asn Thr Glu Abu Cys".split(),"TREM2-6":"Cys Arg Pro Ala Ile Ala His Ile Arg Thr Cys".split()}
RING_SS=Chem.MolFromSmarts("[#6]-[S;X2;R]-[S;X2;R]-[#6]")

def atom_lookup(mol):
    return {(r.GetResidueNumber(),r.GetName().strip()):a.GetIdx() for a in mol.GetAtoms() if (r:=a.GetPDBResidueInfo()) is not None}

def append_atom(mol,idx,pos,name,res):
    a=Chem.Atom(6)
    r=Chem.AtomPDBResidueInfo()
    r.SetName(f"{name:>4}")
    r.SetResidueNumber(pos)
    r.SetResidueName(res.upper())
    a.SetMonomerInfo(r)
    mol.AddBond(idx,mol.AddAtom(a),Chem.BondType.SINGLE)

def reconstruct(parent,site):
    seq="CRKWAQNTEAC" if parent==CONTROL else "CRPAIAHIRTC"
    m=Chem.RWMol(Chem.MolFromSequence(seq,flavor=0))
    ix=atom_lookup(m)
    tail=m.GetAtomWithIdx(ix[11,"OXT"])
    tail.SetAtomicNum(7)
    tail.GetPDBResidueInfo().SetName(" NT ")
    m.AddBond(ix[1,"SG"],ix[11,"SG"],Chem.BondType.SINGLE)
    if parent==CONTROL:
        for a in m.GetAtoms():
            if a.GetPDBResidueInfo().GetResidueNumber()==10:a.GetPDBResidueInfo().SetResidueName("ABU")
        append_atom(m,ix[10,"CB"],10,"CG","ABU")
    Chem.SanitizeMol(m)
    if site:
        n=m.GetAtomWithIdx(ix[site,"N"])
        assert n.GetDegree()==2 and n.GetTotalNumHs()==1
        append_atom(m,n.GetIdx(),site,"CME",RES[parent][site-1])
        Chem.SanitizeMol(m)
    Chem.AssignStereochemistry(m,cleanIt=True,force=True)
    chiral=dict(Chem.FindMolChiralCenters(m,includeUnassigned=True,useLegacyImplementation=False))
    expected={ix[i,"CA"]:("R" if i in (1,11) else "S") for i in range(1,12)}
    if parent==CONTROL:expected[ix[8,"CB"]]="R"
    else:expected.update({ix[5,"CB"]:"S",ix[8,"CB"]:"S",ix[10,"CB"]:"R"})
    assert chiral==expected and len(m.GetSubstructMatches(RING_SS))==1
    assert tail.GetTotalNumHs()==2 and m.GetAtomWithIdx(ix[1,"N"]).GetTotalNumHs()==2
    return Chem.Mol(m)

def set_microstate(parent,neutral):
    m=Chem.Mol(neutral)
    ix=atom_lookup(m)
    m.GetAtomWithIdx(ix[1,"N"]).SetFormalCharge(1)
    for i,res in enumerate(RES[parent],1):
        if res=="Arg":
            g=[m.GetAtomWithIdx(ix[i,k]) for k in ("NH1","NH2")]
            next(a for a in g if a.GetBonds()[0].GetBondType()==Chem.BondType.DOUBLE).SetFormalCharge(1)
        if res=="Lys":m.GetAtomWithIdx(ix[i,"NZ"]).SetFormalCharge(1)
        if res=="Glu":
            g=[m.GetAtomWithIdx(ix[i,k]) for k in ("OE1","OE2")]
            next(a for a in g if a.GetBonds()[0].GetBondType()==Chem.BondType.SINGLE).SetFormalCharge(-1)
    Chem.SanitizeMol(m)
    assert Chem.GetFormalCharge(m)==(2 if parent==CONTROL else 3)
    return m

def draw(m,site,path):
    v=Chem.Mol(m)
    ix=atom_lookup(v)
    rdDepictor.Compute2DCoords(v)
    atoms=[ix[1,"SG"],ix[11,"SG"]]
    bonds=[v.GetBondBetweenAtoms(*atoms).GetIdx()]
    gold=(0.96,0.78,0.26)
    color={i:gold for i in atoms}
    bc={bonds[0]:gold}
    if site:
        n,me=ix[site,"N"],ix[site,"CME"]
        v.GetAtomWithIdx(n).SetProp("atomNote",f"N{site}")
        b=v.GetBondBetweenAtoms(n,me).GetIdx()
        atoms.extend([n,me]); bonds.append(b)
        color.update({n:(0.35,0.78,0.72),me:(0.35,0.78,0.72)});bc[b]=color[n]
    drawer=rdMolDraw2D.MolDraw2DCairo(1200,840)
    drawer.drawOptions().highlightRadius=.4
    drawer.DrawMolecule(v,highlightAtoms=atoms,highlightBonds=bonds,highlightAtomColors=color,highlightBondColors=bc)
    drawer.FinishDrawing()
    drawer.WriteDrawingText(str(path))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--upstream",type=Path,required=True)
    ap.add_argument("--output",type=Path,default=Path("results"))
    args=ap.parse_args()
    root,out=args.upstream,args.output
    out.mkdir(exist_ok=True,parents=True)
    hashes={"outputs/baseline/baseline.joblib":"fdf06238cd4ba7e27589fadb81601e4dcaa45e262fc34f1a20b839d9d410a9e8","outputs/baseline/split_assignments.csv":"60a22e93b8be202cffbb4df5f3b5b0907c7785174d13bc63f2b71f8f6341cb9d","scripts/run_baseline.py":"0f60ce809138b6c334cd829132b94957e1a5f576bacf29bca04fae69e4720de7"}
    for rel,val in hashes.items():assert hashlib.sha256((root/rel).read_bytes()).hexdigest()==val
    spec=importlib.util.spec_from_file_location("v010",root/"scripts/run_baseline.py")
    f=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(f)
    model=joblib.load(root/"outputs/baseline/baseline.joblib")
    fp=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
    def score(s):return float(model.predict(f.molecular_features(s,fp)[1][None,:])[0])
    probe=pd.read_csv(root/"outputs/baseline/predictions.csv").iloc[:8]
    maxerr=max(abs(score(r.smiles)-r.prediction) for r in probe.itertuples())
    assert maxerr<1e-7
    train=pd.read_csv(root/"outputs/baseline/split_assignments.csv").query("split=='train'").copy()
    mols=[Chem.MolFromSmiles(s) for s in train.canonical_smiles]
    fps=[fp.GetFingerprint(m) for m in mols]
    rows,nnrows,labels=[],[],[]
    writer=Chem.SDWriter(str(out/"structures.sdf"))
    for name,par,site in SERIES:
        m=reconstruct(par,site)
        ix=atom_lookup(m)
        sm=Chem.MolToSmiles(m);ion=Chem.MolToSmiles(set_microstate(par,m))
        if site:
            undo=Chem.RWMol(m);undo.RemoveAtom(ix[site,"CME"]);Chem.SanitizeMol(undo)
            assert Chem.MolToSmiles(undo)==Chem.MolToSmiles(reconstruct(par,0))
        m2=Chem.Mol(m)
        for a in m2.GetAtoms():
            i=a.GetIdx();r=a.GetPDBResidueInfo();a.SetAtomMapNum(i+1)
            labels.append([name,i+1,r.GetResidueNumber(),r.GetResidueName(),r.GetName().strip(),a.GetSymbol()])
        mapped=Chem.MolToSmiles(m2)
        rdDepictor.Compute2DCoords(m2);m2.SetProp("_Name",name);writer.write(m2)
        draw(m,site,out/(name+".png"))
        nn=train.assign(sim=DataStructs.BulkTanimotoSimilarity(fp.GetFingerprint(m),fps)).sort_values(["sim","record_id"],ascending=[False,True],kind="stable").drop_duplicates("canonical_smiles").head(5)
        for j,r in enumerate(nn.itertuples(),1):
            nnrows.append([name,j,r.molecule_id,r.source,r.target,r.sim,r.monomer_length,r.sequence,r.canonical_smiles])
        rows.append(dict(compound=name,parent=par,edit_1based=site or None,edit_N_atom_map=ix[site,"N"]+1 if site else None,new_methyl_map=ix[site,"CME"]+1 if site else None,
                         neutral_atom_mapped_smiles=mapped,neutral_smiles=sm,sensitivity_smiles=ion,S1_atom_map=ix[1,"SG"]+1,S11_atom_map=ix[11,"SG"]+1,
                         neutral_HBD=Lipinski.NumHDonors(m),neutral_TPSA=rdMolDescriptors.CalcTPSA(m),exact_M_Da=Descriptors.ExactMolWt(m),formula=rdMolDescriptors.CalcMolFormula(m),
                         ET_neutral_PAMPA_log10_cm_s=score(sm),ET_ionic_PAMPA_log10_cm_s=score(ion),all_nn5_PAMPA_log10_cm_s=float(np.average(nn.target,weights=nn.sim)),all_max_train_tanimoto=nn.sim.iloc[0]))
    writer.close()
    q=pd.DataFrame(rows);q.to_csv(out/"chemical_predictions.csv",index=False)
    pd.DataFrame(nnrows,columns=["compound","rank","molecule_id","source","target_PAMPA","tanimoto","monomer_length","sequence","smiles"]).to_csv(out/"nearest_measured.csv",index=False)
    pd.DataFrame(labels,columns=["compound","atom_map","residue_1based","residue","atom_name","element"]).to_csv(out/"residue_atom_map.csv",index=False)
    for m,row in zip(Chem.SDMolSupplier(str(out/"structures.sdf")),q.itertuples()):
        for a in m.GetAtoms():a.SetAtomMapNum(0)
        assert Chem.MolToSmiles(m)==row.neutral_smiles
    check=dict(inputs_sha256=hashes,test_prediction_maxdiff=maxerr,train_records=len(train),train_ring_disulfide=sum(m.HasSubstructMatch(RING_SS) for m in mols),train_nonzero_charge=sum(Chem.GetFormalCharge(m)!=0 for m in mols))
    (out/"checks.json").write_text(json.dumps(check,indent=2)+"\n")
    print(q[["compound","ET_neutral_PAMPA_log10_cm_s","all_nn5_PAMPA_log10_cm_s"]].to_string(index=False))

if __name__=="__main__":main()
