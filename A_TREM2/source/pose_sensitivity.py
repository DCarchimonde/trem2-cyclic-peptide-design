"""Check rigid-body pose sensitivity in a fixed 5UD7-A region from the Fuchs study."""
import argparse, hashlib, itertools, json, re, subprocess, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from openbabel import openbabel as ob
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree
from candidates import SERIES, atom_lookup, reconstruct, set_microstate

PATCH={42:"CYS",44:"ARG",93:"GLN",98:"SER",99:"GLU",34:"ARG",86:"ASP",80:"ARG"}
SEEDS=(3407,2026,123)
def xyz(line):return np.array([float(line[i:i+8]) for i in (30,38,46)])
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def add_oxt(lines):
    last=max(int(s[22:26]) for s in lines if s.startswith("ATOM"))
    atoms={s[12:16].strip():s for s in lines if s.startswith("ATOM") and int(s[22:26])==last}
    if "OXT" in atoms:return lines
    c=xyz(atoms["C"]);a=xyz(atoms["CA"])-c;b=xyz(atoms["O"])-c
    d=a/np.linalg.norm(a)+b/np.linalg.norm(b);v=c-1.25*d/np.linalg.norm(d)
    t=atoms["O"];i=max(int(l[6:11]) for l in lines)+1
    return lines+[f"{t[:6]}{i:5d}  OXT {t[17:30]}{v[0]:8.3f}{v[1]:8.3f}{v[2]:8.3f}  1.00  0.00           O  "]

def receptor_chem(block):
    m=Chem.RWMol(Chem.MolFromPDBBlock(block,sanitize=True,proximityBonding=True))
    ix=atom_lookup(m)
    m.GetBondBetweenAtoms(ix[201,"C7"],ix[201,"O7"]).SetBondType(Chem.BondType.DOUBLE)
    m.GetAtomWithIdx(ix[21,"N"]).SetFormalCharge(1)
    for a in m.GetAtoms():
        r=a.GetPDBResidueInfo();n=r.GetName().strip();res=r.GetResidueName()
        if res=="LYS" and n=="NZ":a.SetFormalCharge(1)
        if res=="ARG" and n in ("NH1","NH2") and a.GetBonds()[0].GetBondType()==Chem.BondType.DOUBLE:a.SetFormalCharge(1)
        if ((res in ("ASP","GLU") and n in ("OD1","OD2","OE1","OE2")) or n=="OXT") and a.GetBonds()[0].GetBondType()==Chem.BondType.SINGLE:a.SetFormalCharge(-1)
    Chem.SanitizeMol(m)
    assert m.GetBondBetweenAtoms(ix[79,"ND2"],ix[201,"C1"]) is not None
    assert m.GetBondBetweenAtoms(ix[36,"SG"],ix[110,"SG"]) is not None
    return Chem.AddHs(m,addCoords=True)

def pdbqt(m):
    conv=ob.OBConversion()
    conv.SetInAndOutFormats("sdf","pdbqt")
    conv.AddOption("r",conv.OUTOPTIONS);conv.AddOption("p",conv.OUTOPTIONS)
    mol=ob.OBMol()
    assert conv.ReadString(mol,Chem.MolToMolBlock(m))
    cm=ob.OBChargeModel.FindType("gasteiger")
    assert cm.ComputeCharges(mol)
    return [l for l in conv.WriteString(mol).splitlines() if l.startswith(("ATOM","HETATM"))]

def prepare_receptor(path,out):
    lines=path.read_text().splitlines()
    rec=add_oxt([s for s in lines if s.startswith(("ATOM","HETATM")) and s[21]=="A" and s[16] in " A" and (s.startswith("ATOM") or s[17:20]=="NAG") and s[76:78].strip() not in ("H","D")])
    aa={int(s[22:26]):s for s in rec if s[12:16].strip()=="CA"}
    assert [i for i in range(-50,80) if all(n+i in aa and aa[n+i][17:20]==res for n,res in PATCH.items())]==[18]
    center=np.stack([xyz(aa[n+18]) for n in PATCH]).mean(0)
    vec=center-np.stack([xyz(s) for s in aa.values()]).mean(0)
    center+=5*vec/np.linalg.norm(vec)
    block="\n".join(rec)+"\nEND\n"
    (out/"receptor_input.pdb").write_text(block)
    q=pdbqt(receptor_chem(block));(out/"receptor.pdbqt").write_text("\n".join(q)+"\n")
    pd.DataFrame([(n,res,"A",n+18) for n,res in PATCH.items()],columns=["Fuchs_resno","resname","chain","5UD7_auth_seq_id"]).to_csv(out/"receptor_residue_map.csv",index=False)
    return {"center":center.tolist(),"box":[35.,32.,43.],"receptor_input_sha256":digest(path),"prepared_receptor_sha256":digest(out/"receptor.pdbqt")}

def run_task(params):
    name,par,site,seed,out,config,exe,exhaust=params
    run=out/f"{name}_s{seed}";run.mkdir(exist_ok=True,parents=True)
    t=time.monotonic()
    m=Chem.AddHs(set_microstate(par,reconstruct(par,site)))
    p=AllChem.ETKDGv3();p.randomSeed=seed;p.useRandomCoords=True;p.maxIterations=80;p.timeout=45;p.numThreads=1
    assert AllChem.EmbedMolecule(m,p)==0
    props=AllChem.MMFFGetMoleculeProperties(m,mmffVariant="MMFF94s")
    ff=AllChem.MMFFGetMoleculeForceField(m,props)
    status=ff.Minimize(maxIts=800)
    if status:status=ff.Minimize(maxIts=1200)
    q=m.GetConformer().GetPositions()
    m.SetProp("_Name",name);w=Chem.SDWriter(str(run/"ionized_conformer.sdf"));w.write(m);w.close()
    records=pdbqt(m)
    atoms=[s for s in records if s.split()[-1] not in ("H","HD","HS")]
    heavy=m.GetNumHeavyAtoms()
    delta,idx=cKDTree(q[:heavy]).query(np.stack([xyz(s) for s in atoms]))
    assert len(atoms)==heavy and max(delta)<.002 and len(set(idx))==heavy
    ids={int(l[6:11]):int(k) for l,k in zip(atoms,idx)}
    ligand=run/"ligand_input.pdbqt"
    ligand.write_text("ROOT\n"+"\n".join(records)+"\nENDROOT\nTORSDOF 0\n")
    pose=run/"pose.pdbqt"
    cmd=[str(exe),"--receptor",str(out/"receptor.pdbqt"),"--ligand",str(ligand),"--cpu","1","--seed",str(seed),"--exhaustiveness",str(exhaust),"--num_modes","1","--out",str(pose)]
    for d,c,s in zip('xyz',config['center'],config['box']):cmd.extend([f'--center_{d}',str(c),f'--size_{d}',str(s)])
    with (run/"smina.log").open("w") as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    s=pose.read_text();score=float(re.search(r"^REMARK minimizedAffinity\s+(-?\d+(?:\.\d+)?)",s,re.M)[1])
    coords={ids[int(l[6:11])]:xyz(l) for l in s.splitlines() if l.startswith(("ATOM","HETATM")) and int(l[6:11]) in ids}
    assert set(coords)==set(range(heavy))
    points=np.stack([coords[i] for i in range(heavy)])
    receptor=[l for l in (out/"receptor_input.pdb").read_text().splitlines() if l.startswith(("ATOM","HETATM"))]
    rpos=np.stack([xyz(l) for l in receptor]);tree=cKDTree(rpos)
    pairs=[];contacts=set()
    for li,near in enumerate(tree.query_ball_point(points,4.5)):
        a=m.GetAtomWithIdx(li).GetPDBResidueInfo()
        for j in near:
            l=receptor[j];rid=int(l[22:26]);contacts.add(rid)
            pairs.append((a.GetResidueNumber(),a.GetName().strip(),li+1,rid,l[17:20],l[12:16].strip(),float(np.linalg.norm(points[li]-rpos[j]))))
    pd.DataFrame(pairs,columns=["ligand_residue","ligand_atom","atom_map","receptor_residue","receptor_resname","receptor_atom","angstrom"]).to_csv(run/"heavy_contacts.csv",index=False,float_format="%.3f")
    ix=atom_lookup(m)
    backbone=[ix[i,key] for i in range(1,12) for key in ("N","CA","C")]
    info=dict(compound=name,seed=seed,mmff_min_status=status,vina_score=score,receptor_residues_within_4p5A=sorted(contacts),
              T12_patch_residues_contacted=sorted({60,62,111,116,117}&contacts),editN_nearest_receptor_A=round(float(tree.query(points[ix[site,"N"]])[0]),3) if site else None,
              backbone_fixed_frame_xyz=points[backbone].tolist(),elapsed_seconds=round(time.monotonic()-t,3))
    (run/"pose_result.json").write_text(json.dumps(info,indent=2)+"\n");return info

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--upstream",type=Path,required=True)
    ap.add_argument("--output",type=Path,default=Path("poses"))
    ap.add_argument("--smina",type=Path,required=True)
    ap.add_argument("--exhaustiveness",type=int,default=2)
    ap.add_argument("--workers",type=int,default=2)
    a=ap.parse_args();o=a.output;o.mkdir(exist_ok=True,parents=True)
    assert digest(a.smina)=="51ddc911695df49db5ff52d0826a580171bf9a6ebd30547f92d2f844f59ad739"
    config=prepare_receptor(a.upstream/"data/targets/5UD7.pdb",o)
    tasks=[(n,par,site,seed,o,config,a.smina.resolve(),a.exhaustiveness) for n,par,site in SERIES for seed in SEEDS]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:runs=list(pool.map(run_task,tasks))
    rows=[]
    for name,_,_ in SERIES:
        rs=[r for r in runs if r["compound"]==name];rms=[];jac=[]
        for u,v in itertools.combinations(rs,2):
            d=np.array(u["backbone_fixed_frame_xyz"])-v["backbone_fixed_frame_xyz"]
            rms.append(np.sqrt(np.mean((d*d).sum(1))))
            s,t=map(set,(u['receptor_residues_within_4p5A'],v['receptor_residues_within_4p5A']))
            jac.append(len(s&t)/len(s|t))
        rows.append((name,len(SEEDS),len(rs),np.median(rms),np.median(jac),min(r['vina_score'] for r in rs),max(r['vina_score'] for r in rs),"/".join(str(len(r['T12_patch_residues_contacted'])) for r in rs)))
    r=pd.DataFrame(rows,columns=["compound","attempts","valid","median_fixed_frame_backbone_RMSD_A","median_receptor_contact_Jaccard","vina_score_min","vina_score_max","T12_patch_contact_counts"])
    r.to_csv(o/"pose_summary.csv",index=False)
    config.update(seeds=SEEDS,smina_binary_sha256=digest(a.smina),exhaustiveness=a.exhaustiveness,attempts=len(tasks),valid=len(runs),failures=[])
    (o/"protocol.json").write_text(json.dumps(config,indent=2)+"\n");print(r.to_string(index=False))
if __name__=="__main__":main()
