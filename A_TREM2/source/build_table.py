"""Refresh numerical columns in the Chinese candidate decision table from actual result files."""
import argparse
from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--root",type=Path,default=Path(__file__).resolve().parent)
a=p.parse_args()
root=a.root
q=pd.read_csv(root/"TREM2_candidates.csv").set_index("分子")
chem=pd.read_csv(root/"results/chemical_predictions.csv").set_index("compound").loc[q.index]
q["预测绝对PAMPA_树"]=chem.ET_neutral_PAMPA_log10_cm_s
q["预测绝对PAMPA_树_离子敏感性形式"]=chem.ET_ionic_PAMPA_log10_cm_s
q["预测Δ_树"]=(chem.ET_neutral_PAMPA_log10_cm_s-chem.at["TREM2-12","ET_neutral_PAMPA_log10_cm_s"]).where(chem.parent.eq("TREM2-12"))
q["预测Δ_五近邻"]=(chem.all_nn5_PAMPA_log10_cm_s-chem.at["TREM2-12","all_nn5_PAMPA_log10_cm_s"]).where(chem.parent.eq("TREM2-12"))
q["最近历史训练Tanimoto"]=chem.all_max_train_tanimoto
q["中性形式_供体数"]=chem.neutral_HBD
q["中性形式_TPSA_平方埃"]=chem.neutral_TPSA
q["中性形式_单同位素质量_Da"]=chem.exact_M_Da
q["中性形式_平均分子量_Da"]=chem.neutral_smiles.map(lambda s: Descriptors.MolWt(Chem.MolFromSmiles(s)))
q["残基数"]=11
q["闭环"]="Cys1–Cys11 侧链 S–S"
q["非天然侧链"]=q.index.map(lambda name: "无" if name=="TREM2-6" else "L-Abu10")
q["新增主链N甲基_数"]=chem.edit_1based.notna().astype(int)
q["与公开母体关系"]=q.index.map(lambda name: "Fuchs 公开文献对照" if name in ("TREM2-12","TREM2-6") else "Fuchs TREM2-12 单点衍生物，本项目拟验证")
q["专项适格状态"]=q.index.map(lambda name: "文献对照，能否申报公开分子待核实" if name in ("TREM2-12","TREM2-6") else "内部候选，靶点、化学空间、原创性及公开母体衍生政策待核实")
q["专项依据"]="用户指定阿尔茨海默病口服环肽赛事，官网报名页细目见 competition_rules.md"
q["实测口服生物利用度_F"]=""
q["实测脑暴露_Kp_uu"]=""
for col,src in [("人血浆1h剩余百分比",{"TREM2-12":79.5,"TREM2-6":74.6}),("模拟肠液pH6.5半衰期_h",{"TREM2-12":5.92,"TREM2-6":4.9})]:
    q[col]=q.index.map(src)
posefile=root/"poses/pose_summary.csv"
if not posefile.is_file():posefile=root/"results/pose_summary.csv"
ss=pd.read_csv(posefile).set_index("compound")
q["计算_刚体独立起点完成数"]=q.index.map(ss.valid)
q["计算_主链RMSD中位数_埃"]=q.index.map(ss.median_fixed_frame_backbone_RMSD_A)
q["计算_受体接触相似度Jaccard"]=q.index.map(ss.median_receptor_contact_Jaccard)
bf=root/"b_external/b_head_predictions.csv"
if bf.exists():
    b=pd.read_csv(bf).set_index("pair_id")
    for dc,sc in [("预测Δ_B普通融合","plain_fusion_predicted_delta"),("预测Δ_B显式","explicit_edit_predicted_delta")]:
        q[dc]=q.index.map(b[sc])
q.to_csv(root/"TREM2_candidates.csv",encoding="utf-8-sig",float_format="%.8g")
assert q["实测KD_µM"].notna().sum()==2 and q["预测Δ_B显式"].notna().sum()==3
