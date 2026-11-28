# TREM2 环肽首轮私有候选

建议同批验证 **TREM2-12、NMe-Ala5 和 NMe-Abu10**。B 普通融合将 Abu10 排在首位，显式编辑模型与局部近邻偏好 Ala5。这一组能在相同实验条件下区分两种首选。Asn7 备用，TREM2-6 为独立文献参照。新候选数为 3，新实测数为 0。

## 位点与证据

| 候选 | 从母体改动的完整位置 | 通透性假设 | 结合或稳定性代价 |
|---|---|---|---|
| NMe-Ala5 | Trp4–Ala5 肽键的 Ala5 主链 NH 被 N–CH₃ 取代 | Ala 侧链小，移除暴露的供体可能降低去溶剂化代价 | 可能破坏一条主链氢键并改变邻近 Trp4 的朝向 |
| NMe-Asn7 | Gln6–Asn7 肽键的 Asn7 主链 NH 甲基化，侧链 CONH₂ 保留 | 在极性局部环境中屏蔽一个主链供体，检验环境依赖性 | Gln6–Asn7–Thr8 的局部氢键或环构象可能变化 |
| NMe-Abu10 | Glu9–Abu10 肽键的 Abu10 主链 NH 甲基化，L-Abu 乙基侧链保留 | 检验靠近闭环 Cys11 的中性烷基位置 | 酰胺几何变化可能改变闭环区域、二硫键暴露和受体接触 |

这三个单点改造质量均增加 14.01565 Da。RDKit 中性结构的氢键供体数从 21 降为 20，TPSA 从 607.53 降为 598.74 Å²。可区分位点的依据来自位置和局部环境。三者实际结合及通透性留空。建议测双向 Caco-2 Papp 和 Monolith X 光谱位移 KD，并与同批母体比较。若能增加一种读出，同批 PAMPA 有助于与 B 训练目标连接。血浆 1 h 剩余量可作为稳定性参照。[其他环肽的位点依赖研究](https://doi.org/10.1038/nchembio.664)

## 母体结构和原始实验

- TREM2-12 为 Cys–Arg–Lys–Trp–Ala–Gln–Asn–Thr–Glu–Abu–Cys。Abu10 为 (S)-2-氨基丁酸，替代噬菌体序列的内部 Cys。TREM2-6 为 Cys–Arg–Pro–Ala–Ile–Ala–His–Ile–Arg–Thr–Cys。两者均为游离 N 端和 C 端酰胺，Cys1-Sγ 与 Cys11-Sγ 通过单键闭环。按正式 SI S5 的楔线，Cys 两端 α 碳均为 R，其余 α 碳均为 S，Thr 的 β 碳为 R，TREM2-6 的两处 Ile β 碳为 S。表 S1、图 S4、图 S5 经核对；正式 SI 1152969 字节，MD5 与 ACS Figshare 公示相同，39f16d0fc9f125e2ef5fd763cfa1f882。[正式 SI](https://doi.org/10.1021/acschemneuro.6c00304.s001)
- Fuchs 公开预印本表 1、表 2：TREM2-12 与 -6 的 KD 分别为 10.2±1.24、16.4±4.89 µM（SEM，n=3）。结合实验使用 RED-maleimide 标记 TREM2，10 mM HEPES / 150 mM NaCl，pH 7.4，混合后 40 nM 蛋白，肽最高 100 µM，16 点，室温避光 30 min。Monolith X 光谱位移为 670/650 nm。双向 Caco-2 的 A→B 为 0.68 / 0.92，B→A 为 1.72 / 1.88（×10⁻⁶ cm/s）。人血浆 1 h 剩余 79.5% / 74.6%。模拟肠液 pH 6.5 半衰期 5.92 / 4.90 h，模拟胃液 pH 1.6 为 0.89 / 0.78 h。大鼠肝微粒体半衰期 3.14 / 2.35 h。细胞浓度、孵育时间、重复数和下限未从两肽的试验表核定。正式期刊摘要及 SI 已核实，表内数值取自作者预印本，期刊付费正文数表仍待交叉核对。[作者全文](https://www.biorxiv.org/content/10.64898/2026.04.22.720287v1.full.pdf) · [正式期刊版](https://doi.org/10.1021/acschemneuro.6c00304)
- Cho 等用 CycleRFdiffusion 设计 TP4。A 包中的文献结合母体和细胞通透性读数都来自 Fuchs。[Cho 原文](https://doi.org/10.1016/j.bmcl.2025.130512)

## 预测与应用范围

| 分子 | 原树模型 PAMPA | 原模型相对母体 Δ | 五近邻相对母体 Δ | B 普通融合 Δ | B 显式编辑 Δ |
|---|---:|---:|---:|---:|---:|
| TREM2-12 | −5.438964 | 0 | 0 | | |
| NMe-Ala5 | −5.445422 | −0.00646 | +0.26453 | +0.11804 | −0.20069 |
| NMe-Asn7 | −5.430514 | +0.00845 | +0.00010 | −0.05005 | −0.23459 |
| NMe-Abu10 | −5.430514 | +0.00845 | +0.00012 | +0.45969 | −0.24813 |
| TREM2-6 | −5.784383 | | | | |

树模型与带手性 Morgan 五近邻使用中性图，P 的单位 cm/s。B 使用净形式电荷 +2 的敏感性结构，所有 Δ 对应该肽与同一形式母体的 PAMPA 差。历史训练集 5,828 条记录中无环内 S–S 或净形式电荷非零的编码，B 训练折 2,907 个不同分子中也无环内 S–S 或净电荷 +2 结构。TREM2-12 的历史最近邻为 CycPeptMPDB:7448，来自 2022_Tamura，PAMPA −6.82、Morgan Tanimoto 0.444，属于六单体。Ala5 五近邻的增益主要伴随第五个近邻改变（García-Pindado 2018 记录 2278）。本批属于训练域外。树模型的来源留出 MAE 为 0.8815，三候选最大分差仅 0.0149。

15/15 次独立的 5UD7-A 刚体搜索均得到姿势。固定受体坐标系下，各自三个初始构象的主链 RMSD 中位数为母体 6.13 Å、Ala5 11.30 Å、Asn7 9.92 Å、Abu10 6.81 Å、TREM2-6 9.62 Å。Abu10 编辑氮距受体重原子最短距离随起点从 3.62 变至 10.50 Å。结合是否保留需要同批复测。Fuchs 图 6 预测受体编号与 5UD7 A 对应关系为加 18（Cys42→Cys60、Arg44→Arg62、Gln93→Gln111、Ser98→Ser116、Glu99→Glu117）。

## 赛事与候选适格性

用户指定的比赛为 **2026阿尔茨海默病口服环肽药物 AI设计挑战赛**。用户给出的链接目前显示 NOGIN 通用报名页。该页要求团队或企业填写负责人资料，技术方案使用一个不超过 50 MB 的 PDF、PPT 或 PPTX 文件。专项的当前阶段、期限、候选数、结构格式、实验与评分细则仍待核实。[主办方报名页](https://noginai.com/challenge) · [逐项赛规核对](competition_rules.md)

五个结构均为 11 肽，Cys1–Cys11 侧链二硫键闭环。TREM2-12 及其三个衍生物含 L-Abu10，三候选各增加一个主链 N-甲基，中性平均分子量均为 1334.552 Da。公开报名页未列明 TREM2、二硫键、Abu、N-甲基化、长度、分子量或公开母体衍生物的适格规则。候选表逐分子注明结构、公开母体关系及待核项目。现有 Caco-2 或 PAMPA 资料支持体外渗透研究，口服生物利用度和脑暴露实测均留空。[候选表](TREM2_candidates.csv)

## 复跑和文件

用 Python 3.12 解压原 v0.1.0 包，将 BASE 指向含 FILE_MANIFEST.json 的目录，进入本私有包目录后运行。Linux x86-64 使用下列固定的公开 smina 构建，下载脚本检查压缩包和二进制 SHA-256。

~~~bash
BASE=/path/to/Cyclic-Peptide-AI
python -m pip install -r requirements.txt
python candidates.py --upstream "$BASE" --output results
python fetch_smina.py .cache/smina
python pose_sensitivity.py --upstream "$BASE" --output poses --smina .cache/smina --workers 2
~~~

[候选中文表](TREM2_candidates.csv) 分列实测与预测。[结构 SDF](results/structures.sdf)、[SMILES 及计算](results/chemical_predictions.csv)、[残基和原子映射](results/residue_atom_map.csv)、[五个实测训练近邻](results/nearest_measured.csv) 及每个分子的二维结构图提供可计算输入。位点氮的原子映射号依次为 Ala5 的 41、Asn7 的 55、Abu10 的 79，新甲基均为 92。图中金色为 S–S 闭环，绿色为编辑位点。去甲基回构、逐手性中心断言、SDF 回读均通过。归档树模型抽取八条历史预测复算，数值差低于 10⁻⁷。

**姿势比较。** 以 5UD7 链 A 为刚体，保留 Asn79 上的 NAG 与 Cys36–Cys110 二硫键，补建观测链末端 Leu129 的 OXT。His 取中性，Lys、Arg 质子化、Asp、Glu 去质子化。配体用有明确端基、闭环和手性的图，TREM2-12 系列取 +2，TREM2-6 取 +3。每个分子分别用 3407、2026、123 产生 ETKDGv3 构象，经 MMFF94s 最小化后，使用同种子独立进行 smina 刚体搜索，exhaustiveness 为 2。搜索区中心来自 Fuchs 两个预测复合物的八个受体侧位置，向受体外侧平移 5 Å。每次保留第一名坐标和 4.5 Å 内的原子对。固定受体坐标系，以肽主链的 33 个 N、Cα、C 原子计算 RMSD，受体接触用残基集合的 Jaccard。每个分子只覆盖三个起点，此处用途为检验位置与取向对初始构象的敏感性。[Koes 等](https://doi.org/10.1021/ci300604z)

B 模型的 [逐候选原始外推表](b_external/b_head_predictions.csv) 和 [可复跑命令](b_external/README.md) 保留四个分支以及输入 SMILES、编辑位点和参考母体。更新树模型与 B 结果后可运行以下命令，刷新候选表中的数值。在本次恢复性重跑中，三候选的次序与上述表一致，显式头数值的变动约 10⁻⁵，CSV 保存当前拟合的结果。

~~~bash
python build_table.py
~~~

[逐初始构象的对接结果](poses/pose_summary.csv) 与 [运行配置](poses/protocol.json) 可追溯到 15 份姿势 PDBQT、各自配体 SDF 和 4.5 Å 接触原子对表。全部 15 次重跑成功。五个分子的打分范围、接触集合一致度和主链 RMSD 汇总与第一次运行一致。
