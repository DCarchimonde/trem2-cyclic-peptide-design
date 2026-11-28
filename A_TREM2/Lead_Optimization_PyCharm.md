# A 线环肽先导优化 · 本地运行说明

本包增补原来的私有 `A_TREM2` 工程，沿用已运行过 A_01 的原始归档和固定参照。将压缩包中的 `A_TREM2` 文件夹合并到 `D:\Research\rp-private\`。检查 `D:\Research\rp-private\A_TREM2\run_lead.py` 和 `run_a.py` 并排存在。已有 A_01 至 A_04 可以保留。

PyCharm 2023.3 选择 **File → Open**，打开 `D:\Research\rp-private\A_TREM2`。在 **File → Settings → Project → Python Interpreter** 选择已有的 `D:\anaconda\envs\cyc_a\python.exe`。工具栏右上角选下表配置，点绿色三角。菜单里找不到就打开 **Run → Edit Configurations → + → Python**，将脚本设为 `run_lead.py`、工作目录设为上述 A_TREM2 目录、解释器设为 cyc_a，参数填表中最后一列。所有命令行参数均不含引号或反斜杠续行符。

| 顺序与运行配置 | 在哪里运行及产物 | Parameters |
|---|---|---|
| A_05_Lead_Search | Windows，现有 cyc_a，CPU。一次枚举并批量打分。输出 library.csv、shortlist.csv、summary.json | search |
| A_06_B_Edit_Heads | Windows。配置由 cyc_a 启动，自动调用已验证的 cyc_b 解释器计算冻结 B 单步模型。输出 edge_scores.csv、excluded.csv | edges |
| A_07_Shortlist_Dock | 同一 Windows 项目。通过 WSL2 的 Ubuntu 调用 A_03 原有环境、固定 smina 和受体。每个分子三个起点，每次刚体对接，并行两个 CPU 任务。输出 pose_summary.csv、逐起点 SDF、PDBQT 和日志 | dock --distro Ubuntu |
| A_08a_Prepare_Models | 单独选择时才安装到私有 cache/lead_peptiverse_env，并下载三个性质模型及编码器。首次需网络、数 GB 磁盘和足够本机内存。输出 A_PUBLIC_MODELS_READY | prepare-models |
| A_08b_Public_Scores | 同一 Windows 项目。用准备好的模型在本机 CPU 离线给短名单打分。输出 model_scores.csv、summary.json | models |
| A_08c_Stability_Inputs | 在已有 A_08b 和本地权重上运行。核对原输入的未知词元，使用同一分子的规范 Kekulé 写法单独复查稳定性。输出 stability_inputs.csv | stability-inputs |
| A_09_Pareto_Review | 等 A_07 和 A_08b 完成后运行，自动匹配同一 A_05 短名单。A_06 的有效单步记录会一并附上。输出 decision.csv、summary.json | decision |

首次只运行 A_05。回传 `A_LEAD_SEARCH_OK ...` 和该次的 `shortlist.csv`，私有结果直接发本对话。后续按需回传 A_06 的完成行和 edge_scores.csv，A_07 的完成行和 pose_summary.csv，A_08b 的完成行和 model_scores.csv，或直接回传 A_09 的完成行与 decision.csv。日志如有 REVIEW 或异常，发最后十行及该轮 summary.json（如已生成）。所有阶段都使用独立的 `runs\lead_*` 目录。指定旧批次时，在相应参数后加 `--search lead_search_...`，输入名字即可。

## A_10 复查候选的对接姿势

已完成 A_07 和更新版 A_09 时，直接点 `A_10_Pose_Repeat`。脚本为 `run_lead.py`，形参为 `pose-repeat --distro Ubuntu`。A_10 自动找到和当前短名单对应的 A_09，再读取那一次指定的 A_07。它对 TREM2-12、TREM2-6、单点参照 T12-NMe-Abu10、native_287 和 LNva10_204 使用九个未参与 A_07 的种子，共安排 45 次计算。受体、口袋、构象生成、对接参数和每个分子的微观状态均沿用 A_07，两个 CPU 任务并行。

回传 `A_POSE_REPEAT_...` 末行及本次 `pose_review.csv`。表中并列列出原来三个起点与新增九个起点的分数中位数、主链 RMSD、受体接触 Jaccard。每个候选与母体在共同有效种子上的配对次数和相对分数另列，负差表示该起点的对接分数更低。`fresh_contact_jaccard` 衡量同一分子在不同起点间的接触重合度，`paired_contact_jaccard_to_parent_median` 衡量候选与母体的接触重合度。若有失败，分母使用实际有效数，逐起点状态与失败原因均随运行保存。

## 从已有 A_09 的 REVIEW 续跑

将更新包中的 `A_TREM2` 合并到原工程。右上角点 **A_08c_Stability_Inputs**，出现 `A_STABILITY_INPUTS_CHECKED ...` 后点 **A_09_Pareto_Review**。两步都在本机运行。已有 A_05、A_06、A_07、A_08a、A_08b 的产物可直接使用。若菜单中尚未出现 A_08c，可复制 A_08b 的运行配置，将名称换为 A_08c_Stability_Inputs，形参换为 `stability-inputs`。

A_08c 对全组采用同一套写法。它先逐个验证重新解析后的分子图和立体化学，记录原写法及新写法的未知词元。输入超长、含未知词元、遗漏字符、丢失全部立体标志，或不同分子得到完全相同输入时，该写法的稳定性分数留空。其余分子使用已安装的同一半衰期模型离线打分。A_08b 的原始稳定性和 A_08c 的写法敏感性各有独立列。仅有计算数值时，候选的实测半衰期仍待验证。

A_09 需要母体和至少一个变体在同一组指标上均可评估。主分析字段 `pareto_complete_panel` 包括通透性、结合及原始稳定性。双目标字段 `pareto_permeability_binding` 比较三种 PAMPA 模型相对母体增量的最小值，以及公开结合分数、对接分数这两种结合证据。A_08c 的 `pareto_kekule_sensitivity` 在相同的通透性和结合证据上加入另一写法的稳定性。TREM2-6 只作参照，未评估的 Pareto 标志留空。

`A_LEAD_DECISION_OK` 表示可开展原始三目标比较。`A_LEAD_DECISION_PARTIAL` 表示双目标比较已完成，原始三目标证据不足。`kekule_sensitivity` 单独报告另一写法的覆盖数，分母包括 TREM2-12 母体。仅需查看已有分数时，也可直接点 A_09，此时尚未运行的 A_08c 会标为 `not_run`。回传 A_08c 与 A_09 的末行以及这次 A_09 的 `decision.csv`。

## 设计范围与参照

TREM2-12 的 1 与 11 位 Cys 保留二硫键，1 位游离氨基和 C 端酰胺保留。程序从分子图确认第 2 至 11 位恰有十个可编辑的酰胺 NH。下表的数量是结构数。

| 范围 | 规则 | 数量 |
|---|---|---:|
| 原残基组成 | 任何 0 至 10 个主链 N-甲基，含母体和原来的 Ala5、Asn7、Abu10 三个单点参照 | 1,024 |
| 一处残基替换 | D-Trp4、L-Abu5、D-Gln6、L-Nva10 四者取一，再叠加 0 至 2 个 N-甲基 | 224 |
| 两处残基替换 | 四者取两处，再叠加 0 或 1 个 N-甲基 | 66 |
| 合计 | 每个结构均核对二硫键、重原子数和规范 SMILES 唯一性 | 1,314 |

D-Trp4、D-Gln6 翻转对应残基的 α 碳手性。L-Abu5 将 Ala5 侧链增加一个碳，L-Nva10 将 Abu10 侧链增加一个碳。允许一个残基同时发生侧链替换和主链 N-甲基化。TREM2-6 在 1,314 个设计之外作为第二个有文献结合数据的参照。首轮覆盖上述有限空间。之后可按反馈扩展替换词表或甲基数上限。

## 如何读结果

- **整分子通透性**以 A_01 的冻结 ExtraTrees 和五近邻模型估计 log10 PAMPA 通透性。每个候选直接从完整化学结构打分，并比较去掉任一编辑后的实有相邻结构。阳离子形式的树模型作为输入敏感性分析。归档训练集含 5,828 条记录，其中二硫键成环的记录为 0，带非零净电荷的训练结构为 0。单列最近训练结构相似度。五个已有参照还要通过结构及三组历史分值复核，最大绝对误差须 ≤ 0.000001。
- **短名单**含固定的五个参照和八个自动挑选的候选。先对两种 PAMPA 分值及编辑数作 Pareto 比较，再在四个编辑类别内选平衡名次较好的代表和一个不同结构作为对照。输出标明全库 Pareto 标志、分层入选原因及两个通透性估计是否同时高于母体。初筛尚无结合信息，设分层名额可保留不同改造策略。
- **B 模型**对十个母体单步加甲基，以及短名单分子最后新增一个甲基的每个直接前体做局部比较，采用 A_02 的离子结构表示。每条边都要求化学结构可以通过一次去甲基还原；四个头独立预测同一步。涉及残基替换的变化本身不由 B 打分。分子整体的多步预测来自整分子模型。B 的脚本、训练权重和既有编码器按只读方式复用，私有特征写入新 A 运行目录。默认 B 目录为 `D:\Research\cyclic-peptide-edits-main\B_PAMPA`，解释器为 `D:\anaconda\envs\cyc_b\python.exe`。位置变更时可加 `--b-project "新B目录" --b-python "新解释器"`。
- **三维与结合**采用 5UD7-A 的归档受体、原 A_03 口袋和三组固定种子。先做 ETKDGv3 大环构象采样和 MMFF94s 最小化，再用 smina 在固定口袋内刚体对接。表中分数取有效起点中位数，另报分数范围、同一受体坐标系下的骨架 RMSD、4.5 Å 接触残基 Jaccard 和口袋接触数。固定坐标系不做配体自身叠合。嵌入失败、未收敛或无有效接触分别记入日志。只有三个起点都有效的候选才参与最终四列 Pareto。对接分数用于比较姿势和可能的结合趋势。经合适参数化且多个起点支持相近姿势的候选，才值得追加分子动力学。
- **稳定性**在初筛中只标记 Arg2、Lys3 后两条肽键的局部化学环境是否保留。N-甲基化或 P1′ 的 D 构型记为“位置已改变”，没有由此推算酶切率或小时数。短名单再调用 PeptiVerse 的血清半衰期回归头，结合 SMILES 输入和论文所载的 245 条样本规模作探索性排序。
- **公开性质模型**使用固定版本的 PeptiVerse 三个 SMILES 端点，估计 PAMPA、血清稳定性和 TREM2 结合分数。结合模型输入为归档 5UD7-A 有坐标的 109 个 Ig 样结构域残基（21–129）及候选整分子。表中保留原始模型量表。下载只访问公开模型 ID，候选推理在离线子进程进行。超过词元上限、包含未知词元或短名单内两种结构在某编码器产生完全相同输入时，相关端点留空并附原因。完整结构和去掉立体标记的结构若被编码为相同输入，另标记 stereo sensitivity。准备阶段使用固定的模型版本，数据包不含这些外部权重。
- **最终 Pareto**在已测算的短名单 TREM2-12 设计内，同时比较三种模型相对母体的整分子 PAMPA 增量最低值、公开结合模型分数、公开稳定性模型分数与 smina 中位数（前三项越大越好，最后一项越小越好）。任一维缺失，原始记录仍可查看。TREM2-6 用作参照。表中有姿势重复性、各模型方向、单步编辑范围及两条文献实测 KD 供解释。两个公开参照只够检查方向，不能校准新候选的绝对 KD。计算阶段优先评估预测冲突、模型分辨率及相对母体的变化幅度。

A_07 复用 A_03 已经跑通的 WSL 发行版。本项目的 A_03 使用 `dock --distro Ubuntu`。在 PyCharm 的「运行 → 编辑配置」中选 `A_07_Shortlist_Dock`，脚本填 `run_lead.py`，在「形参」填同样的 `dock --distro Ubuntu`。如果换机器，把 `Ubuntu` 换成那台机器 A_03 实际使用的发行版名。即使尚未设置 WSL，Windows 上也可先完成 A_05、A_06 和公开模型打分。没有大规模训练任务。

模型与资料出处见 [PeptiVerse 固定版本](https://huggingface.co/ChatterjeeLab/PeptiVerse/tree/8cf0b21dae356278ae96b414a088e4360357d16c)、[5UD7](https://www.rcsb.org/structure/5UD7)、[smina](https://doi.org/10.1021/ci300604z)、[PeptideCutter](https://web.expasy.org/peptide_cutter/peptidecutter_instructions.html)。
