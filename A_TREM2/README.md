# 首轮筛选与本地运行

[返回当前候选](../README.md) · [查看后续比较](../results/README.md)

这个目录记录首轮筛选（A01–A10）。当时从 1,314 个设计中选出 13 个分子，每个分子用 3 个起点进行对接。后续的双位点比较另用 45 种方案，相关结果见项目首页。此目录中的脚本只覆盖首轮流程。

## 查看当时的结果

| 文件 | 内容 |
| --- | --- |
| [shortlist.csv](examples/shortlist.csv) | 13 个分子的结构和修饰位点 |
| [decision.csv](examples/decision.csv) | 通透性预测、对接分数和接触重合度 |
| [edge_scores.csv](examples/edge_scores.csv) | 27 条单步改动的预测 |
| [A07_summary.json](examples/A07_summary.json) | 39 次对接的运行记录 |
| [首轮姿势与受体](source/poses) | 早期 5 个分子的 15 份坐标及受体文件 |

例如，首轮的 `LNva10_204` 在三个通透性模型中的预测都高于 TREM2-12，但更换起始构象后，受体接触集合的重合度从母体的 0.643 降至 0.353。这也是后续重复检查姿势的原因。

## 在 Windows 上运行

用 PyCharm 打开本目录，确认能看到 `run_a.py` 和 `run_lead.py`。在这里打开 Anaconda Prompt。首次使用时运行以下命令。

```bat
conda create -n cyc_a python=3.12 -y
conda activate cyc_a
python -m pip install -r requirements-local.txt
python run_a.py candidates
```

已有环境时可直接激活 `cyc_a` 并执行最后一条命令。终端显示 `A_CANDIDATES_OK`、`structures=5` 和 `edits=3`，表示已构建两个文献参照和三个单改。输出在本次生成的 `runs/candidates_…/`。

| PyCharm 配置 | 用途与依赖 |
| --- | --- |
| `A_01_Candidates` | 构建参照分子和单改，等同于上方最后一条命令 |
| `A_05_Lead_Search` | 运行 `python run_lead.py search`，生成首轮候选库和短名单 |
| `A_06_B_Edit_Heads` | 调用独立的 [B 工程](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/main/B_PAMPA) 计算单步改动 |
| `A_07_Shortlist_Dock` | A05 完成后，使用 WSL2 Ubuntu 进行对接 |
| `A_08a_Prepare_Models`、`A_08b_Public_Scores`、`A_08c_Stability_Inputs` | 下载权重，预测性质，复查不同结构表示下的稳定性评分 |
| `A_09_Pareto_Review`、`A_10_Pose_Repeat` | 汇总 A07 和 A08 的结果，再为 5 个分子各增加 9 个起点 |

[详细配置和参数](Lead_Optimization_PyCharm.md)中的路径来自最初的运行环境，请按自己的目录调整。A07 的逐次坐标保留在原运行电脑上，可用[导出脚本](export_A07_poses.py)打包。首轮的坐标与导出脚本均不对应 110 和 102 的最终对接姿势。

## 原始资料

[母体文献](https://doi.org/10.1021/acschemneuro.6c00304) · [5UD7 结构](https://www.rcsb.org/structure/5UD7) · [CycPeptMPDB](https://doi.org/10.1021/acs.jcim.2c01573) · [PeptiVerse 固定版本](https://huggingface.co/ChatterjeeLab/PeptiVerse/tree/8cf0b21dae356278ae96b414a088e4360357d16c)
