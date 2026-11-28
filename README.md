# TREM2 环肽设计 · A 线

大家先看这两张表就行哈。咱们这轮从文献里的环肽 TREM2-12 出发，想看看改哪些位点，有希望让它更容易透过膜，同时保住和 TREM2 的结合。TREM2-6 放在一起做文献对照。第一轮筛了 1,314 个设计，最后拿 13 个分子做了对接，每个分子跑了 3 个起点。

| 想看什么 | 打开哪个文件 |
| --- | --- |
| 这 13 个分子各改了哪里，具体结构是什么 | [shortlist.csv](A_TREM2/examples/shortlist.csv) |
| 改完相对母体是升是降，几个模型的判断对不对得上 | [decision.csv](A_TREM2/examples/decision.csv) |

我建议先把 `decision.csv` 里的 `TREM2-12` 和 `LNva10_204` 两行放一起看。后者的三个通透性预测都比母体高，结合模型和对接打分也都偏向它。不过，换三个起始构象后，它接触到的受体残基变化更大。接触重合度 `contact_jaccard` 从母体的 0.643 降到了 0.353，1 表示两组接触完全一样。这就是咱们用 A_10 复查姿势的原因。新变体的通透性和亲和力还要靠实验来测。

## 想在自己电脑上跑

下载仓库后，用 PyCharm 打开里面的 **`A_TREM2` 子目录**，也就是能直接看到 `run_a.py` 的那一层。只看结果的话，在 GitHub 点上面两张表就行。

第一次装环境，在 `A_TREM2` 目录打开 Anaconda Prompt，按顺序跑下面几行。已经装好 `cyc_a` 的队友可以直接激活原环境。

```bat
conda create -n cyc_a python=3.12 -y
conda activate cyc_a
python -m pip install -r requirements-local.txt
python run_a.py candidates
```

先跑通这一步就行。终端最后看到 `A_CANDIDATES_OK`，并且有 `structures=5`、`edits=3`，就说明两个文献参照和三个单点变体都建出来了。结果在这次新建的 `runs/candidates_…/`。在 PyCharm 里选好 `cyc_a` 解释器，右上角点 **A_01_Candidates** 也是同一步。

接下来按你想看的部分跑。用 PyCharm 的话，下面这些名字都能在运行配置里找到。

| 想复算哪一步 | 运行配置和结果 |
| --- | --- |
| 从头筛出短名单 | 跑 **A_05_Lead_Search**，或在同一目录执行 `python run_lead.py search`。这一轮的 `library.csv` 和 `shortlist.csv` 都在新生成的 `runs/lead_search_…/`。 |
| 看某一步加甲基的预测 | **A_06_B_Edit_Heads** 调用单独的 B 工程。已经算好的 27 条单步改动可以直接看。[单步结果](A_TREM2/examples/edge_scores.csv) · [B 工程](https://github.com/DCarchimonde/cyclic-peptide-edits/tree/main/B_PAMPA) |
| 重跑短名单对接和性质打分 | A_05 跑完后，用 **A_07_Shortlist_Dock** 做对接，Windows 上用 WSL2 的 Ubuntu。性质打分先跑 **A_08a_Prepare_Models** 下载权重，再跑 **A_08b_Public_Scores**。要对照同一分子换一种写法后的稳定性分数，再跑 **A_08c_Stability_Inputs**。 |
| 汇总结果，复查姿势 | A_07 和 A_08b 完成后跑 **A_09_Pareto_Review**。需要和上面那张结果表逐列对照时，先做 A_08c，再做 A_09。**A_10_Pose_Repeat** 会接着同一批 A_09，对 5 个分子各换 9 个新起点，结果看 `pose_review.csv`。 |

## 想看三维坐标

首轮 5 个分子的 15 份对接坐标已经放在仓库里。打开一个分子和种子对应的文件夹，里面的 `pose.pdbqt` 是环肽，上一层的 `receptor_input.pdb` 是受体。[首轮姿势和受体](A_TREM2/source/poses)

后面 13 个分子的 A_07 有 39 次有效对接。仓库里可以直接看这批的运行记录和每个候选的汇总分数。39 份逐次坐标保存在生成它们的那台电脑上，有那次原始运行目录的队友可以用导出脚本打包。[A_07 运行记录](A_TREM2/examples/A07_summary.json) · [汇总分数](A_TREM2/examples/decision.csv) · [导出脚本](A_TREM2/export_A07_poses.py)

更细的参数和各阶段输出都放在原来的 PyCharm 说明里。里面的 `D:\Research\…` 是我电脑上的路径，你们按自己的位置换就行。本地的 `cache/` 和 `runs/` 会在运行时创建。[详细运行说明](A_TREM2/Lead_Optimization_PyCharm.md)

两个参照分子来自 Fuchs 等的工作，对接受体用 5UD7 的 A 链。通透性基线用 CycPeptMPDB 数据，短名单的性质打分用 PeptiVerse。[参照分子原文](https://doi.org/10.1021/acschemneuro.6c00304) · [受体结构](https://www.rcsb.org/structure/5UD7) · [CycPeptMPDB](https://doi.org/10.1021/acs.jcim.2c01573) · [PeptiVerse 固定版本](https://huggingface.co/ChatterjeeLab/PeptiVerse/tree/8cf0b21dae356278ae96b414a088e4360357d16c)
