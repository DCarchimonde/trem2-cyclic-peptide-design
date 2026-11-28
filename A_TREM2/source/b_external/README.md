# B 在 A 私有候选上的外推

previous_scoring.csv 记录首轮实跑的四个模型分支，数字取自原始评测日志。参照物始终为同一 TREM2-12 母体。母体和候选均采用净电荷 +2 的形式，N 端、Lys 和 Arg 质子化，Glu 去质子化。中性画法中的胍基 C=N 触发 B 版对未指定立体几何的筛查。三种外推均未取得配对实测。B 训练集中 2,907 个不同结构中，无净电荷 +2 的图，也无环内二硫键。初次训练的显式头 SHA-256 为 05b53db457cc2087943e4f2b69a58fb6904bddd0287f30480fb17c33c4230cb3。

在 B 工程 README 所述权重、配对与拟合均就位后，以下命令从私有 A 包目录调用 B 模型。输出留在本目录，不写入 B 仓库。

~~~bash
B=/path/to/cyclic-peptide-edits
python b_external/score_with_edit_head.py --method "$B" --weights "$B/.cache/weights" --cache .cache/B_features --candidates results/chemical_predictions.csv --out b_external/b_head_predictions.csv
~~~

本次重新训练的显式模型权重 SHA-256 为 `29efbaa6dbb27110a8bee724cdd8c3073e935bf42f30714d0bbc172a03481889`，训练输入的 SHA-256 为 `c35bc14c0ae71ac2f73a2f4cc51a39d776e87b53546e19bea706647fdcd6f735`。本次直接运行结果见 `b_head_predictions.csv`。正式择点测试的 460 个母体上，显式模型首选损失 0.2511，随机选择 0.2393。该模型在本批候选上的排序仅供实验比较。
