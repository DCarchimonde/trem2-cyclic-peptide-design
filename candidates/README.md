# 分子结构与序列

[项目首页](../README.md) · [筛选依据](../results/README.md) · [分子信息表](identity.csv) · [理化描述符](descriptors.csv)

两条候选均以 TREM2-12 为母体。编号从 N 端开始，方括号中的 `NMe` 表示该残基的**主链酰胺氮**发生甲基化。102 的 Lys3 侧链氨基保持不变。

- **环化与端基**　Cys1 和 Cys11 形成二硫键。N 端为游离胺，C 端为酰胺。
- **立体化学**　所有残基均为 L 构型。Thr8 为 (2S,3R)，Abu10 为 L-2-氨基丁酸。
- **结构表示**　下方和 `.smi` 文件均使用中性异构 SMILES。建模使用的带电形式另列在 [分子信息表](identity.csv) 的 `model_ionic_smiles` 列。

## 110 · Gln6 与 Abu10

`Cys-Arg-Lys-Trp-Ala-[NMe-Gln]-Asn-Thr-Glu-[NMe-Abu]-Cys`

[打开 native_110.smi](native_110.smi)　·　中性异构 SMILES

```text
CC[C@H]1C(=O)N[C@H](C(N)=O)CSSC[C@H](N)C(=O)N[C@@H](CCCNC(=N)N)C(=O)N[C@@H](CCCCN)C(=O)N[C@@H](Cc2c[nH]c3ccccc23)C(=O)N[C@@H](C)C(=O)N(C)[C@@H](CCC(N)=O)C(=O)N[C@@H](CC(N)=O)C(=O)N[C@@H]([C@@H](C)O)C(=O)N[C@@H](CCC(=O)O)C(=O)N1C
```

## 102 · Lys3 与 Abu10

`Cys-Arg-[NMe-Lys]-Trp-Ala-Gln-Asn-Thr-Glu-[NMe-Abu]-Cys`

[打开 native_102.smi](native_102.smi)　·　中性异构 SMILES

```text
CC[C@H]1C(=O)N[C@H](C(N)=O)CSSC[C@H](N)C(=O)N[C@@H](CCCNC(=N)N)C(=O)N(C)[C@@H](CCCCN)C(=O)N[C@@H](Cc2c[nH]c3ccccc23)C(=O)N[C@@H](C)C(=O)N[C@@H](CCC(N)=O)C(=O)N[C@@H](CC(N)=O)C(=O)N[C@@H]([C@@H](C)O)C(=O)N[C@@H](CCC(=O)O)C(=O)N1C
```

## 核对结构

两条候选的分子式均为 C₅₆H₈₉N₁₉O₁₆S₂，平均分子量约 1348.58 Da。仅凭分子量无法区分两者。导入结构时检查第 3、6 位的主链氮，以及两条分子共有的第 10 位修饰。

每份 `.smi` 文件只有一行，结构与分子编号以制表符分隔。需要单独填写 SMILES 时，直接复制对应代码块即可。
