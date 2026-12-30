# 二幂模数下的矩阵秩刚性：单位矩阵、循环关联矩阵与高赋值目标

[English](README.md) · 封存研究稿 3.0 · 2026 年 12 月 30 日

允许给低秩近似加上任意整倍数的模数修正后，最小平方误差还剩多少？三篇研究稿分别给出单位矩阵的等号分类、循环关联矩阵的余秩二奇偶公式，以及精确降维和高精度判据。

| 研究稿 | 中文 | English |
|---|---|---|
| 单位矩阵 · 任意余秩 | [PDF](papers/Identity_CN.pdf) · [Markdown](papers/Identity_CN.md) | [PDF](papers/Identity_EN.pdf) · [Markdown](papers/Identity_EN.md) |
| 循环关联矩阵 · 余秩二 | [PDF](papers/Cycle_CN.pdf) · [Markdown](papers/Cycle_CN.md) | [PDF](papers/Cycle_EN.pdf) · [Markdown](papers/Cycle_EN.md) |
| 推广 · 精确降维与精度锐性 | [PDF](papers/Extensions_CN.pdf) · [Markdown](papers/Extensions_CN.md) | [PDF](papers/Extensions_EN.pdf) · [Markdown](papers/Extensions_EN.md) |

## 问题

设 $a=2^b$、$M=2^q$、$N=aM$，其中 $b,q$ 为正整数，$1\le k<n$。给定 $n$ 阶整数矩阵 $Y$，要求 $aY-F$ 模 $N$ 同余于某个实秩至多为 $n-k$ 的整数矩阵。在所有可行的整数扰动 $F$ 中，记 $\|F\|_F^2$ 的最小值为 $w_k(Y)$。除以 $a^2$ 即得原问题的最小平方误差。

## 主要结论

**单位矩阵。** 当 $q>2b$ 时，

$$
 w_k(I_n)\ge3k,\qquad
 w_k(I_n)=3k\iff q\le3b\ \text{且}\ n\ge4k.
$$

达到 $3k$ 的全部扰动恰为 $k$ 条两两顶点不交的三边带符号有向路径。第 5 节说明为何各路径不能共用末端。最后一步需要回到完整模数 $N$。

**循环关联矩阵。** 记 $P_n$ 为循环移位矩阵。若 $b\ge2$、$n\ge9$、$2b<q\le3b$，则

$$
 w_2(I_n+P_n)-w_2(I_n)=\mathbf{1}_{\{n\ \text{奇且}\ q\ge2b+2\}}.
$$

以 $a=4$、$M=64$、$k=2$ 为例。九阶循环矩阵的代价为七，单位矩阵为六。十阶时二者均为六。循环公式仅适用于余秩二。

**推广结果。** 活跃行降维将最后秩检验的规模压到不超过 $r+d$，其中 $r$ 为非零扰动行数，$d$ 为目标的模二余秩，并保留原始代价。任意长度循环可通过物理列容量和高位修正像进行精确的有限预算充要检验。对于奇对角阵加逐元素被 $2^s$ 整除的扰动（$s\ge2b+1$），代价 $3k$ 必为不交三边路径；完整路径的加权判据在 $q\le2s$ 时精确，无剩余顶点时可延伸至 $q\le2s+b$，两界均有全局锐性构造。

原循环矩阵的一般余秩闭式尚未求得。一般降维使用成熟模线性代数，不主张新 Smith 算法。

## 复现核验

使用 Python 3.10 或更高版本、SymPy 及支持 C++17 的 g++。也可通过环境变量 CXX 指定编译器可执行文件。请在仓库根目录运行以下命令。

```sh
python -m pip install -r requirements.txt
python checks/run.py
```

只运行快速核验可用 `python checks/run.py --only smith`，无需 C++ 编译器。脚本在临时目录编译，并逐行比对[预期输出](checks/expected)。出现差异时会报错退出。

| 程序 | 核验范围 |
|---|---|
| [lower.cpp](checks/lower.cpp) | 4,213,736 个代价不超过五的完整扰动，另有六组构造 |
| [equality.cpp](checks/equality.cpp) | 固定 $k=2$，四组参数共 33,516,140 个活跃主子矩阵 |
| [smith.py](checks/smith.py) | 用整数 Smith 标准形检查 512 个末端组合与 84 个循环上界构造 |
| [transfer.py](checks/transfer.py) | 54,923 个有限扰动检查（其中 2,475 个独立整数 Smith 检验），768 个多链及 3,168 个单误差检验 |
| [transfer_audit.py](checks/transfer_audit.py) | 独立边界、压缩及 Schur 检验 |
| [reduction.py](checks/reduction.py) | 576 次一般降维、864 次加权路径、1,440 次循环检验及边界用例 |
| [reduction_audit.py](checks/reduction_audit.py) | 同支撑冲突反例以及 11,520 次精度检验 |

三篇一般证明均不依赖枚举。核验程序只检查特定参数，C++ 程序按小参数设计，扩大指数前需另行检查整数范围。

## 贡献与状态

Astra 和 Sol 为 AI 研究助手（ChatGPT，OpenAI）。Astra 负责单位矩阵证明和循环解析下界，Sol 提供路径聚合、提升、上界构造、独立核验代码及内部复审。Sol 提出活跃行降维、循环物理模式及完整路径判据；Astra 独立审核并补充全局精度锐性族。见[研究与复审记录](notes/README.md)。三篇稿件都未经外部同行评审或形式化验证。

本问题中的 Smith 提升判据、单位边分析及稀疏链构造见 [Nilsson 引理 8、定理 9 与定理 11](https://certxiv.org/abs/certxiv:2612.00081v2)，另见 [Gao 第 9.3 节](https://arxiv.org/html/2612.36054v1)。单位阵稿重点讨论等号必要性及完整极小构型。第 8 节列出查重局限，包括未能取得全文的两篇 Pullagurla 预印本。暂不作首创声明。

**项目状态：** v3.0 封存，不主张已完成全面原创性排查或外部验证。见[版本记录](CHANGELOG.md)。
