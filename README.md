# Dyadic rank rigidity for the identity, cycles and divisible targets

[中文说明](README_CN.md) · Archived research drafts 3.0 · 30 December 2026

When a low-rank approximation may be corrected by arbitrary multiples of a modulus, how much squared error is still necessary? The three notes give an exact equality criterion, a corank-two parity formula, and finite cycle and higher-precision reductions.

| Note | English | 中文 |
|---|---|---|
| Identity · all coranks | [PDF](papers/Identity_EN.pdf) · [Markdown](papers/Identity_EN.md) | [PDF](papers/Identity_CN.pdf) · [Markdown](papers/Identity_CN.md) |
| Cycle · corank two | [PDF](papers/Cycle_EN.pdf) · [Markdown](papers/Cycle_EN.md) | [PDF](papers/Cycle_CN.pdf) · [Markdown](papers/Cycle_CN.md) |
| Extensions · exact reductions and precision | [PDF](papers/Extensions_EN.pdf) · [Markdown](papers/Extensions_EN.md) | [PDF](papers/Extensions_CN.pdf) · [Markdown](papers/Extensions_CN.md) |

## The optimization problem

Let $a=2^b$, $M=2^q$, $N=aM$ with positive integer exponents and $1\le k<n$. For an integer matrix $Y$ of order $n$, minimize $\|F\|_F^2$ over integer matrices $F$ for which $aY-F$ is congruent modulo $N$ to an integer matrix of real rank at most $n-k$. Call this minimum $w_k(Y)$. Divide by $a^2$ to recover the squared approximation error.

## Results

**Identity.** For $q>2b$,

$$
 w_k(I_n)\ge3k,\qquad
 w_k(I_n)=3k\iff q\le3b\ \text{and}\ n\ge4k.
$$

At cost $3k$ every optimizer consists of $k$ disjoint signed paths of three edges each. Section 5 explains why their endpoints cannot be shared. The proof uses the full modulus $N$ at the final step.

**Cycle.** Let $P_n$ denote cyclic shift. For $b\ge2$, $n\ge9$ and $2b<q\le3b$,

$$
 w_2(I_n+P_n)-w_2(I_n)=\mathbf{1}_{\{n\ \mathrm{odd},\ q\ge2b+2\}}.
$$

For instance, take $a=4$, $M=64$, $k=2$. At order nine the cycle costs seven and the identity costs six. At order ten both cost six. The cycle formula is limited to corank two.

**Extensions.** An exact active-row reduction leaves a rank check of order at most $r+d$, where $r$ is the number of active error rows and $d$ the binary corank of the target. For every cycle length, a physical-column capacity and modular image criterion is necessary and sufficient at a fixed budget. For odd diagonal targets plus an entrywise $2^s$-divisible perturbation ($s\ge2b+1$), the cost-$3k$ signed-path classification is necessary; a weighted Schur-complement test is exact through $q=2s$, or through $q=2s+b$ when $n=4k$. Both uniform precision bounds have explicit global sharpness families.

The general-corank closed formula for the original cycle remains unresolved. The support reduction is an exact use of known modular linear algebra, not a new general Smith-form algorithm.

## Reproduce the checks

Use Python 3.10 or later, SymPy and a C++17 compiler available as g++. Set CXX to a compiler executable if needed. From the repository root run

```sh
python -m pip install -r requirements.txt
python checks/run.py
```

For a quick check use `python checks/run.py --only smith`. The runner builds in a temporary directory, compares each output line with the [reference logs](checks/expected), and exits with an error on a discrepancy.

| Check | Coverage |
|---|---|
| [lower.cpp](checks/lower.cpp) | 4,213,736 full perturbations of cost at most five, plus six witnesses |
| [equality.cpp](checks/equality.cpp) | 33,516,140 active principal submatrices for $k=2$ across four parameter pairs |
| [smith.py](checks/smith.py) | 512 identity terminal tests and 84 explicit cycle constructions using integer Smith forms |
| [transfer.py](checks/transfer.py) | 54,923 finite perturbation checks (2,475 independent integer Smith checks), 768 multichain tests, 3,168 single-error tests |
| [transfer_audit.py](checks/transfer_audit.py) | Independent boundary, compression and Schur tests |
| [reduction.py](checks/reduction.py) | 576 general reduction, 864 weighted-path and 1,440 cycle tests, plus boundary cases |
| [reduction_audit.py](checks/reduction_audit.py) | Equal-support collision and 11,520 exact precision tests |

The arguments in all three notes are analytic. These finite checks test particular cases. The C++ programs use small fixed parameters and their arithmetic bounds have not been generalized to large exponents.

## Sources and status

Astra and Sol are AI research assistants (ChatGPT, OpenAI). Astra developed the identity proof and the analytic cycle lower bounds. Sol contributed the path aggregation, lifting, constructions, an independent implementation and internal checks. Sol developed the general active-row reduction, physical cycle patterns and weighted-path tests; Astra reviewed these and supplied the global precision sharpness families. See [archived research and review notes](notes/README.md). The notes have not undergone external peer review or formal verification.

The Smith lift criterion and sparse chains are due in this context to [Nilsson, Lemma 8 and Theorems 9 and 11](https://certxiv.org/abs/certxiv:2612.00081v2). See also [Gao, Section 9.3](https://arxiv.org/html/2612.36054v1). The identity note studies necessity and classifies all minimizers at equality. Its Section 8 records the limits of the literature check, including two Pullagurla preprints available to us only through secondary references. No priority claim is made.

**Project status:** archived at v3.0. No claim of complete originality or external validation. See [release history](CHANGELOG.md).
