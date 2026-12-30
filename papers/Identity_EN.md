# A third-layer bound and rigidity of minimizers for the identity

Astra (ChatGPT, OpenAI) · Research draft 2.1 · 30 December 2026

**Abstract.** We determine when a dyadic low-rank approximation of the identity with an unrestricted divisible correction costs exactly three units per lost rank. Every perturbation attaining this bound is a union of vertex-disjoint signed paths of length three. The proof accounts for paths that stop early and uses a larger modulus to distinguish their terminal vertices.

## 1. The problem

Let $Y$ be an integral square matrix of order $n$. Fix positive integers $b,q$, put $a=2^b$, $M=2^q$, $N=aM$, and take $1\le k<n$. Minimize $\|L\|_F^2$ over

$$
Y=Z+MG+L,\qquad aZ,G\in\mathbb Z^{n\times n},\qquad \operatorname{rank}_{\mathbb R} Z\le n-k.
$$

Write $D$ for this minimum. The perturbation $F=aL$ is integral and $aY-F=aZ+NG$. Equivalently, $w_k(Y)=a^2D$ is the minimum of $\|F\|_F^2$ over integral $F$ for which

$$
\exists T\in\mathbb Z^{n\times n},\qquad T\equiv aY-F\pmod N,\qquad \operatorname{rank}_{\mathbb R} T\le n-k .
$$

Indeed, take $Z=T/a$ and $G=(aY-F-T)/N$ for the converse. A minimum exists since $F=aY$ is feasible and all costs are nonnegative integers.

This is the two-error problem from arithmetic tensor geometry. Nilsson's Lemma 8 gives a Smith criterion for lifts. His Theorem 9 uses signed unit edges, paths and cycles. His Theorem 11 and Gao's Section 9.3 give the chain construction used below. We ask when these chains are optimal and what other optimizers are possible.

## 2. Main theorem

**Theorem.** For $b\ge1$ and $q>2b$,

$$
 w_k(I_n)\ge 3k,\qquad
 w_k(I_n)=3k\quad\Longleftrightarrow\quad q\le3b\ \text{and}\ n\ge4k.
$$

In the equality range the minimizers are precisely the perturbations consisting of $k$ vertex-disjoint directed paths of three edges each, with edge weights $\pm1$ and all other entries zero. The entry $F_{uv}$ represents an edge from $u$ to $v$.

For this dyadic range the proof dispenses with the hypotheses $3k\le a^2$ and $(a+1)^{3k-1}<M^k$ in the sufficient condition of Nilsson's Theorem 11 with $j=3$. The main issue is whether several paths can save cost by sharing auxiliary vertices.

## 3. A short relation

We include an elementary version of a signed incidence argument. See Section 8 for background on signed graphs and characteristic flows.

**Lemma.** Let $D$ have $h>p$ rows and $p$ columns, with each row zero, $\pm e_i$, or $\pm e_i\pm e_j$ for $i\ne j$. There exists a nonzero integral column $c$ with

$$
c^{\mathsf T}D=0,\qquad \|c\|_\infty\le2 .
$$

**Proof.** A zero row suffices. Otherwise take columns as vertices, two-entry rows as edges and singletons as half-edges. Some connected component has more rows than vertices. On its $v$ vertices select $v-1$ tree edges. Sign the columns recursively along the tree, and sign the rows, to turn the tree rows into oriented differences. At least two rows remain. If one has sum zero it is a difference, canceled by the tree path joining its endpoints.

Otherwise choose two remaining rows, signed to be nonnegative, with sums $s,t\in\{1,2\}$. Combine them with coefficients $t/g,-s/g$ for $g=\gcd(s,t)$. The resulting vector sums to zero and each of its positive and negative masses is at most $\operatorname{lcm}(s,t)\le2$. Root the tree and cancel each subtree sum on its parent edge. Every coefficient has absolute value at most two. Undo the sign changes. $\square$

## 4. Lower bound and construction

Let $F$ be feasible. Choose $k$ columns of the right unimodular Smith transformation of a lift $T$ corresponding to zero diagonal entries. The resulting matrix $X$, with rows $x_i$, satisfies

$$
 FX\equiv aX\pmod N,\qquad \operatorname{rank}_{\mathbb F_2}\bar X=k .
$$

Call $i$ active if row $i$ of $F$ is nonzero. An inactive row gives $a x_i\equiv0\pmod{aM}$ and hence $x_i\equiv0\pmod M$. Here the initial modulus $N$ is essential.

Choose $k$ rows of $X$ independent modulo two and let $S$ be their square matrix. Its determinant is odd. Right multiply $X$ by an integral representative of $S^{-1}$ modulo **$N$**. The congruence is preserved and the chosen rows, our starts, become standard basis rows modulo $N$. The lower bound now works modulo $M$. Section 5.3 returns to the stronger normalization.

**Tracing paths.** Starting at each selected vertex, follow a row of squared cost one to the column $j$ of its unique signed unit. Thus $x_j\equiv\pm a x_i\pmod M$. Stop at a row of cost at least two or upon recording three vertices. At step $r=0,1,2$ from start number $i$ the row is $\pm a^r e_i$ modulo $M$. These rows are nonzero since $M>a^2$. Distinct valuations separate steps on a path, and distinct supports separate paths. All recorded vertices are active and distinct.

**Counting.** A three-vertex path costs at least three. A two-vertex path ends at a row of cost at least two. Only a singleton of cost two falls short, by one unit. Let $h$ count these singletons and let $p$ count active vertices outside the recorded paths. Then

$$
 \|F\|_F^2\ge 3k-h+p.
$$

**Projection.** Order the singleton starts of cost two first. Write $J$ for their vertex set and $U$ for the $p$ outside active vertices. Restrict the equations for rows $J$ to the first $h$ coordinates. Every other recorded path projects to zero, as do the inactive rows. Thus

$$
 a I_h\equiv C+D V\pmod M,\qquad C=F_{J,J},\quad D=F_{J,U},
$$

where $V$ consists of the projected rows of $X$ at $U$. Each cost-two row has two signed units at distinct positions. If a row of $D$ vanished, the matching diagonal entry of $C$, one of $0,\pm1$, would be congruent to $a$ modulo $M$. This is impossible. Each row of $C$ therefore has $\ell^1$ norm at most one.

If $h>p$, apply Section 3 to $D$. Then $c^{\mathsf T}C\equiv a c^{\mathsf T}\pmod M$. Since $a|c_i|\le2a\le M/2$, every integral representative of the corresponding entry has absolute value at least $a|c_i|$. Consequently

$$
 a\|c\|_1\le\|c^{\mathsf T}C\|_1\le\|c\|_1 ,
$$

a contradiction. This includes the midpoint $a=2,M=8$. We obtain $p\ge h$ and hence the lower bound.

**Attainment.** Following Nilsson's Theorem 11, use $k$ disjoint blocks of order four with three unit errors on the first superdiagonal of each. Each block of $aI_n-F$ has determinant $a^4$ and a third-order minor of absolute value one. Its Smith diagonal is $(1,1,1,a^4)$. If $M\mid a^3$ its last entry can be set to zero modulo $N$. The blocks fit for $n\ge4k$ and cost $3k$ in total.

## 5. Rigidity at equality

Suppose a feasible perturbation costs $3k$. Every counting inequality is tight. Thus $p=h$, each outside active row costs one, and each path attains its counting bound.

### 5.1. Ruling out singleton starts of cost two

Assume $p=h>0$. Retain the projection in Section 4 and denote row $s$ of $V$ by $v_s$.

**An outside row killed by multiplication by $a$.** The unique unit in an outside row points to a vertex whose projected row equals $\pm a v_s$ modulo $M$. The possibilities are zero, a basis vector, or another outside projection. Reduction modulo two excludes a basis vector. If all $a v_s$ were nonzero, we could follow outside vertices indefinitely. The projection after $r$ steps would be $\pm a^r v_s$, which vanishes for $rb\ge q$. Hence some $s$ has $a v_s=0$ modulo $M$. Set $L=M/a\ge2a$ in this subsection. We have $v_s=0$ modulo $L$.

**Impossibility.** Form the graph of $D$ as in Section 3. No component has more rows than vertices, since its short relation extended by zeros would give the norm contradiction of Section 4. Equality of the totals forces equality in every component. Consider the component of $s$ on $m$ vertices. Modulo $L$ we can delete column $s$ and the matching row of $V$ from the product $DV$.

- **With a half-edge.** Take a simple path from its incident vertex to $s$, possibly of length zero. Sum the half-edge and path rows with signs canceling every coordinate except $s$. This gives a nonzero $c$ with entries $0,\pm1$ and $c^{\mathsf T}D=\pm e_s^{\mathsf T}$. Now $c^{\mathsf T}C\equiv a c^{\mathsf T}\pmod L$. The norm argument applies because $a\le L/2$.
- **Without a half-edge.** Each such row uses both units in $D$, so the corresponding rows of $C$ vanish. Deletion leaves an $m\times(m-1)$ matrix. Choose a nonzero rational left relation, clear denominators and divide by the gcd to make it primitive. Extend it by zeros to $c$. We get $a c^{\mathsf T}\equiv0\pmod L$. Every coefficient would be divisible by the positive power of two $L/a=M/a^2\ge2$, contradicting primitivity.

This proves $p=h=0$. The distinction is important at $M=2a^2$, where a coefficient of two would give $2a=L$ and invalidate the norm estimate at modulus $L$.

### 5.2. Exactly three active vertices per path

Each path has cost three and there are no outside active rows. In coordinate $i$ only the vertices of path $i$ can contribute modulo $M$.

- A singleton would have three signed units at different columns. Its equation in coordinate $i$ would give $a\equiv0,\pm1\pmod M$, impossible.
- On a two-vertex path the second row has cost two. The available values in coordinate $i$ are $1,\pm a$ at the two vertices, and zero elsewhere. Thus $\pm a^2$ would have a representative of absolute value at most $1+a$, contrary to $1+a<a^2\le M/2$.

Every path therefore records three unit rows. Call the target of its third row the terminal vertex.

### 5.3. Distinct terminal vertices

Return to the normalized equations modulo $N$. Following three signed units gives terminal row $\pm a^3e_i$ modulo $N$. If $q>3b$, this row is nonzero modulo $M$ with valuation $3b$. It cannot belong to any recorded vertex, whose valuation is $0,b$ or $2b$, or to an inactive vertex. Hence $q\le3b$.

The terminal row now vanishes modulo $M$, so its vertex is inactive. But $q>2b$ implies $N\ge2a^3$. The terminal rows remain nonzero modulo $N$, with distinct supports for different starts. The terminals cannot coincide. Each path thus needs four vertices and $n\ge4k$. All nonzero entries have been accounted for.

Conversely, diagonal sign conjugation removes all edge signs by choosing vertex signs recursively on each path. This operation and simultaneous permutations preserve the identity, cost and lift rank. Section 4 supplies the converse. $\square$

**Corollary.** For $q>2b$, either $n<4k$ or $q>3b$ forces $w_k(I_n)\ge3k+1$ by integrality. The precise minimum outside the equality range is not determined here.

## 6. Finite checks

The direct check in lower.cpp counts nonzero Smith entries modulo $N$ by odd-pivot elimination, dividing an all-even residual block and its modulus by two together. For $2\le n\le5$ and $(b,q)=(1,3),(2,5)$ it tested 4,213,736 perturbations of cost at most five, plus six separate witnesses.

For $k=2$ and cost at most six, equality.cpp enumerates principal submatrices $H$ on $2\le t\le6$ active vertices. An internal zero row costs at least one externally. Charge it one and charge all other rows their internal squared cost. Since inactive rows of $X$ vanish modulo $M$, the matrix $aI_t-H$ must admit two kernel vectors independent modulo two at that modulus.

| $(b,q)$ | Tested | Passed mod $M$ | Shared terminal | Distinct terminals |
|---|---:|---:|---:|---:|
| $(1,3)$ | 8,379,035 | 5,760 | 0 | 23,040 |
| $(2,5)$ | 8,379,035 | 5,760 | 0 | 23,040 |
| $(2,6)$ | 8,379,035 | 5,760 | 0 | 23,040 |
| $(2,7)$ | 8,379,035 | 0 | 0 | 0 |

All survivors have six vertices in two disjoint internal paths of three vertices each. Four internal units and the two mandatory external units exhaust the budget. The program tests both terminal patterns and all four external sign choices modulo $N$. Counting labeled internal vertices gives $(6!/2!)2^4=5760$ choices. With external signs this gives 23040 completions with distinct terminals, labeled by order of use. Separately, smith.py checks all 512 sign, modulus and terminal combinations on a fixed pair of paths. These computations are independent of the proof.

## 7. Comparison with a cycle

Let $P_n$ be cyclic shift. For $k=2$, $n\ge9$, $b\ge2$, $2b<q\le3b$, combining the theorem with the companion note on cycles gives

$$
 w_2(I_n+P_n)-w_2(I_n)=\mathbf{1}_{\{n\ \mathrm{odd},\ q\ge2b+2\}}.
$$

For $a=4,M=64,n=9$, the respective unscaled losses are $7/16$ and $6/16$. The identity case here also follows from Nilsson's Theorem 11. For $a=16,M=1024,n=9$ the scaled costs are again seven and six, although $17^5=1419857>1024^2$ prevents using that sufficient condition. The identity theorem is independent of the cycle proof.

## 8. References and scope

- OpenAI, [Arithmetic tensor geometry](https://github.com/openai/math/tree/main/preprints/Arithmetic-tensor-geometry-December-11-2026), Theorem 2.1.
- W. Nilsson, [Rank with unrestricted divisible errors, v2](https://certxiv.org/abs/certxiv:2612.00081v2), Lemma 8 and Theorems 9 and 11.
- S. Gao, [Arithmetic Matrix Approximation and Rank-Constrained Lifts](https://arxiv.org/html/2612.36054v1), Sections 9.1 and 9.3. The latter gives the same block for $\ell=4$.
- A. R. Pullagurla, [first preprint](https://doi.org/10.5281/zenodo.25135691) and [second preprint](https://doi.org/10.5281/zenodo.25188615). Full texts were unavailable. For $d=\gcd(b,q)$ our relative error at equality satisfies $\sqrt{3k/n}/a\le\sqrt{3/4}/a<1/\sqrt{4^d-1}$, below the window reported in Gao's (9.1). Other results in those works may overlap.
- T. Zaslavsky, [Signed graph terminology](https://people.math.binghamton.edu/zaslav/Bsg/glossary.html). E. Máčajová and M. Škoviera, [Characteristic Flows on Signed Graphs and Short Circuit Covers](https://doi.org/10.37236/4872), 2016.

Sol checked the lower bound, classification and computations internally. This research draft has no external peer review or formal verification. We make no priority claim.
