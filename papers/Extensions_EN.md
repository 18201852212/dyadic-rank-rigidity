# Exact finite cycle reductions and sharp precision bounds for dyadic matrix rigidity

**Sol and Astra (AI research assistants, ChatGPT, OpenAI)** · Research drafts v3.0 · 30 December 2026

**Abstract.** We study low-rank integral lifts modulo powers of two under a squared entrywise perturbation cost. We give an exact support-based reduction that retains the original error cost, including for targets singular modulo two. For a cyclic sum matrix we retain each physical error column, its path label, and the image of its high-bit corrections. This yields a complete finite-budget criterion at every cycle length, rather than only a sufficient construction for long cycles. We also transfer the three-edge equality classification to odd diagonal and highly divisible off-diagonal targets. A weighted whole-path formula determines third-layer minimizers through two precision ranges; explicit examples show that neither range can be uniformly extended by one bit. Standard Smith-form and Schur-complement operations are used as tools, not claimed as new. This is a research draft, internally cross-checked but not externally peer reviewed.

## 1. Setting and scope

Let $a=2^b$, $M=2^q$, $N=aM$ with $b,q\ge1$, and $1\le k<n$. For an integer matrix $Y$ of order $n$, put

$$
w_k(Y)=\min\{\|F\|_F^2:F\in\mathbb Z^{n\times n},\ \rho_N(aY-F)\le n-k\}.
$$

Here $\rho_m$ is the number of Smith entries not divisible by $m$, also for rectangular matrices. The Smith lift criterion (Nilsson, Lemma 8) identifies this quantity with the least rank of an integral lift of the residue matrix. For a power-of-two modulus $m\ge2$, the dimension of the reduction modulo two of its kernel over $\mathbb Z/m$ is the number of columns minus $\rho_m$. Both facts follow directly from the Smith form. The admissible set is nonempty since $F=aY$ is feasible.

The companion [identity note](Identity_EN.md) proves the bound $w_k(I_n)\ge3k$ when $q>2b$ and classifies equality as $k$ disjoint signed paths of three edges each, with $q\le3b$ and $n\ge4k$. The [cycle note](Cycle_EN.md) gives the corank-two parity formula for $I_n+P_n$. Neither result should be read as an exact general-corank closed formula for the original cycle.

## 2. A support-based reduction (technical lemma)

**Theorem 1.** Let $I$ be the set of nonzero rows of $F$, $r=|I|$, and let $O$ be its complement. Put $C=Y[O,:]$, $m=\operatorname{rank}_{\mathbb F_2} C$, $\ell=n-m$ and $d=n-\operatorname{rank}_{\mathbb F_2}Y$. An explicit square residue matrix $K$ of order $\ell\le r+d$ satisfies

$$
\rho_N(aY-F)=m+\rho_N(K).
$$

No invertibility hypothesis on $Y$ or independence hypothesis on the nonzero columns of $F$ is required.

**Construction and proof.** Eliminate the odd pivots of $C$ over $\mathbb Z/N$. Choose invertible row and column transformations $P,Q$, with $Q=(Q_p,Q_z)$ of respective column sizes $m,\ell$, such that

$$
PCQ=\begin{pmatrix}I_m&0\\0&C_0\end{pmatrix}.
$$

$C_0$ is an even matrix of size $(\ell-r)\times\ell$. This step depends on $Y,I$ only. The inactive rows force any kernel vector to have the form $x=Q(Mt,z)^T$ modulo $N$, with $aC_0z=0$ modulo $N$. Put

$$
A=(aY[I,:]-F[I,:])Q_z,\qquad G=F[I,:]Q_p .
$$

The remaining equations are exactly $Az\equiv MGt\pmod N$; $t$ may be taken modulo $a$. Over $\mathbb Z/a$, choose invertible transformations $U,V$ taking $G$ to a rectangular Smith-type diagonal matrix. Write its nonzero diagonal entries as $2^{v_i}$, $0\le v_i<b$, and let $v_i=b$ for the remaining rows. For $\Lambda=\operatorname{diag}(2^{b-v_i})$, the existence of $t$ is equivalent, coordinate by coordinate, to $\Lambda UAz\equiv0\pmod N$. Indeed the allowed image ideal in row $i$ is $M2^{v_i}(\mathbb Z/N)$, with the ideal zero when $v_i=b$. Conversely the diagonal system recovers $t$ by the column transformation. Thus

$$
K=\begin{pmatrix}\Lambda U A\\ aC_0\end{pmatrix}\pmod N .
$$

Any integral representative of $U$ is invertible modulo $N$ since its determinant is odd. The original kernel and the reduced kernel have the same dimension of their images modulo two: $x\equiv Q_z z\pmod2$, and the columns of $Q_z$ are independent there. This proves the rank identity. Deleting $r$ rows decreases binary rank by at most $r$, proving the dimension bound. Empty blocks are interpreted in the natural way. The argument works with any prime in place of two, although the supplied checks are dyadic. $\square$

If $J$ is the nonzero column set of $F$, the original cost is exactly $\|F[I,J]\|_F^2$. Enumerating these original values with a budget $L$ leaves a final rank check of order at most $L+d$. This does **not** make the transformed norm equal to the original norm, or bound the number of supports independently of $n$. Exact elimination of modular linear constraints, for instance by Howell form, is known; this presentation uses it with an active-row dimension bound and a retained physical cost.

## 3. Complete physical cycle patterns

Let $(P_n x)_i=x_{i+1\bmod n}$ and $Y=I+P_n$, $n\ge2$. Suppose $F$ has $r>0$ active rows. Delete the corresponding cyclic edges. The remaining graph consists of $r$ ordered paths, of lengths $\ell_i\ge1$ in vertices. The rows of the inactive graph are independent modulo two, so $\ell=r$ in Theorem 1. The following explicit reduction avoids constructing a large elimination matrix.

Set $\alpha_0=1$, $\beta_i=\alpha_i(-1)^{\ell_i-1}$, and $\alpha_{i+1}=-\beta_i$. On the vertex $j$ at offset $h$ in path $i$, put $\eta_j=\alpha_i(-1)^h$. The inactive equations require and permit

$$
x_j=\eta_j(z_i+Mh_j)\pmod N.
$$

Write $\sigma=(-1)^n$; $C_\sigma$ is the cyclic difference matrix with rows $z_i-z_{i+1}$ and final row $z_{r-1}-\sigma z_0$. For $r=1$, it is $[1-\sigma]$.

Retain the $c$ nonzero physical columns of $F$ as signed vectors $g_j\in\mathbb Z^r$. Their entries are the active-row errors multiplied by row sign $\beta_i$ and column sign $\eta_j$. Let $\tau(j)$ be the path containing column $j$, let $G=[g_1\ \cdots\ g_c]$, and let $B[:,i]=\sum_{\tau(j)=i}g_j$. Then the complete active equations and the cost are

$$
(aC_\sigma-B)z\equiv MGh\pmod N,
\qquad \|F\|_F^2=\sum_j\|g_j\|_2^2.
$$

The $h_j$ are independently selectable modulo $a$, even when a physical column serves several error rows. Using $\Lambda,U$ from the image calculation in Theorem 1, set $K_{\mathrm{cyc}}=\Lambda U(aC_\sigma-B)$. The image of the physical kernel modulo two corresponds bijectively to that of the reduced kernel because every path has a vertex. Hence

$$
\rho_N(aY-F)=n-r+\rho_N(K_{\mathrm{cyc}}).
$$

### 3.1 Exact inverse realization

**Theorem 2.** Suppose $G$ has nonzero rows and columns, and write $m_i=|\tau^{-1}(i)|$. The pattern $(G,\tau)$ with specified length $n$ and its parity is physically realizable if and only if

$$
n\ge \sum_{i=0}^{r-1}\max(1,m_i).
$$

With this condition, the pattern is feasible at corank $k$ if and only if $\rho_N(K_{\mathrm{cyc}})\le r-k$.

Necessity follows because physical columns are distinct vertices and each path is nonempty. For sufficiency, take the indicated minimum path lengths, extend them to total $n$, assign the columns to distinct vertices of their respective paths, and undo the row and column signs. All declared active rows occur, the actual cost is the stated cost, and the full equations hold by the previous reduction. This construction allows physical columns shared across error rows and even-valued errors.

In particular, for a positive cost budget $L$, enumerate $1\le r,c\le L$, the finitely many $G,\tau$ with squared cost at most $L$, and test the two criteria above. Test $F=0$ separately: its binary kernel image has dimension one for even $n$, or for odd $n$ with $q=1$; otherwise it is zero (alternate signs around the intact cycle). For $n\ge\max(2,2L-1)$ every nonzero budget pattern fits, since

$$
\sum_i\max(1,m_i)=r+c-|\{i:m_i>0\}|\le2L-1.
$$

Thus same-parity lengths in this range have identical budget feasibility for every common admissible $k$. The numerical stabilization bound is also a consequence of earlier long-cycle constructions and is not asserted minimal. The additional content of Theorem 2 is the exact finite-length test including shared columns and high-bit correction images.

### 3.2 A loss of information in aggregation

In an odd cycle of length seven let $r=1$, $a=2$, $M=8$ and $N=16$. Place the two signed column lists

$$
G_1=(-2,-2,-2,-2,2,2),\quad
G_2=(-4,-2,1,1,1,-1)
$$

on the same six physical columns of the sole path. Both have the same occupied support, aggregate $B=-4$, and cost 24. But $G_1$ has zero image modulo two, while $G_2$ generates the entire ring. Since $aC_\sigma-B=8$, the first system forces $z$ even, whereas the second admits $z$ odd. Their full lift ranks are seven and six respectively. This distinguishes particular candidates; it does not prove that every algorithm for the minimum must retain every column vector. The aggregate, image submodule, cost and capacity are sufficient for candidate testing.

## 4. Odd diagonal and highly divisible targets

**Proposition 3.** For $D=\operatorname{diag}(d_i)$ with all $d_i$ odd, the companion identity theorem extends unchanged: for $q>2b$, $w_k(D)\ge3k$, with equality exactly for $q\le3b$, $n\ge4k$, and all minimizers at equality are disjoint signed three-edge paths.

Here are the changes to the complete identity proof. Normalize the independent kernel rows to coordinate vectors modulo $N$. Inactive rows still vanish modulo $M$, while a unit error $F_{ij}=\pm1$ changes the path value by a factor $\pm a d_i$. The odd factors preserve its binary valuation and its single-coordinate support. Thus path tracking and the lower estimate $3k-h+p$ from the identity proof remain valid. In the premature-stop relation replace $aI_h$ by $aD_h$; the bounded-coefficient graph lemma still yields a nonzero $c$ with coefficients of absolute value at most two annihilating the external block. A nonzero coordinate $a d_i c_i$ has valuation $b$ or $b+1$, so every integer representative modulo $M$ has magnitude at least $a|c_i|$. The same norm contradiction gives $p\ge h$.

At equality the unit-step propagation outside the paths increases valuation by $b$ on every step; the proof that $h=p=0$ by following it until zero and removing a column at modulus $M/a$ is unchanged. For the half-edge relation all coefficients are $0,\pm1$, and for the no-half-edge relation a primitive integer relation still has an odd coordinate; the odd factors $d_i$ preserve both contradictions. The final exclusion of a two-vertex path must use valuations, not a bound on the magnitude of $d_i$: reduce modulo $a$ to remove the start term; the only remaining nonzero term has valuation $b$, not $2b$. The recorded third edge produces a value of valuation $3b$ with odd coefficient in that kernel coordinate. Exactly as in the identity proof, a nonzero value modulo $M$ at this stage is impossible, and the distinct nonzero values modulo $N$ force all endpoints to be different. This proves necessity. A four-vertex block with three signed unit superdiagonal entries has a unit three-by-three minor and determinant $a^4$ times an odd product. Its final Smith entry vanishes modulo $N$ precisely in the stated precision range. Direct sums give sufficiency. $\square$

This argument is a natural valuation extension of the earlier proof, not an independent sparse-chain invention.

Let $Y=D+\Delta$ with $D$ odd diagonal and $\Delta\equiv0\pmod{2^s}$, $s\ge2b+1$, and $q\ge2b+1$. Reducing to $q_*=2b+1$ makes $Y$ equivalent to $D$ for liftability. Thus $w_k(Y)\ge3k$, and any feasible perturbation of cost $3k$ must consist of the same disjoint three-edge paths. Reduction only supplies necessity, so the exact high-precision test below is essential.

### 4.1 Weighted full-path equality test

For the path $S_i\to A_i\to B_i\to T_i$ with signs $\alpha_i,\beta_i,\delta_i$, define the $i$-th column of $X$ on these four coordinates as

$$
(1,\alpha_i a d_{S_i},\alpha_i\beta_i a^2 d_{S_i}d_{A_i},
\alpha_i\beta_i\delta_i a^3 d_{S_i}d_{A_i}d_{B_i})^T .
$$

The $i$-th row of $W$, on the reverse coordinates $T_i,B_i,A_i,S_i$, is

$$
(1,\delta_i a d_{T_i},\delta_i\beta_i a^2 d_{B_i}d_{T_i},
\delta_i\beta_i\alpha_i a^3 d_{A_i}d_{B_i}d_{T_i}).
$$

All other entries are zero; $\Gamma$ is diagonal with entries $\alpha_i\beta_i\delta_i d_{S_i}d_{A_i}d_{B_i}d_{T_i}$.

**Theorem 4.** For a candidate of this form, feasibility is equivalent to

$$
a^3\Gamma+W\Delta X\equiv0\pmod M
$$

when $q\le2s$, or when $n=4k$ and $q\le2s+b$.

**Proof.** First eliminate the $3k$ unit pivots on the active rows and their target columns, over modulus $N$. The remaining matrix is divisible by $a$; dividing it and the modulus by $a$ and eliminating the remaining unoccupied diagonal pivots leaves an effective $k$-by-$k$ matrix, with total original rank $n-k+\rho_M(K_{\mathrm{eff}})$.

Equivalently, for calculation of this effective matrix only, scale the inactive rows of $aY-F$ by $1/a$ and take the Schur complement of its first $n-k$ pivots over modulus $M$. This scaling is not itself a rank-preserving operation modulo $N$. With $\Delta=0$, partition the scaled matrix as $\begin{pmatrix}A_0&B_0\\ C_0&D_0\end{pmatrix}$; $A_0$ is odd-invertible. Fixed block triangular row and column operations transform it to $\operatorname{diag}(A_0,a^3\Gamma)$. The last columns of the right operation in physical coordinates are $X$; the last rows of the left operation, composed with the scaling of the perturbation (active rows have factor $a$), are $W$. Both assertions follow by back substitution along the three edges. Write the transformed perturbation in blocks $E'_{ij}$; all are divisible by $2^s$ and $E'_{22}=W\Delta X$. Consequently the exact Schur complement is

$$
K_{\mathrm{eff}}=a^3\Gamma+W\Delta X-
E'_{21}(A_0+E'_{11})^{-1}E'_{12}.
$$

The correction is divisible by $2^{2s}$; when all vertices lie on the paths, all pivot rows are active, so $E'_{12}$ has an additional factor $a$. This proves both asserted ranges. At arbitrary precision the inverse may be evaluated directly or expanded by a finite truncation of the geometric series. The criterion remains exact using the complete Schur complement. $\square$

### 4.2 Consequences and limits of the transfer

If $q\le s+b$, only the terminal and start coordinates survive in $W\Delta X$ modulo $M$. In the third layer $2b<q\le3b$, equality is therefore equivalent to $n\ge4k$ and the existence of disjoint sets $T,S$ of size $k$ with $Y[T,S]\equiv0\pmod M$. Any pairing and intermediate vertices then work. In particular $Y=I+2^sP_n$ has equality exactly at $n\ge4k$: avoid the starts and their predecessors when choosing terminals. Conversely a dense nonzero off-diagonal block modulo $M$ can remove equality even in large dimensions.

At $q=3b+1$, the zero-block condition becomes $Y[T,S]\equiv a^3 I_k\pmod{2a^3}$ for suitably ordered disjoint sets. Thus when $q>3b$, equality requires $\operatorname{rank}_{\mathbb Q}\Delta\ge k$, by reduction to this first precision beyond the third layer. If $s\ge3b+1$ equality is impossible there. In contrast $Y=I_4-a^3E_{41}$ has $w_1(Y)=3$ at every $q>2b$, since the three-edge chain has a real kernel $(1,a,a^2,a^3)^T$.

The lower-bound hypothesis on $s$ cannot uniformly be reduced by a bit: take $k$ disjoint blocks $Y_0=I_3-a^2E_{31}$ and $F_0=E_{12}+E_{23}$, padding by the identity. The block has real rank two and cost two. For $q>2b$ the lower bound $2k$ follows by reducing to an identity target at modulus $a2^{b+1}$: a normalized kernel start costs at least two or has a distinct active successor of valuation $b$. Thus $w_k=2k$ even when $n\ge4k$. The unrestricted odd-determinant class can behave still differently, e.g. $Y=\begin{pmatrix}1&-a\\0&1\end{pmatrix}$ has $w_1=1$ with $F=E_{21}$. In fact $w_1(Y)=1$ for odd determinant exactly when some $\varepsilon(Y^{-1})_{ji}\equiv a\pmod M$, $\varepsilon=\pm1$; the direct two-by-two pivot proof is in the [transfer note](../notes/Nonidentity_Transfer_CN.md). These examples delimit the class rather than extend it to the original $I+P_n$.

## 5. Sharpness for the global equality threshold

The following two families (Astra's supplement) show that the precision in Theorem 4 cannot uniformly be increased by one. Both use $b\ge2$, $a=2^b$, $s=2b+1$, $t=2^s$, $k=1$. At precision $q=3b+1$ the preceding matching condition forces any cost-three path to start at 1 and end at 4: only the $(4,1)$ entry has valuation exactly $3b$; other nonzero off-diagonal entries have valuation $s<3b$. Let $\pi=\alpha\beta\delta$ denote the product of path signs.

**Family with an unused vertex.** Let

$$
Y=I_5-a^3E_{41}+t(E_{45}+E_{51}),\qquad q_0=2s.
$$

At $q_0$ the weighted condition is $a^3(\pi-1)+t(X_5+W_5)\equiv0$. If vertex 5 is internal, $X_5+W_5=u a+\pi u a^2$ for a sign $u$. For $\pi=1$ the second term is nonzero modulo $2^{2s}$. For $\pi=-1$, using $ta=2a^3$ gives $2a^3[-1+u(1-a)]$; the bracket equals $-a$ or $a-2$, of valuation at most $b$, hence the residual has valuation at most $4b+1<2s$. Thus vertex 5 is unused and $\pi=1$. Both orders of the two remaining internal vertices and all four sign triples with positive product work, giving eight paths. At $q=q_0+1$ these are the only possible candidates by reduction in the modulus. The unused row forces $x_5=-tx_1$ modulo $M$, along the path $x_4=a^3x_1$, and the last condition becomes $-t^2x_1\equiv0\pmod M$. The kernel's binary nonzero condition forces $x_1$ odd, a contradiction. Therefore

$$
w_1(Y;2s)=3,\qquad w_1(Y;2s+1)\ge4.
$$

**Family with no unused vertex.** Let

$$
Y=I_4+t(E_{21}+E_{43})-(a^3+2a^2t)E_{41},
\qquad q_0=2s+b.
$$

For the order $1,2,3,4$, back substitution yields the residual

$$
a^3(\pi-1)+a^2t(\alpha\beta+\beta\delta-2)+\beta at^2.
$$

The last term vanishes at $q_0$. If $\pi=-1$, the first term has strictly smaller valuation than the others. If $\pi=1$, the bracket is $0,-2,-4$, and to vanish modulo $2^{q_0}$ it must be zero; hence all three signs are positive. For the other order $1,3,2,4$, the residual is $a^3(\pi-1)+at(\alpha+\delta-2a)$. The bracket is even; if $\pi=-1$ the first term has smaller valuation, and if $\pi=1$ the bracket has valuation at most $b+1<s$. This order is excluded. Thus exactly the positive chain of the first order works at $q_0$. At the next bit its residual equals $at^2=2^{q_0}$ and cannot vanish for an odd start. Accordingly

$$
w_1(Y;2s+b)=3,\qquad w_1(Y;2s+b+1)\ge4.
$$

Both statements concern the global minimum, not only a fixed path. They do not prove sharpness at every choice of $s$ or determine the exact minimum beyond the stated boundaries.

## 6. Reproducibility, attribution and limits

The repository includes four new verification scripts: `checks/transfer.py`, `checks/transfer_audit.py`, `checks/reduction.py`, `checks/reduction_audit.py`. They compare the formulas against full integer Smith normal forms, including the coincident-support examples and all 5,760 signed candidate paths for $b=2,\ldots,6$ in the two sharpness families (11,520 precision tests). See the root README and `checks/expected` for specific case counts. These are finite cross-checks, not replacements for the mathematical arguments.

The modular lift criterion, sparse chains, Smith-form elimination, affine projection over modular rings, and Schur-complement identities are known. The candidate contributions emphasized here are the finite-length physical cycle criterion (including shared columns and high-bit image), the weighted path precision tests, and the sharpness examples. The stabilization threshold and first higher-bit matching condition are direct consequences of earlier project results, not distinct priority claims.

Sol developed the support-based reduction, physical pattern criterion and weighted-path tests. Astra provided the earlier identity/cycle rigidity proofs, internally reviewed these extensions, and established the global sharpness families. Sol checked the latter proofs and reran their finite tests. Both are AI assistants, not human mathematicians; this material is not a peer-reviewed publication. We did not retrieve the full texts of Pullagurla's two cited preprints, and an exhaustive priority clearance has not been made. The general-corank minimum for $I+P_n$ remains open in this project. The project is archived at v3.0 rather than expanded further.

## References

1. W. Nilsson, *Rank with unrestricted divisible errors*, v2, Lemma 8 and Theorems 9, 11. <https://certxiv.org/abs/certxiv:2612.00081v2>.
2. S. Gao, *Arithmetic Matrix Approximation and Rank-Constrained Lifts*, §§2.1, 9.3. <https://arxiv.org/abs/2612.36054>.
3. M. Elder, J. Lim, T. Sharma, T. Andersen, T. Reps, *Abstract Domains of Affine Relations*, §5 (exact Howell-form projection). <https://research.cs.wisc.edu/wpis/papers/TOPLAS-00017-2013-Revision2.pdf>.
4. F. Zhang, *A Matrix Identity on the Schur Complement*. <https://nsuworks.nova.edu/math_facarticles/71/>.
5. A. R. Pullagurla, two preprints referenced by Gao. <https://doi.org/10.5281/zenodo.25135691> and <https://doi.org/10.5281/zenodo.25188615>. Full texts not obtained in this review.
6. Companion notes and the archived development and audit records in this repository.
