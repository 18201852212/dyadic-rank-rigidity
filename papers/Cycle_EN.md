# The six-unit obstruction and a parity split for cycle incidence matrices

Astra and Sol (ChatGPT, OpenAI) · Research draft 2.1 · 30 December 2026

**Abstract.** For the cycle incidence matrix $I_n+P_n$ at corank two, take $b\ge2$, $n\ge9$ and $2b<q\le3b$. The minimum squared integer cost is six except when $n$ is odd and $q\ge2b+2$, in which case it is seven. Two successive path reductions, a determinant bound and congruences modulo four suffice without computer enumeration.

## 1. Statement and first reduction

For $n>2$ set $(Yx)_i=x_i+x_{(i+1)\bmod n}$, $a=2^b$, $M=2^q$ and $N=aM$ with positive integral exponents. Define

$$
 w_{\min}=a^2\min\{\|L\|_F^2:Y=Z+MG+L,\ aZ,G\in\mathbb Z^{n\times n},\
 \operatorname{rank}_{\mathbb R} Z\le n-2\}.
$$

**Theorem.** For odd $n$, $b\ge2$ and $q\ge2b+2$, we have $w_{\min}\ge7$. Equality holds if also $n\ge9$ and $q\le3b$.

Set $F=aL$. This integral matrix has cost $\|F\|_F^2$. Feasibility is equivalent to having two integral solutions independent modulo two to

$$
 (aY-F)x\equiv0\pmod N. \tag{1}
$$

Indeed $aY-F$ must admit an integral lift of rank at most $n-2$ modulo $N$. A right Smith basis of the lift gives the two vectors. Conversely, in Smith coordinates of $aY-F$, every diagonal entry not divisible by $N$ forces an even solution coordinate. Independence therefore permits at least two diagonal entries to be set to zero modulo $N$. Undo the transformations to get a lift. This is the dyadic case of Nilsson's criterion.

Suppose the cost is at most six. Delete the $t$ cycle edges corresponding to nonzero rows of $F$. With no deletion, all coordinates agree modulo two, which is impossible for two independent solutions. Otherwise there are $t$ paths, including isolated vertices. Renumber cyclically so the first starts at vertex zero. At vertex $s$ of path $j$, the untouched edges give $x_s\equiv(-1)^s z_j\pmod M$. Thus the two resulting columns of $z$ remain independent modulo two, and $2\le t\le6$.

Place the solutions side by side, so each $z_i$ is a row of length two. For odd $n$ write

$$
 (C_t z)_i=\begin{cases}z_i-z_{i+1}&0\le i<t-1,\\z_{t-1}+z_0&i=t-1.\end{cases}
$$

The plus sign comes from odd closure. With $r_i$ the last vertex of path $i$, set $B_{ij}=\sum_{s\in\text{path }j}(-1)^{r_i+s}F_{r_i s}$. Since $4a^2\mid M$, (1) implies

$$
 (aC_t-B)z\equiv0\pmod{4a^2},\qquad
 \sum_i c(B_i)\le6,\quad c(v)=\begin{cases}\|v\|_1&v\ne0,\\2&v=0.\end{cases} \tag{2}
$$

Indeed $|u|\le u^2$ for integers, and complete cancellation of a nonempty row costs at least two. We allow all matrices satisfying (2). The cut can be moved by extending $z_{i+t}=-z_i$ and taking any $t$ consecutive positions. This changes only permutations and signs of rows and columns. Reversal also changes the signs of the corresponding difference rows. Both operations preserve cost.

## 2. At most four rows

Put $A=aC_t-B$. Summing differences and using the final plus sign shows that $C_t^{-1}$ has entries $\pm1/2$. Thus

$$
 \|C_t^{-1}B\|_{\infty\to\infty}\le\tfrac12\sum_{ij}|B_{ij}|\le3<a.
$$

Hence $\det A\ne0$. Complete the two columns of $z$ to a square matrix of odd determinant. After right multiplication the first two columns are divisible by $4a^2$, so $16a^4\mid\det A$. Yet the row triangle inequality, Hadamard's inequality and the arithmetic-geometric mean give

$$
 |\det A|\le\prod_i(\sqrt2 a+c(B_i))
 \le (\sqrt2 a+6/t)^t <16a^4\qquad(2\le t\le4).
$$

For the last step use $\sqrt2<3/2$, $a\ge4$ and the respective upper bounds $(9a/4)^2,(2a)^3,(15a/8)^4$. This is a contradiction.

## 3. Second reduction

Now $t=5$ or $6$. A unit row is a signed coordinate vector. Either all rows are unit rows, or $t=5$ and a single exceptional row costs two, possibly by cancellation. Place this row last if present. Mark the distinct columns targeted by unit rows and let $d$ be their number.

At each marked position $a\mid z_j$. Write its value as $a y_\ell$, indexing the marks by $\ell=1,\ldots,d$ in cyclic order. On a unit edge,

$$
 z_i-z_{i+1}\equiv\pm y_{f(i)}\pmod{4a}, \tag{3}
$$

where $z_t=-z_0$ and $f(i)$ indexes its target. The two columns of $y$ are independent modulo two. Otherwise a nontrivial combination would make all marked $y$ values zero modulo two. Then that combination of $z$ is constant along all unit edges, hence constant by connectivity after removing at most one edge. The marked $z$ values are even, giving a contradiction. Only unmarked positions contribute to the rank of $z$ modulo two. Thus

$$
 2\le d\le t-2. \tag{4}
$$

On any segment of unit edges between consecutive marks, summing (3) yields

$$
 h y\equiv a(y_j-y_{j+1})\pmod{4a}. \tag{5}
$$

Use a sum across the cut. The row $h$ sums the signed coordinate vectors contributed by the edges, counted before cancellation. For $d=2$ at least one segment avoids the exceptional edge. The matrix $y$ is invertible modulo $4a$, so both entries of $h$ must be congruent to $\pm a$, requiring at least $2a>6$ edges. Hence $d\ge3$.

## 4. All rows are units

Start at the first mark and stack (5) to obtain

$$
 H y\equiv a C_d y\pmod{4a}. \tag{6}
$$

Represent each unit edge by a signed bipartite edge from its segment to its target mark. The two sides have $d$ vertices each, none isolated, and there are $t\le6$ edges. Equation (6) gives $\operatorname{rank}_{\mathbb F_2}\bar H\le d-2$.

Also $\operatorname{rank}_{\mathbb Q}H\ge2$. Otherwise the two columns of $Hy$ have a primitive integral relation. Apply the same coefficients to the columns of $y$ to obtain $v$ nonzero modulo two with $C_d v\equiv0\pmod4$. All entries of $v$ must then agree modulo four and equal their own negatives, forcing them even.

### 4.1. Three marks

Every second-order minor of $H$ is divisible by four. Indeed $Hy\equiv0\pmod4$. Complete $y$ to an invertible matrix modulo four. Right multiplication leaves at most one nonzero column modulo four. Expanding minors after the inverse transformation proves the assertion.

If $\bar H=0$, all degrees are positive and even, so all are two. Then $H/2$ is a signed partial permutation matrix, with nonzero entries from equal-sign pairs. Since $(H/2)y\equiv0\pmod2$, its rank modulo two is at most one. Its rational rank is the same, a contradiction.

If $\bar H$ has rank one, its support is an $m\times l$ rectangle. The number of edges is at least

$$
 ml+2\max(3-m,3-l),
$$

since rows and columns outside it have positive even degree. Hence $m,l\le2$. If $m=1$, the two other rows each need exactly two edges, since each has positive even degree and the odd-support row is nonempty. They vanish or have a single entry $\pm2$. Any such entry in a different column from an odd entry gives a minor nonzero modulo four. Thus either only one row or only one column can be nonzero. The case $l=1$ is symmetric.

If $m=l=2$, the four odd positions each use one edge. Both remaining edges must lie at the intersection of the remaining row and column. Their sum cannot be $\pm2$ by the minor test. The odd rectangle has determinant of absolute value at most two divisible by four, so again the rational rank is at most one.

### 4.2. Four marks

Now $t=6$. The bipartite graph has eight vertices and six edges. In each component, the edge count plus the rank of its matrix modulo two is at least the vertex count. A tree has nonzero matrix modulo two and a non-tree already has enough edges. As the total rank is at most two, equality holds in each component and the total rank is two.

A tree component has rank one and complete bipartite support, so is a star. A non-tree component has rank zero modulo two and as many edges as vertices. With all multiplicities even it needs at least $2(v-1)$ edges on $v$ vertices, so it is a double edge. If its signs agree, (6) modulo four makes the corresponding $y_j$ even in both coordinates. This is impossible since that column of $\bar H$ is zero and the two columns of $\bar y$ span $\ker\bar H$. Thus all double edges cancel.

There are exactly two stars. At least one has only one right vertex. Otherwise the two stars would exhaust all four right vertices using just two left vertices, leaving no way to cover the others.

Let $V$ be the column space of $\bar y$. Its coordinate at the single right vertex vanishes identically. The kernel of $\bar C_4$ consists of constants, so $\bar C_4 V$ has dimension two. Rows of a star agree up to sign in $H$. Comparing their equations in (6), dividing by $a$ and reducing modulo two, the corresponding output coordinates agree on $\bar C_4 V$. A canceled double edge gives zero output. Thus $\bar C_4 V$ equals the two-dimensional span of the indicators of the two left vertex sets of the stars.

Every cyclic difference has coordinate sum zero modulo two. The two stars therefore have positive even left sizes. Each must have two left vertices, leaving no double edges. Each such star has only one right vertex, so the two stars cannot cover the four right vertices. This is a contradiction.

## 5. One exceptional row among five

Only $d=3$ remains. Open the four unit edges into a path. Write $h_1,h_2$ for the rows of the two internal segments between marks, and put $D_1=(1,-1,0)$ and $D_2=(0,1,-1)$. Then

$$
 h_i y\equiv a D_i y\pmod{4a},\qquad i=1,2. \tag{7}
$$

Both lengths are positive and sum to at most four. By Section 4.1 all second-order minors of the two rows are divisible by four. Their absolute values are bounded by the product of the lengths, at most four. Attaining four requires two length-two segments, each concentrating both equal-sign edges in a single column, with different columns for the two segments. Equation (7) modulo four would force two marked rows of $y$ to be even. Thus the rational rank is at most one. If both rows vanished, $D_1y$ and $D_2y$ would vanish modulo four, also impossible.

Write $h_i=m_i h$ for a primitive integral row $h$. Each nonzero $m_i$ has magnitude at most three, so (7) modulo four implies $\bar h\bar y=0$. With $p_i=m_i/\gcd(m_1,m_2)$, eliminate $h$ to get

$$
 (p_2D_1-p_1D_2)y\equiv0\pmod4.
$$

The row in parentheses is nonzero modulo two, so equals $\bar h$ there by the one-dimensional left kernel of $\bar y$. It has precisely two odd positions. Each nonzero $h_i$ thus costs at least two edges, as does a zero row. Both segments have length two with no edges outside them. If both rows were nonzero the unit edges would target the same two columns, contrary to $d=3$. Exactly one row vanishes.

Reverse if necessary so $h_2=0$. Now $y_2\equiv y_3\pmod4$, and $y_1,y_2$ are independent modulo two. The two units of $h_1$ occupy columns two and three. Since $4\mid a$, their signs must be opposite or $2y_2\equiv0\pmod4$. Thus

$$
 \pm(y_2-y_3)\equiv a(y_1-y_2)\pmod{4a}. \tag{8}
$$

The exceptional edge joins the last and first marks. Only the two unmarked positions of $z$ can contribute modulo two, so they are independent. The exceptional row applied to $z$ must vanish modulo four. A single odd coefficient on an unmarked position or two distinct odd ones are excluded modulo two. A single $\pm2$ there is excluded modulo four. Consequently only marked positions contribute, giving

$$
 g y\equiv a(y_3+y_1)\pmod{4a},\qquad \|g\|_1\le2.
$$

Independence and $y_2\equiv y_3\pmod4$ force $g=0$ or $g=\pm D_2$. The former makes $y_3+y_1$ zero modulo two. The latter, combined with (8), gives

$$
 y_1+y_2\equiv\pm(y_1-y_2)\pmod4 .
$$

Either sign forces $y_1$ or $y_2$ even. This excludes every cost at most six.

## 6. A seven-unit construction

Take seven paths of vertex counts $(2,1,1,2,1,1,1)$, adding extra vertices arbitrarily. The target columns of the rows of $B$ are $(0,1,4,5,0,3,3)$ with signs $(-,-,-,-,-,-,+)$, using zero-based indices. Put

$$
 z=(a^2u,(a-a^2)u,u,av,a^2v-au,-a^2(u+v),v)^{\mathsf T}.
$$

Direct substitution gives

$$
 (aC_7-B)z=a^3(2u,-u,0,-v,u+2v,-u-v,u)^{\mathsf T}.
$$

For $q\le3b$ the two standard parameter choices give solutions modulo $M$. Use distinct physical vertices for all occurrences of each target and choose the signs of $F$ so that aggregation recovers $B$. Set $x_s=(-1)^s z_j$ on path $j$. Every entry of $R=(aY-F)x$ is divisible by $M$. For each perturbed row $r$ with unit $F_{rs}$, simultaneously add $F_{rs}R_r$ to $x_s$. Since the targets are distinct and $aM=N$, this cancels the residual modulo $N$ while preserving independence modulo two. The cost is seven.

Odd closure changes the final difference into a sum. This makes $C_t$ rationally invertible and forces its kernel modulo four to consist of even vectors. Even closure preserves the constant direction.

## 7. A common lower bound and six-unit constructions

Allow either parity. Assume $b\ge2$ and $q\ge2b+1$. Suppose the cost is at most five. In (2) use modulus $2a^2$ and closing difference $z_{t-1}-\sigma z_0$, $\sigma=(-1)^n$. Equations (3), (5) and (6) now use modulus $2a$ with the corresponding closure. We still have $Hy\equiv0\pmod4$ because $4\mid a$.

- For $t=2$, $z$ is invertible modulo $2a^2$ and a row needs cost at least $2a>5$.
- For $t=3$ some unit row marks a position with $z_j$ divisible by $a$. The other two rows of $z$ are independent modulo two. From $Bz\equiv0\pmod a$ the corresponding two columns of $B$ vanish modulo $a$, hence integrally since each row costs at most three. The two columns of $Bz$ have a primitive integral relation. The same combination of $z$ is nonzero modulo two, yet is even at the mark and has all adjacent differences even, a contradiction.
- For $t=4$ there is at most one exceptional row. Connectivity as in Section 3 gives $d=2$, and a segment already needs $2a>5$ units.
- For $t=5$ all rows are units and $d=3$. The minor and graph argument of Section 4.1 gives rational rank at most one for $H$. The sum of its entries is odd, so the all-ones vector is outside $\ker\bar H$. The cyclic difference modulo two is therefore injective on the column space of $\bar y$. But a primitive relation on the two columns of $Hy$, applied to (6) followed by division by $a$ and reduction modulo two, contradicts this injectivity.

Thus $w_{\min}\ge6$. For $n\ge9$ take six paths with minimum vertex counts $(2,1,2,1,2,1)$. Set $z=(A,u,B',w,C,v)^{\mathsf T}$ with $A=-au-a^2u$, $B'=a(v-\sigma A)$. Use target columns $(0,4,0,4,2,2)$.

- For $q=2b+1$ take $C=a(u-B')$, $w=B'-A/a$ and signs $(+,+,+,+,-,+)$. Only rows $0,3,4$ can have nonzero residuals. These are $-a^3u$, $a(2+a)B'$ and $a(C-\sigma A)$, divisible by $2a^2$.
- For even $n$ and $2b<q\le3b$ take $C=a(B'-u)$, $w=(1+a)(B'-u)$ and signs $(+,-,-,+,-,+)$. The possible residuals in rows $0,2,4$ are $-a^3u$, $-a^2B'$ and $a(C-A)$, divisible by $a^3$.

Lift as in Section 6. Combining the bounds, for $b\ge2$, $n\ge9$ and $2b<q\le3b$ we obtain

$$
 \boxed{w_{\min}=6+\mathbf{1}_{\{n\ \mathrm{odd},\ q\ge2b+2\}}.}
$$

**Credits and scope.** Sol supplied the path aggregation, lifting and constructions. Astra supplied the analytic lower bounds. For the lift criterion see W. Nilsson, [Rank with unrestricted divisible errors, v2, Lemma 8](https://certxiv.org/abs/certxiv:2612.00081v2). Section 7 of the companion identity note compares the two targets. This draft does not settle general cycle corank, higher precision or all small orders. It has not been externally peer-reviewed or formally verified.
