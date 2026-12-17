# Constant-rate XYZ product codes beyond cube-root distance

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Physics Commons PC-90195, 17 December 2026

**Theorem.** For every $\epsilon>0$ there is an infinite family of binary XYZ products in the convention of [1,2] with
$$
 N=122 L^9,\qquad K\ge L^9,\qquad D=\Omega_\epsilon(N^{4/9-\epsilon})
$$
for all sufficiently large integers $L$. The maximum row and column weights of the three input matrices are bounded by a constant depending only on $\epsilon$. Their respective shapes (rows by columns) are $L^3\times 2L^3$, $4L^3\times5L^3$, and $4L^3\times5L^3$.

In particular this gives $\omega(N^{1/3})$ at constant rate, addressing the intermediate question of [1]. It does **not** establish the conjectured $N^{2/3}$ distance. The proof is existential. Constants, including the degree bound, can be very large.


**Idea.** Use all bit and check vertices of each Tanner graph, with its symmetric adjacency $A_i$. A nontrivial logical operator is visible in at least one quotient where two of the three operators are identified. On a small set we can realize this identification with a *free polynomial variable* and low degree. The remaining direction then gives a recursion: each step toward the center lowers the available degree by one. Hence any detected center must see many errors nearby. We arrange low growth in the center direction and fast local elimination in the other directions. Different choices of the center require different scales; two of our input Tanner graphs are themselves Cartesian products.

## 1. Three tests for logical operators

All vector spaces and matrices are over $\mathbb F_2$ unless extended explicitly. Let $V_i$ have coordinate basis indexed by the $n_i$ bit and $m_i$ check sites of $H_i$, and let
$$
 A_i=\begin{pmatrix}0&H_i^{\mathsf T}\\H_i&0\end{pmatrix}.
$$
Extend each to the tensor product $V_1\otimes V_2\otimes V_3$ in its own direction. Sites of even total check parity are physical qubits; sites of odd parity index the generators. At an odd site, the three directions apply $X,Y,Z$, respectively, on all neighbors in that direction. This is exactly the four-register construction (see [1], [2, Section 3.1]; also [3] for the chain description). We use binary Paulis with the consistent signs allowed in [1].

Encode an error by $x_1,x_2,x_3$ on even sites, the indicators of anticommutation with $X,Y,Z$ respectively. A nonidentity Pauli has two indicators one. Its weight counts sites in the union, not the sum of the three weights. Commutation with all generators means
$$
 x_1+x_2+x_3=0,\qquad A_1x_1+A_2x_2+A_3x_3=0 .                    \tag{1}
$$
Products of generators have precisely the form
$$
 x_i=(A_j+A_k)w,\qquad \{i,j,k\}=\{1,2,3\},                         \tag{2}
$$
for a common $w$ supported on odd sites. These satisfy (1) by commutation of the three matrices. We call (1) cycles and (2) boundaries.


For each $i$ let $W_{jk}$ be the cokernel of $A_j+A_k$ on $V_j\otimes V_k$, i.e. the quotient by its image. The maps $A_j,A_k$ induce the **same** map $T$ on $W_{jk}$. Write $q_i$ for the image of $x_i$ in $V_i\otimes W_{jk}$. By eliminating $x_k$ from (1) we have
$$
 (A_i+A_k)x_i=(A_j+A_k)x_j,\qquad (A_i+T)q_i=0.                    \tag{3}
$$

**Detection lemma.** A cycle is a boundary if and only if all three $q_i$ vanish. No rank or spectrum hypothesis is necessary.

One direction follows from (2). For the converse ignore parity for now. Extend scalars to an algebraic closure and split into triples of Jordan blocks of the individual $A_i$. Both the equations and the quotient tests split on these direct sums. If two eigenvalues differ then the sum of the corresponding operators is invertible on this triple (a nonzero scalar plus a nilpotent). Use (2) to clear the remaining index's component. The other two are then equal and annihilated by that invertible sum, hence zero.

Suppose the eigenvalues agree. Pick $i$ of maximum block length $a$. Since $q_i=0$, subtract a boundary to make $x_i=0$; all tests remain zero. Now $x_j=x_k=y$ with
$$
 y\in\ker(A_j+A_k),\qquad y\in\operatorname{im}(A_i+A_k).
$$
Represent the $i$-block by polynomials modulo $u^a$, with its nilpotent part acting by $u$. Write $B$ for the nilpotent part in direction $k$. Then $B^a=0$. Each coefficient $y_l$ of $y(u)=\sum_{l<a}u^l y_l$ lies in $\ker(A_j+A_k)$ on the remaining two factors. Substituting $u=B$ (acting on coefficients) is well-defined and gives zero on the image of $u+B=A_i+A_k$. Therefore
$$
 y(u)=\sum_{l<a}(u^l+B^l)y_l=(u+B)w'
$$
with every coefficient of $w'$ still in that kernel: divide the differences of powers and use commutation with $B$. Thus (2) with $w'$ accounts for the remaining cycle.


Solvability of a linear system over the extension implies solvability over the original field by row reduction. Finally the odd part of a solution alone gives the prescribed even components since each $A_i$ reverses parity. This proves the lemma.

## 2. Local polynomial inverses

Use the following property of a symmetric binary matrix $A$ on a coordinate set $V$ (we also write $V$ for its span). Say it has parameters $(s,h)$ if for every $S\subseteq V$ of size at most $s$ there is a polynomial matrix $L_S(t)$ of degree **less than** $h$ such that
$$
 L_S(t)(A+tI)\iota_S=I_S.                                          \tag{4}
$$
Here $\iota_S$ includes the coordinate space on $S$ into the full space; $h$ is a positive integer. The variable is formal, not evaluated on a finite list of scalars. In particular one may substitute any linear operator acting in an auxiliary tensor factor.


**Peeling.** Suppose every nonempty set $S$ of size at most $s$ has the following property: all but at most $|S|/b$ of its vertices have a private neighbor outside $S$, meaning a neighbor having exactly that one neighbor inside $S$. Here $b>1$. We can use
$$
 h=1+\lceil\log_b s\rceil.
$$
Indeed, simultaneously remove all such vertices and repeat on those left. After $h$ rounds fewer than one remain. To recover $x$ supported on the original set from $(A+tI)x$, read the equations at the private neighbors from the first round. They give their corresponding coordinates exactly, with no $t$ term because these neighbors lie outside the set. In each later round subtract all contributions of previously recovered coordinates. This increases the polynomial degree by at most one per round, giving (4).

**Cartesian products.** Write $A\boxplus B=A\otimes I+I\otimes B$, the adjacency on a Cartesian product of graphs. We use two rules.

1. If $A$ has parameters $(s,h)$, so does $A\boxplus B$ for any $B$. Project the support to the first factor, substitute $tI+B$ in (4), and restrict the recovered vector to the desired coordinates.
2. Suppose $A,B$ have parameters $(s_A,h_A),(s_B,h_B)$ respectively, and the maximum degree of $B$ is at most $d_B$. Then $A\boxplus B$ has parameters
$$
 \left(\left\lfloor\frac{s_A s_B}{(1+d_B)^{h_A}}\right\rfloor,\quad
 h_A+h_B\right).                                                   \tag{5}
$$


To prove (5) take any allowed support $S$, and write $x$ supported on $S$ and $y=(A\boxplus B+tI)x$. Call a vertex $v$ of $B$ bad if the first coordinates of $S$ above its closed radius-$h_A$ ball number more than $s_A$. Each supported pair is counted in at most $(1+d_B)^{h_A}$ balls, so at most $s_B$ vertices are bad.

At a good $v$, truncate $x$ to this ball in its $B$ coordinate. Its first projection admits (4) for $A$. The substituted inverse $L(tI+B)$ recovers the truncated vector on that projection from its own data, with degree at most $h_A-1$ in both $B$ and $t$. To read the answer at $v$ we need data only within distance $h_A-1$. There the data of the truncated vector agree with $y$, because forming the data takes at most one further step. Thus the entire good part is recovered linearly in $y$ with polynomial degree less than $h_A$.

Subtract its contribution from $y$ (degree now at most $h_A$). Recover the bad part using (4) for $B$ on the set of bad vertices and substituting $tI+A$. Total degree is at most $h_A+h_B-1$. All choices here depend on the allowed set, not the vector, giving a polynomial left inverse as required.


## 3. The local-to-global distance bound

Suppose $q_i\ne0$. For this direction take $A_i=C\boxplus B$ with $C$ the **center** graph. A single factor is allowed by using a one-site zero matrix for $B$. Suppose $C$ has maximum degree $d$ and parameters $(s_0,h_0)$. Suppose $A_j,A_k$ have parameters $(s_j,h_j),(s_k,h_k)$. We claim that the error weight is at least
$$
 \frac{s_0 \min(s_j,s_k)}{(1+d)^{h_j+h_k+1}}.                       \tag{6}
$$

View $q_i$ as a vector indexed by the center, taking values in the tensor product of the other part of direction $i$ with $W_{jk}$. Its nonzero center coordinates number more than $s_0$: otherwise substitute $B+T$ for $t$ in (4) for $C$ and apply it to $(C+B+T)q_i=0$ from (3). This counts **one** center per occupied outer coordinate, irrespective of the number of sites it contains.

Let $v$ be such a center, $R=h_j+h_k+1$. Suppose the ball of radius $R$ about $v$ contains, above all its center coordinates combined, at most $\min(s_j,s_k)$ sites of the error. Project their support onto each of directions $j,k$ to get allowed sets $S_j,S_k$. From (4) form
$$
 F_j(t)=I+(A_j+tI)\iota_{S_j} L_{S_j}(t)
$$
and similarly $F_k$. The degree is at most $h_j$ and
$$
 F_j(t)(A_j+tI)\iota_{S_j}=0.                                      \tag{7}
$$
We take $F_j=I$ if $S_j$ is empty. On any vector on the whole product, applying $F_j(t)F_k(t)$, projecting to $V_i\otimes W_{jk}$, and evaluating the polynomial there at $t=T$ gives exactly the original projection. Indeed each change is a multiple of $A_j+tI$ or $A_k+tI$, which vanishes after projection and evaluation in characteristic two.


Put $X(t)=F_j(t)F_k(t)x_i$. At every center in this ball, applying $F_jF_k$ to (3) gives
$$
 tX(t)=(C+B)X(t).                                                   \tag{8}
$$
Indeed, in the term $A_k x_i$ equation (7) replaces $A_k$ by $t$, and the two terms on the right of (3) cancel by the same replacement. This only uses support in the ball for the **inputs** to the operators in directions $j,k$. The operators $F_j,F_k$ commute with $C+B$ and do not mix centers.

Iterate (8) at $v$ to get $t^R X_v(t)=((C+B)^R X(t))_v$, using the equation only at centers of distance less than $R$. The right side has degree at most $h_j+h_k<R$, so $X_v(t)$ vanishes identically. Projection and evaluation imply $(q_i)_v=0$, a contradiction. Thus each detected center sees more than $\min(s_j,s_k)$ error sites. Each error site belongs to at most $(1+d)^R$ of these balls, by symmetry of distances and the degree bound on $C$. Summing proves (6).

In particular this does not require that arbitrary low-weight errors have large syndrome. It uses the *zero* syndrome equations, plus detection modulo stabilizers.


## 4. Graphs with rapid peeling

For any fixed integer $d>5$ and every sufficiently large $m$, there is a bipartite graph $G_d(m)$ on $2m$ bits and $m$ checks, of maximum degree at most $2d$, with the peeling property of Section 2 up to size $\lfloor\alpha_d m\rfloor$ with $b=d/5$ for some $\alpha_d>0$.

Use a uniform matching of sockets with degrees $d$ on the bit side and $2d$ on the check side; take edge multiplicities modulo two at the end. On either single side, consider a fixed set of $u$ vertices. Expose their sockets in order. Call a hit on a previously hit opposite vertex a collision. When $u\le m/2$, at each step, even given all previous outcomes, the conditional collision probability is at most $4du/m$: there are at most $2du$ previously hit vertices with at most $2d$ sockets each, and at least $dm$ available sockets. The probability of at least $2u$ collisions somewhere on that side at size $u$ is at most
$$
 \binom{2m}{u}\binom{2du}{2u}(4du/m)^{2u}
 \ \le\ (C_d u/m)^u .
$$
For instance $\binom{a}{b}\le(ea/b)^b$ permits $C_d=864d^4$ and $\alpha_d=1/(2000d^4)$. The sum for $1\le u\le\alpha_dm$ tends to zero: each fixed summand tends to zero and is dominated by $2^{-u}$. Thus the desired collision bounds on both sides hold simultaneously with probability tending to one.


For a mixed set $S$ of allowed size, count from its two sides separately. At most $4|S|$ sockets of $S$ are in nonsingleton hits (a group of $l\ge2$ costs $l-1$ collisions and contains at most $2(l-1)$ sockets). At most $|S|$ more singleton hits land inside $S$. Any other hit supplies a private neighbor outside the set, still private after reducing modulo two. Thus at most $5|S|/d$ vertices lack one. In particular the graph has parameters
$$
 s=\lfloor\alpha_d m\rfloor,\qquad h=1+\lceil\log_{d/5}s\rceil.
$$

## 5. The degree hierarchy

We may take $0<\epsilon<1/9$. Choose fixed integer degrees $d_3,d_2,d_1,d_H$, starting with $d_3>5$, so that for consecutive choices $a,b$ in this list,
$$
 \frac{\ln(1+2a)}{\ln(b/5)}\le\epsilon .
$$
For example start with $d_3=6$ and take each next $b=5(1+2a)^{\lceil1/\epsilon\rceil}$. All degrees are fixed **before** sending $L$ to infinity. Use the following three Tanner adjacencies, writing a graph and its adjacency interchangeably:
$$
 \begin{aligned}
 A_1&=G_{d_1}(L^3),\\
 A_2&=G_{d_2}(L^2)\boxplus G_{d_H}(L),\\
 A_3&=G_{d_3}(L)\boxplus G_{d_H}(L^2).
 \end{aligned}                                                      \tag{9}
$$
In each Cartesian product use even check parity for the bit side and odd for the check side. The matrices $H_i$ are simply the check-by-bit incidence blocks. Each sum in (9) is a **single** input graph to the ordinary three-matrix XYZ construction. The sizes are as in the theorem: for instance the second bit side has size $(2L^2)(2L)+L^2L=5L^3$. Thus $N=122L^9$ and the number of generator indices is $121L^9$; even if the generators are dependent, $K\ge L^9$. Row and column weights are uniformly bounded.


For a factor $G_b(L^q)$ one has $s=\Theta(L^q)$, $h\le q\ln L/\ln(b/5)+2$. Hence for any earlier degree $a$ in the list,
$$
 (1+2a)^h=O_\epsilon(L^{q\epsilon}).                               \tag{10}
$$
Apply (6) to whichever $q_i$ is nonzero, always taking the first factor displayed for $A_i$ as center. Below, “inner” refers to the second factor.

* **Center 1.** Use the inner factors alone as tests for 2 and 3, by rule 1. The center size parameter is of order $L^3$, the smaller test size of order $L$, and the ball cost is $O_\epsilon(L^{3\epsilon})$ by (10) with exponents 1 and 2.
* **Center 2.** Test with 1 and the inner factor of 3. The center size parameter is of order $L^2$, the smaller test size of order $L^2$, and the ball cost is $O_\epsilon(L^{5\epsilon})$ (3 and 2).
* **Center 3.** Test with 1 and the **whole** product 2. In (5) take $A=G_{d_H}(L)$ and $B=G_{d_2}(L^2)$. By (10) the loss in the size parameter is at most $O_\epsilon(L^\epsilon)$, so the test size for 2 is $\Omega_\epsilon(L^{3-\epsilon})$, including the floor. The center size parameter is of order $L$, and the ball cost is $O_\epsilon(L^{6\epsilon})$ (3 for factor 1, then 1 and 2 for the composite test).


The three cases give a uniform lower bound $\Omega_\epsilon(L^{4-7\epsilon})$ for every nontrivial logical operator. As $N=122L^9$, this implies the stated result. The three size parameters need not occur in the same application of (6): the choice of tests follows detection, while the graphs are fixed throughout.

## References

1. Q. Qian, [Physics Commons proposal #2001](https://github.com/OpenRSI-Foundation/physics-commons/issues/2001), [pinned materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b155ef641906fff0c9ad5538a25be6323a43f760/proposals/xyz-product-code-distance).
2. A. Leverrier, S. Apers and C. Vuillot, [Quantum XYZ Product Codes](https://arxiv.org/abs/2011.09746v3), Quantum 6, 766 (2022), Sections 1.4–1.5, 3–5. In particular compare the tensor Sylvester analysis and the low-syndrome obstruction in Section 5.4.2.
3. S. Zhang, T.-C. Wei and N. Tantivasadakarn, [Coupled-Layer Codes: Beyond Quantum Product Constructions](https://arxiv.org/pdf/2608.10069), example “XYZ Product Code”, pp. 14–15. Context for the construction, not used as a distance estimate.
