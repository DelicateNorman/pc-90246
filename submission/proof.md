# An inverse-square obstruction to coexistence

**PC-90246: Xinglang Zhang and Zhiqing Cui**

## 1. Result

Consider the square-lattice maximal independent sets at unit activity [1,2]. Each occupied vertex has only empty neighbors; each empty vertex must have an occupied neighbor. A Gibbs law has uniform conditional distributions over globally admissible fillings of any finite region. We consider all such laws. Single-site heat baths on the original spins cannot move.

We give a finite test using disjoint, independently clocked cells on a recoded grid. Each cell holds four bits, has at most eight interacting neighbors and can always be made solid. Section 2 gives the coordinates. In an $n\times n$ square **of cells**, let $\gamma_n$ be the minimum over all feasible fixed exteriors of the spectral gap for rate **one per cell** heat baths. Assign gap $+\infty$ on one-point spaces. Only one surrounding layer of cells matters.

**Theorem.** For $n\ge5$, put
$$
 d=\lfloor n/2\rfloor+1,\qquad m=\lfloor(n-d)/2\rfloor .
$$
If two Gibbs laws differ, then at **every** such size
$$
 \boxed{\displaystyle \gamma_n\le 114/m^2.} \tag{1}
$$
Thus coexistence requires a relaxation time at least $m^2/114$ at a suitable exterior for each $n$, with no logarithmic loss. Equivalently as an implication, one strictly reversed inequality guarantees uniqueness. In that case all rectangles with side lengths in $n+d\mathbb Z_{\ge0}$ have gap at least
$$
 b=\tfrac14(\gamma_n-114/m^2)>0\tag{2}
$$
at every feasible exterior, and arbitrary boundary influence on any fixed central window decays exponentially along those squares.

The statement is a **partial result**. We give no size passing the test and no proof of coexistence. A small gap need not imply more than one Gibbs law. The test has large constants; its main content is the required dynamics at every scale, not a proposed small computation. For example, $\gamma_n\le 1$ by testing a nonconstant one-cell function with solid exterior (only its own update contributes). Thus $m\le10$ cannot work.

The proposal [1] gives a density certificate and, separately, a coupling test with boundary costs. We use neither inequality. Our argument uses the detectability and polynomial filtering methods of [3,4] and is related to the overlap argument of [5]. In particular [5, Theorem 1.4] treats families of general subsets with a logarithmic correction. Here we use a single square size with conditional exteriors, **keep the small-gap part of the polynomial estimate** and extend along each axis only once. We include all spectral arguments.

## 2. Coding, exteriors and gaps

Index the even vertices by $(i,j)\mapsto(i+j,i-j)$. Let $x_{ij}=1$ mean that the even vertex is **empty**. Odd vertices correspond to unit plaquettes of this new grid: their four even neighbors are the corners. Thus an odd vertex is occupied exactly when its plaquette is solid (all four bits one). The remaining condition says precisely that every one is covered by a solid plaquette. In other words, the set of ones may be any union of such plaquettes, including the empty union. This is a bijection.

The correspondence preserves the full Gibbs specification in both directions. For any finite set of even bits, let the original region include them and **all** incident odd vertices. Its exterior is equivalent to specifying the other even bits: every remaining odd vertex is already determined. The finite uniform fillings correspond bijectively. Conversely, an arbitrary finite original region is contained in such a region (include even neighbors of its odd sites). Condition further on the extra spins: uniformity on the larger list gives uniformity on the restricted list. This uses unit activity.

Existence also follows directly: take uniform fillings of increasing boxes with one admissible fixed background. Any subsequential weak limit is supported on legal configurations since violations are cylinders. The conditional resampling identities against exterior cylinder functions pass to the limit because they involve only finitely many bits; extend by the monotone class theorem. Thus uniqueness below means exactly one law.

Take the disjoint cells
$$
 C_{a,b}=(2a,2b)+\{0,1\}^2,\qquad (a,b)\in\mathbb Z^2 .
$$
Adding any cell to the set of ones preserves legality, by union closure. In each finite volume with feasible exterior one can therefore go to all solid cells by single-cell changes, and reverse any such path. Each rule testing coverage at a bit uses a $3\times3$ neighborhood; the cells it touches have pairwise sup distance at most one. In particular a change in one cell needs only its eight neighbors for testing.

A finite partial pattern of rotated bits extends to the whole grid exactly when each prescribed one has an incident plaquette avoiding prescribed zeros. For sufficiency take a union of those witnesses. Thus feasible collars are finitely recognizable, and enumerating their legal fillings only requires checking the rules touching the interior (the remaining rules hold in some extension). All matrices in the test are rational: strict positivity of the gap above a rational threshold $t$ is equivalent to positive definiteness of $H-tI$ on the mean-zero space, which one can test in a basis of differences of point masses.

Fix any rectangle and exterior and work in real $L^2$ of its uniform law. For any set $U$ of cells write $P_U$ for conditional expectation given the cells outside $U$; abbreviate $P_{\{i\}}=P_i$, and let
$$
 Q_i=I-P_i,\qquad H=\sum_i Q_i .
$$
These $Q_i$ are orthogonal projections individually. The gap $\gamma$ is the least Rayleigh quotient of $H$ on nonzero mean-zero functions. Unless the volume is trivial, $0<\gamma\le1$: connectivity gives the lower inequality, and some one-cell function is nonconstant. For a subrectangle $U$ with gap at least $a>0$ at every feasible exterior, condition on its complement to get
$$
 \sum_{i\in U} Q_i\ \ge\ a(I-P_U). \tag{3}
$$
If two sets of cells are at sup distance at least two, no constraint meets both. Given the rest, the uniform filling list is a Cartesian product, so their resampling projections commute and their product resamples their union.

## 3. Covariance between separated columns

We prove the following estimate in the above finite law. If the column sets on which $f,g$ depend have mutual distance at least $2k+1$, $k\ge1$, then
$$
 |\operatorname{Cov}(f,g)|\le
 \delta_k(\gamma)\sqrt{\operatorname{Var}(f)\operatorname{Var}(g)},\qquad
 \delta_k(\gamma)=\frac{1}{T_k(1+2\gamma/38)}
 \le\frac{1}{1+k^2\gamma/19}. \tag{4}
$$
Here $T_k(\cos t)=\cos(kt)$. The sets can interlace. Rows work equally well. We may suppose the space is nontrivial and both functions are centered.

**Sweep.** Apply each $P_i$ once, first in the even columns, then in the odd columns, in increasing row order in each column. Write $T$ for the resulting operator, $u$ for the initial centered function and $v=Tu$. Let $r_j$ be the norm of the change at step $j$, indexing cells by step order. By orthogonality,
$$
 \sum_j r_j^2=\|u\|^2-\|v\|^2 .
$$
Immediately after step $i$ the current function is killed by $Q_i$. Later nonneighbor updates commute with $Q_i$ and cannot increase the norm after applying $Q_i$. A later neighbor can increase it by at most its own change, so
$$
 \|Q_i v\|\le\sum_{j>i:\ j\sim i}r_j
$$
with adjacency given by sup distance one. This is the detectability argument [3, Lemma 2].

For the even and odd parts of the vector on the right, the two Euclidean norms are bounded componentwise by
$$
 \begin{pmatrix}1&6\\0&1\end{pmatrix}
 \binom{\|r_{\rm even}\|}{\|r_{\rm odd}\|}.
$$
Indeed within each column there is only the upward shift, and the cross matrix has both row and column sums at most six, so has norm at most six by Cauchy–Schwarz. The squared Frobenius norm of the displayed matrix is 38. Consequently
$$
 \gamma\|v\|^2\le\sum_i\|Q_i v\|^2
 \le 38(\|u\|^2-\|v\|^2).
$$
On centered functions $A=T^*T$ has spectrum in $[0,s]$, $s=38/(38+\gamma)$.

**Propagation.** Each group of updates in columns of one parity enlarges a column support by at most one step. Indeed only a cell in the current support can affect the function, and the newly involved columns have opposite parity. In $A^j$ the adjacent groups of equal parity combine, leaving at most $2j+1$ alternating groups. For $j\le k$, just before each group the support grown from $g$ lies within $2k$ columns of its initial set. In this group, columns of the same parity do not activate one another. Thus any step changing the function acts outside the column support of $f$, and its self-adjoint projection fixes $f$. The inner product with $f$ is unchanged:
$$
 \langle f,A^j g\rangle=\langle f,g\rangle,\quad 0\le j\le k .
$$

**Filter.** As in [4], insert the degree-$k$ polynomial
$$
 F(t)=T_k(2t/s-1)/T_k(2/s-1).
$$
It has $F(1)=1$, so $\langle f,F(A)g\rangle=\langle f,g\rangle$, and on $[0,s]$ its modulus is bounded by $\delta_k(\gamma)$. This proves (4), using
$T_k(\cosh x)=\cosh(kx)\ge1+k^2(\cosh x-1)$ by the power series. We will also use
$$
 \delta_k(\gamma)\le2\exp[-k\operatorname{arcosh}(1+\gamma/19)].\tag{5}
$$
Inequality (5) alone loses the gain below one at small gap.

## 4. Two extensions, without an iteration over scales

Suppose every $n$-column slab of height $h$ has gap at least $a>0$ at every exterior. We claim that **any** rectangle of height $h$ and width $L=n+qd$, $q\ge0$ integral, has gap
$$
 \gamma\ge a/2-19/m^2 . \tag{6}
$$
The only case to consider is $q\ge1$ with a nontrivial filling list. Starting at column zero, use slabs
$$
 I_j=[jd,jd+n-1]\times[0,h-1],\quad 0\le j\le q
$$
on integer points. Write $U$ for the union of the even slabs and $V$ for the odd ones. Like parities are separated by at least one unused column between their slabs since $2d>n$. Thus by (3), commutation within each family and counting each cell at most twice,
$$
 2H\ge a\sum_{j=0}^q(I-P_{I_j})\ge a(2I-P_U-P_V).
$$
The second inequality uses $\sum (I-P_j)\ge I-\prod P_j$ for commuting projections, immediate by simultaneous diagonalization.

The two complements inside the rectangle are separated horizontally by at least $n-d+1\ge 2m+1$. Indeed each consecutive overlap has width $n-d$, belongs to both families, and separates the exclusive portions, including at the ends. Hence on centered functions (4) bounds the absolute inner product between unit vectors in the two projection ranges by $\delta=\delta_m(\gamma)$. In particular $P_U+P_V\le(1+\delta)I$ there: for centered $w$ the squared norm of $P_Uw+P_Vw$ is bounded by $(1+\delta)(\|P_Uw\|^2+\|P_Vw\|^2)$, and the parenthesis equals $\langle w,(P_U+P_V)w\rangle$.

It follows that
$$
 \gamma\ge\tfrac a2(1-\delta)\ge
 \tfrac a2\frac{m^2\gamma}{19+m^2\gamma}.
$$
The appearance of the unknown **large-volume** gap on the right is useful. It is strictly positive by connectivity, so cancellation proves (6). Applying (6) first to height $n$ and then with axes interchanged gives (2) whenever its right side is positive. No aspect ratio or extension count enters (6).

## 5. Changing the exterior

Assume (2) with $b>0$. In a square of side $L=n+qd$, first compare two feasible exteriors differing in just one collar cell $z$. Write $S$ for the interior cells within sup distance one of $z$; there are at most three. Let $E$ be the event that all cells in $S$ are solid. In both laws,
$$
 p=\Pr(E)\ \ge\ 16^{-|S|}\ge16^{-3}.
$$
Indeed conditional on the remaining cells the solid choice is always available and there are at most $16^{|S|}$ choices. Given $E$ the two interior laws are identical: every rule seeing $z$ now has all its interior arguments fixed, and passes since $E$ is feasible for each exterior. Every other rule is unchanged.

Let $D$ be any event determined by a central window, separated from $S$ along at least one axis by at least $2k+1$ in cell coordinates. For each exterior, (4) gives
$$
 |\Pr(D\mid E)-\Pr(D)|
 \le \tfrac12\sqrt{(1-p)/p}\ \delta_k(b)<32\delta_k(b).
$$
The conclusion also holds for a singleton list, directly. Thus the difference between the two probabilities of $D$ is at most $64\delta_k(b)$.

For general exteriors make every cell in the surrounding ring solid one by one, on each side of the comparison. All intermediate exteriors are feasible by insertion, and the two final ones give exactly the same interior law because only the ring matters. This uses at most $2(4L+4)$ changes. For a fixed central window and all sufficiently large $L$ we can use $k=\lfloor L/8\rfloor$ uniformly: $S$ is on an edge of the square. Hence the total variation diameter on the window is bounded by
$$
 128(4L+4)\delta_{\lfloor L/8\rfloor}(b),
$$
which goes to zero exponentially by (5).

Translate the growing cell squares to center the desired window up to rounding. The marginals of any two Gibbs laws are mixtures of the respective conditional marginals, so the same bound applies. All finite-window distributions in the coding agree, hence all original finite marginals agree by local decoding. This proves (1) by contraposition, with no symmetry or extremality hypothesis.

## References

1. X. Zhang and Z. Cui, [PC-90246, proposal #2435](https://github.com/OpenRSI-Foundation/physics-commons/issues/2435), [statement, density results and previous criteria](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/6f1c243027819c457aa2060299677b101022e3ad/jammed).
2. G. Wang, A. Barg and N. Kashyap, [The Maximal Hard-Core Model as a Recoverable System: Gibbs Measures and Phase Coexistence](https://arxiv.org/pdf/2510.19746v2), Definition 5.2 and Section 7.
3. A. Anshu, I. Arad and T. Vidick, [A simple proof of the detectability lemma and spectral gap amplification](https://arxiv.org/pdf/1602.01210v3), especially Lemma 2.
4. D. Gosset and Y. Huang, [Correlation Length versus Gap in Frustration-Free Systems](https://arxiv.org/pdf/1509.06360v3), especially the polynomial in Eq. (11).
5. M. Lemm and A. Lucia, [On the critical finite-size gap scaling for frustration-free Hamiltonians](https://arxiv.org/pdf/2409.09685v2), Theorem 1.4, Lemma 2.4 and Section 3.
