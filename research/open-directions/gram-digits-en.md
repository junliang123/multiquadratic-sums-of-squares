# Near-quadratic height suffices for the integral Gram length problem

Research note, 17 December 2026. This note supplements the [polynomial height reduction](../../papers/mq-gram-graded/main.tex). The finite lifting lemma and the counting argument below are independent of that reduction. The application to unrestricted Gram length uses the earlier estimates. These are AI-assisted drafts without external peer review or formal verification.

For a positive definite integral matrix admitting a representation $G=A^{\mathsf T}A$ with integral $A$, let $\ell(G)$ denote the smallest possible number of rows. Let $g_{\mathbb Z}(m)$ be the supremum of these lengths in order $m$, and let $B(n,H)$ denote the maximum in orders at most $n$ and with diagonal entries at most $H$. This bounds all entries in absolute value.

**Theorem.** Assume the [single-logarithm bound B+](gram-adaptive-upper.md) and the reduction $g_{\mathbb Z}(m)\le B(21m,(21m)^{11})+O(m\log(2m))$ in the companion paper. For any fixed $\varepsilon>0$ and positive integer $d>9/\varepsilon$, write $n=21dm$. Then for all sufficiently large $m$,

$$
g_{\mathbb Z}(m)\le B(n,n^{2+\varepsilon})+O(m\log(2m)).
$$

Consequently, for any one fixed $\varepsilon>0$, a quadratic length bound on the indicated class would imply a quadratic length bound in general. The converse follows by padding lower orders with an identity block. This leaves the bound on that class open.

### A finite lifting lemma

Suppose $A$ is an integral matrix of size $N\times k$ and full column rank with squared column norms at most $H\ge N$. For any integer $d\ge 2$, there is an integrally represented positive definite matrix $F$ of order $dk$ satisfying

$$
\ell(A^{\mathsf T}A)\le\ell(F),\qquad \max_i F_{ii}\le 6N^{1-1/d}H^{1/d}.
$$

Set $b=\max(2,\lceil(H/N)^{1/(2d)}\rceil)$. Expand the absolute value of each entry by $d-1$ Euclidean divisions by $b$, and restore the original sign on all remainders and the final quotient. The quotient may exceed the base. Arrange these entries in $d$ columns per original column to form $Y$. Let $T$ have one column per block with entries $1,b,\ldots,b^{d-1}$ there and zeros elsewhere. Then $YT=A$.

Append to $Y$ the rows $be_j^{\mathsf T}-e_{j+1}^{\mathsf T}$ for all adjacent pairs within each block. Their matrix $C$ has kernel equal to the column space of $T$. Thus $Z=[Y;C]$ has full column rank, since $ZTu=0$ implies $Au=0$. Put $F=Z^{\mathsf T}Z$. Each diagonal entry is at most

$$
 b^2+1+\max\{N(b-1)^2,H/b^{2d-2}\}\le 6N^{1-1/d}H^{1/d}.
$$

Every integral representation $F=V^{\mathsf T}V$ gives a representation $A^{\mathsf T}A=(VT)^{\mathsf T}(VT)$ without adding rows. This proves the lemma.

To prove the theorem, take $s=21m$. For each matrix counted by $B(s,s^{11})$, use B+ and pad with zero rows to $N=65536s^2\lceil\log_2(2s)\rceil$. For large $s$, $H=s^{11}\ge N$. The new height is $O_d(s^{2+9/d}\log^{1-1/d}(2s))$, which is at most $(ds)^{2+\varepsilon}$ for fixed $d>9/\varepsilon$. For $d=1$ the original height already suffices.

### A limitation of lifting a prescribed matrix

Fix $d$. Suppose $N\ge k^2$, $k\to\infty$, $H/N\to\infty$, and $\log(H/N)=o(N/k)$. There are inputs $A$ as above for which every factorization $A=YT$ with integral $Y$ having at most $dk$ columns, even with arbitrary real $T$, requires a squared column norm of $Y$ at least

$$
 ((2\pi e)^{-1}-o(1))N^{1-1/d}H^{1/d}.
$$

Indeed, prescribe the top $k$ rows of $A$ to be the identity and choose each remaining entry independently in $\{0,\ldots,Q-1\}$, where $Q=1+\lfloor\sqrt{H/N}\rfloor$. Padding $Y$ to $dk$ columns, suppose its squared column norms are bounded by $U$. The number of possible columns is at most $[\sqrt{2\pi e}(\sqrt{U/N}+1/2)]^N$, by enclosing disjoint unit cubes in a ball of radius $\sqrt U+\sqrt N/2$ and bounding the volume by a Gaussian integral. For fixed $Y$, at most $dk$ coordinates determine every vector in its column space. Thus at most $Q^{dk^2}$ candidate outputs are possible for that $Y$. To cover every input one needs

$$
 Q^{(N-k)k}\le
 [\sqrt{2\pi e}(\sqrt{U/N}+1/2)]^{Ndk}Q^{dk^2}.
$$

Taking roots and using $k\log Q/N=o(1)$ proves the stated bound. In particular, fixed-factor expansion cannot uniformly give quadratic height while reproducing the prescribed rows, even with $N=k^2$ and $H=k^4$. Different inputs in the count may have equal Gram matrices. The argument leaves open what can be done by first choosing a different representation of the same Gram matrix.

[Detailed Chinese proof and further variants](gram-digit-reduction.md) · [Exact finite checks](../../verification/mq-gram-graded/digits.py)
