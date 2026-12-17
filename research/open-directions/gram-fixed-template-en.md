# An exact entrywise radius for integral Gram length near a fixed singular matrix

Research note, 17 December 2026. [Chinese version](gram-fixed-template.md) · [Audit and finite tests](../../audits/mq-gram-geometry/template.md) · [Balanced extension](gram-balanced-lift.md)

For an integral positive semidefinite matrix $G$, let $\ell(G)$ be the fewest rows in an integral representation $G=A^{\mathsf T}A$, or infinity if none exists. Write $g_{\mathbb Z}(m)$ for the supremum of finite lengths in positive definite order $m$. Use the maximum absolute entry as height.

This is an AI-assisted draft without independent external review or formal verification. The upper bound below uses two estimates from the [single-logarithm draft](gram-adaptive-upper.md). The sharpness argument is independent of those estimates.

## A fixed center

Fix $\delta>0$ and an integer $d\ge2$ with $(d-1)\delta/3\ge12+\delta$. For each $n$ put

$$
 b=2\lceil n^{\delta/3}/2\rceil,\qquad
 M=\lceil n^{1+\delta/8}\rceil^2,\qquad p=(d-1)n.
$$

Let $v=(1,b,\ldots,b^{d-1})^{\mathsf T}$. Let the rows of $C$ be $be_i^{\mathsf T}-e_{i+1}^{\mathsf T}$ for $1\le i<d$. Set
$$
 T=I_n\otimes v,\qquad K=I_n\otimes C,\qquad F_0=MK^{\mathsf T}K .
$$
The center $F_0$ has length exactly $p$, by its rank and the integral representation $\sqrt M K$. Its kernel is the image of $T$.

**Theorem.** Assume the bound B+ and the sufficient condition on Gram–Schmidt lengths in the single-logarithm draft. For all sufficiently large $n$, each integrally represented positive definite $G$ of order $n$ and height at most $n^{11}$ has a positive definite integral Gram lift $F$ of order $dn$ with
$$
 T^{\mathsf T}FT=G,\qquad
 \|F-F_0\|_{\max}\le b^2/2,\qquad
 \ell(G)\le\ell(F)\le\ell(G)+24p\lceil\log_2(2p)\rceil.
$$
When $0<\delta<3$, the radius $b^2/2$ is best possible for this center and map. This holds even if one allows a singular lift in the lower bound.

## Construction

Choose any shortest integral representation $G=A^{\mathsf T}A$. By B+ its row count $N$ is at most $65536 n^2\lceil\log_2(2n)\rceil$. Let $\bar Y=A(T^{\mathsf T}T)^{-1}T^{\mathsf T}$. Each column has norm at most $u=n^{11/2}/b^{d-1}$. There is an integral $Y_0$ with $Y_0T=A$, by using only the first digit of each block. The rows of $K$ span the left kernel of $T$, so $\bar Y=Y_0+RK$ for a real $N\times p$ matrix $R$.

Round each entry of $R$ independently to a neighboring integer with its mean unchanged. Denote the rounded matrix by $\widehat R$, and set $Z=\widehat R-R$. Then $Y=Y_0+\widehat R K=\bar Y+ZK$ is integral with $YT=A$. Independence, zero means, and errors bounded by one give
$$
 \|\mathbb E(Z^{\mathsf T}Z)\|_{\rm op}\le N/4,\qquad
 \mathbb E\|Z^{\mathsf T}Z-\mathbb E(Z^{\mathsf T}Z)\|_F^2\le Np^2.
$$
Indeed each entry of the centered Gram matrix has variance at most $N$. Fix an outcome with $\|Z^{\mathsf T}Z\|_{\rm op}\le N/4+p\sqrt N=o(M)$.

Set $D_*=MI_p-Z^{\mathsf T}Z$ and $J=\bar Y^{\mathsf T}\bar Y+\bar Y^{\mathsf T}ZK+K^{\mathsf T}Z^{\mathsf T}\bar Y$. Since every column of $ZK$ has norm at most $(b+1)\sqrt N$, we have $\|J\|_{\max}\le u^2+2u(b+1)\sqrt N=o(1)$. For symmetric $D$ put
$$
 F=Y^{\mathsf T}Y+K^{\mathsf T}DK,\qquad
 F-F_0=J+K^{\mathsf T} E K,\qquad E=D-D_*.
$$

Choose $D$ symmetric integral as follows. Within any ordered pair of blocks, omit the block labels and set $E_{ij}=0$ outside $1\le i,j<d$. The corresponding entry of $F-F_0$ is
$$
 J_{ij}+b^2 E_{ij}-b E_{i-1,j}-b E_{i,j-1}+E_{i-1,j-1}.
$$
Process $i,j<d$ by increasing $i+j$, treating transposed positions together. Changing the current integer $D_{ij}$ by one changes this entry by $b^2$ and leaves previous entries fixed. Choose it to put the entry within $b^2/2$ of zero. Inductively $|E_{ij}|\le1$, since $1/2+(2b+1+\|J\|_{\max})/b^2\le1$ for large $n$. In a last row or column of a block the error is at most $b+1+o(1)$, also within the radius.

Now $\|E\|_{\rm op}\le p$ implies $D\succeq MI_p/2$. Each squared Gram–Schmidt length for the standard basis is at least $M/2$, exceeding $65536p\lceil\log_2(2p)\rceil$. The [sufficient condition](gram-graded-barrier.md) gives an integral representation $D=B^{\mathsf T}B$ with at most $24p\lceil\log_2(2p)\rceil$ rows. Stacking $Y$ over $BK$ gives the required representation of $F$. A kernel vector would satisfy $Kx=0$, hence $x=Tw$ and $0=Yx=Aw$, forcing $x=0$. Conversely, every integral representation of $F$ recovers one of $G$ by right multiplication by $T$.

## Why the half-step is necessary

Let $r=2b+1\le n$. Take the Gram matrix of the following $r$ independent columns in $\mathbb Z^r$, and pad by an identity block.
$$
 u_i=e_i-e_r\quad(1\le i<r),\qquad x=(b/2)(e_1+e_2).
$$
The height is $b^2/2$ and the length is $n$. In every integral representation the first $r-1$ columns have two signed unit entries each. Their supports meet pairwise in exactly one point. Four or more distinct pairwise intersecting two-element sets share a point, since a triangle admits no fourth edge meeting all three. Thus signed row permutations put the first $r-1$ columns in their original form. The inner products then prescribe the last column of this block as $(x+t\mathbf1_r,w)$ for an integer $t$ and extra coordinates $w$. The squared norm requires $rt^2+2bt+\|w\|^2=0$, forcing $t=0$ and $w=0$.

For any integral lift $F=V^{\mathsf T}V$, the column of $VT$ corresponding to $x$ is congruent modulo $b$ to the lowest digit column of that block of $V$. The latter therefore has two entries congruent to $b/2$ and the rest divisible by $b$. Its squared norm is $b^2/2$ modulo $b^2$. The corresponding diagonal entry of $F_0$ is $Mb^2$. This proves the lower bound even with freedom to change the original Gram representation.

## Consequence for unrestricted length

Assume also the [polynomial height reduction](gram-polynomial-reduction.md). Write $B_0(n)$ for the maximum finite length of a positive definite integral matrix in this entrywise neighborhood of $F_0$. Then
$$
 g_{\mathbb Z}(m)\le B_0(21m)+O(m\log(2m)),\qquad B_0(n)\le g_{\mathbb Z}(dn).
$$
Indeed smaller orders can be padded with an identity block. For any fixed $\delta>0$ the radius is less than $n^\delta$ and the entire neighborhood has height less than $n^{2+\delta}$ for sufficiently large $n$. A quadratic length bound on these neighborhoods would settle the general quadratic bound. Both that bound and the exact quadratic height endpoint remain open here.
