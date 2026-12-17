# 整数 Gram 长度的单对数上界

2026 年 12 月 17 日，第三篇研究稿。AI 辅助证明，待独立同行审读及形式化核验。[英文完整证明](../../papers/mq-gram-compression/main.tex) · [初版证明](gram-polynomial-upper.md) · [复核](../../audits/mq-gram-compression/review.md) · [逐行核验](../../audits/mq-gram-compression/adaptive.md)

## 1. 两个命题

整对称矩阵 $G$ 的长度 $\ell(G)$ 是 $G=A^{\mathsf T}A$ 所需的最少整数行数，无表示时为无穷。$g_{\mathbb Z}(m)$ 为可表示正定 $m$ 阶矩阵的长度上确界。固定 $1\le n\le m$，置

$$
 L=\lceil\log_2(2m)\rceil,\quad D_0=65536mL,\quad N=64mL,\quad
 T=m^2D_0,\quad \tau=1/D_0 .
$$

**定理 A+。** 若 $G$ 是 $n$ 阶正定整对称矩阵，且每个非零整数列 $v$ 满足 $v^{\mathsf T}Gv\ge T$，则 $\ell(G)\le24nL$。

**定理 B+。** 对每个已可表示的 $n$ 阶整对称矩阵，包括奇异矩阵，均有 $\ell(G)\le nD_0$。从而

$$
 \boxed{g_{\mathbb Z}(m)\le65536 m^2\lceil\log_2(2m)\rceil.}
$$

证明沿用[初稿](gram-polynomial-upper.md)第 2 至 4 节的原坐标恒等式、进位公式和第 6 节的投影计数。初稿为每个主元都预留最坏情形的进位数，又在完成整个主元时才更新一次权矩阵。本稿的两个改动分别控制所有主元合计需要的位数和每条取整误差的影响。英文稿给出自足推导。

## 2. 对偶基的累计比值

设 $G$ 正定，原格为 $\Lambda$。在对偶格上逐次取正交投影的最短向量并提升成基，正交化长度为 $a_1,\ldots,a_n$。原格用其逆序对偶基，重新记 $G=R^{\mathsf T}R$，$R=DU$，$D=\operatorname{diag}(h_i)$，$U$ 单位上三角，$h_i=1/a_{n+1-i}$。整幺模换基不影响长度。先假定 $a_j^2\le\tau$ 对所有 $j$ 成立，故 $h_i^2\ge D_0$。

令 $M_v=\max_{p\le v}a_p$。每逢此前最大值被严格超过就开始一个新段，第一段从 1 开始。对任一段 $[p,q]$，有 $M_v=a_p$。在第 $p$ 步投影空间内，取第 $p$ 至 $q$ 个基向量的投影生成的子格，维数 $u=q-p+1$，最短长为 $a_p$，余体积为 $\prod_{v=p}^q a_v$。将体积略大于余体积的立方体中两个模格相同的点作差，得 $a_p\le\sqrt u(\prod a_v)^{1/u}$。因此

$$
 \sum_{v=p}^q\log_2(M_v^2/a_v^2)\le u\log_2 u .
$$

逆序后令 $\beta_i=h_i/\min_{j\ge i}h_j$，即 $M_v/a_v$，其中 $v=n+1-i$。各段相加给出

$$
 \sum_i\log_2\beta_i^2\le n\log_2 m,\qquad
 s_i=\lceil\log_2(D_0\beta_i^2)\rceil,\qquad
 \sum_i s_i\le20nL. \tag{1}
$$

最后一步用 $\log_2D_0=16+\log_2m+\log_2L$。故所有输出行数的预算为 $\sum_i(s_i+4)\le24nL$，所有三角取整行的预算为 $\sum_i(2s_i+4)\le N$。这两个数在开始消元前已经固定。

## 3. 用逐行误差控制整个主元

第 $i$ 步整余阵的首列为 $(d,g^{\mathsf T})^{\mathsf T}$。暂设 $h_i^2/2\le d\le h_i^2$。尾部为空时直接用拉格朗日四平方定理。否则按初稿第 4 节取 $B=\lceil d^{1/(2s_i)}\rceil$，以满足 $1+B^2+\cdots+B^{2(r-1)}\le d$ 的最大 $r$ 确定 $p=B^{r-1}$。取 $x=(1,B,\ldots,p,\ldots)^{\mathsf T}$，末四项补足平方和 $d$。有 $r\le s_i$，$d/p^2<(4/3)B^2$。对每个 $j>i$，

$$
 \frac{B^2}{h_j^2}\le
 \frac{4(\beta_i^2 h_j^2)^{1/s_i}}{h_j^2}
 \le \frac4{D_0}(\beta_i^2D_0)^{1/s_i}
 \le\frac8{D_0}. \tag{2}
$$

将 $xg^{\mathsf T}/d$ 逐行三角取整得到 $Y_0$，再从第 $r-1$ 位向第 1 位逐次三角取整修正交叉项，最后直接修正第零位。精确地说，先取 $z=g^{\mathsf T}-x^{\mathsf T}Y_0$，在第 $j$ 位把 $z/B^j$ 取整为 $q_j$，加至对应行，并令 $z\gets z-B^jq_j$，最终剩余 $z$ 加至第零行。所得 $Y$ 满足 $x^{\mathsf T}Y=g^{\mathsf T}$。共需 $r+4+r-1=2r+3$ 次行取整。

记 $Z=Y-xg^{\mathsf T}/d$，前补 $i$ 列零得到 $\widehat Z_i$。三角取整误差形如 $\epsilon U_*$，星号表示第 $i+1$ 位开始的尾块，记 $\eta=(0,\ldots,0,\epsilon D_*^{-1})$。令 $Q$ 叠放所有 $\eta$，先放初始误差行，再按位标递增放校正误差行。实际作出校正选择时仍按位标递减。写 $u=r-1$，$f_j$ 为从零编号的标准列，由初稿式 (5) 得

$$
 \widehat Z_i R^{-1}=P Q,\qquad
 P=\left[I-f_u x^{\mathsf T}/p\ \big|\ (f_j-B f_{j-1})_{j=1}^u\right].
$$

第一块的算子范数至多 $1+\sqrt d/p\le2B$，第二块是两个等距嵌入的线性组合，范数至多 $1+B\le2B$。当 $u=0$ 时第二块为空。因此 $\|P\|_{\rm op}^2\le16B^2$。无论取整选择如何，

$$
 H_i=(\widehat Z_iR^{-1})^{\mathsf T}(\widehat Z_iR^{-1})
 \preceq\sum_{\eta\text{ 属于第 }i\text{ 步}}J_\eta,\qquad
 J_\eta=16B^2\eta^{\mathsf T}\eta. \tag{3}
$$

## 4. 每取整一行就更新权

令 $\widetilde F$ 为已取整各行的 $J_\eta$ 之和。进入一行时给定正定权 $W$，整行共用这个权。在目标行 $w$ 的第 $j$ 位，取 $\theta_j=w_j+\sum_{i<l<j}\epsilon_l U_{lj}$ 的上整或下整，$\epsilon_j$ 为所取数减 $\theta_j$。这就保证 $y-w=\epsilon U_*$。将尚未填的 $\eta$ 坐标暂置零，取使 $\eta W\eta^{\mathsf T}$ 较小的选择。两个选项存在使 $\epsilon_j$ 均值为零、二阶矩至多 $1/4$ 的凸组合，故当步增量至多 $W_{jj}/(4h_j^2)$。由 (2)，

$$
 \operatorname{tr}(W J_\eta)
 \le 4B^2\sum_{j>i}W_{jj}/h_j^2
 \le \frac{32}{D_0}\operatorname{tr}W . \tag{4}
$$

这对任一已知目标行成立，包括由此前所有选择确定的进位目标。

初始 $\widetilde F=0$，$b=1/4$，固定 $\delta=1/(4N)$，每取整一行令 $b$ 加 $\delta$。保持 $\widetilde F\prec bI$ 和 $\Phi_b(\widetilde F)=\operatorname{tr}(bI-\widetilde F)^{-1}\le4m$。在行首取

$$
 C=(b+\delta)I-\widetilde F,\quad
 \Delta=\Phi_b(\widetilde F)-\operatorname{tr}C^{-1},\quad
 W=C^{-1}+C^{-2}/\Delta .
$$

逐特征值相减得 $\Delta\ge\delta\operatorname{tr}C^{-2}>0$，故 $\operatorname{tr}W\le4m+4N\le8N$。由 (4) 有 $\operatorname{tr}(WJ_\eta)\le256N/D_0=1/4$。记 $q=\operatorname{tr}(C^{-1}J_\eta)$，则 $q<1$ 且 $\operatorname{tr}(C^{-2}J_\eta)\le(1-q)\Delta$。对 $C^{-1/2}J_\eta C^{-1/2}$ 用其秩至多一，得到 $\widetilde F+J_\eta\prec(b+\delta)I$ 和

$$
 \Phi_{b+\delta}(\widetilde F+J_\eta)
 =\operatorname{tr}C^{-1}+
 \frac{\operatorname{tr}(C^{-2}J_\eta)}{1-q}
 \le\Phi_b(\widetilde F).
$$

主元完成后，由 (1)、(3) 有 $\sum_{l\le i}H_l\preceq\widetilde F\prec bI\preceq I/2$。实际余阵等于 $G-\sum_{l\le i}\widehat Z_l^{\mathsf T}\widehat Z_l$ 消去前 $i$ 列的 Schur 补，因为第 $l$ 个扣除项在前 $l$ 行列都是零。括号中的矩阵介于 $G/2$ 和 $G$ 之间，故由取极小值，下一主元仍在 $h_{i+1}^2/2$ 与 $h_{i+1}^2$ 之间。首步 $d=h_1^2$。这同时闭合了正定性与行数归纳。所有列完成后撤销整幺模变换，得长度至多 $24nL$。

## 5. 从充分条件到两个定理

对 A+，任意一步投影后的对偶格为 $M$，其空间内的对偶为原格与该空间的交，最短长至少 $\sqrt T$。在维数 $u$ 对 $M,M^*$ 各用一次立方体界，得 $a_i\sqrt T\le u\le m$，所以所有 $a_i^2\le\tau$，充分条件适用。

对 B+，固定 $m$ 归纳。任何秩 $l$ 的一批整数行都能在自身生成格的行基上写出整数坐标，对坐标矩阵的 Gram 作分解后右乘该基即可还原。因此奇异情形直接降维，秩零用空表示。正定时，若充分条件成立，则 $24nL\le nD_0$。否则有 $a_i^2>\tau$。原表示换基后记各行为 $b_l$，则 $v_l=R^{-\mathsf T}b_l^{\mathsf T}$ 属于对偶格，且 $\sum v_lv_l^{\mathsf T}=I$。向第 $i$ 步空间作正交投影 $\Pi$，有

$$
 \sum_l\|\Pi v_l\|^2=n-i+1 .
$$

每个非零投影的平方长大于 $\tau$。原样保留这些投影对应的整数行，至多 $(n-i+1)D_0$ 行。其余行秩至多 $i-1$，由归纳至多再用 $(i-1)D_0$ 行，定理得证。

本稿不使用第二篇下界。若[第二篇下界](mq-near-quadratic.md)也通过独立审查，则 $g_{\mathbb Z}(m)=m^{2+o(1)}$，上下界之比为 $O(\log^3(2m))$。精确增长阶和一般的 $O(m^2)$ 上界仍待解决。
