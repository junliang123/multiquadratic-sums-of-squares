# 整系数线性型平方和的一个近二次上界

2026 年 12 月 17 日，第三篇双对数初稿。更强的单对数版本见[后续主稿](gram-adaptive-upper.md)。AI 辅助推导，待独立同行审读及形式化核验。本文只讨论整数二次型的平方和表示。下列证明不使用项目中的近二次下界或随机支撑假设。[强化版英文源码](../../papers/mq-gram-compression/main.tex) · [反向审读](../../audits/mq-gram-compression/review.md) · [稀疏应用](gram-coded-sparse.md)

## 1. 定理和思路

令 $\ell(G)$ 为在整数上写成 $G=A^{\mathsf T}A$ 所需的最少行数，无表示时记为无穷。$g_{\mathbb Z}(m)$ 为所有可表示的 $m$ 阶正定矩阵的 $\ell$ 的上确界。全文的整矩阵都要求所有条目为整数，尤其非对角项也须为整数。令

$$
 L=\lceil\log_2(2m)\rceil,\qquad s=8L^2,\qquad
 T=4096(s+4)m^3,\qquad \tau=m^2/T,\qquad m\ge1 .
$$

**定理 A（大最小值）。** 若 $1\le n\le m$，对称整矩阵 $G$ 正定且
$\lambda(G)=\min_{0\ne v\in\mathbb Z^n}v^{\mathsf T}Gv\ge T$，则
$\ell(G)\le(s+4)n$。这里不预设可表示性。

**定理 B（一般上界）。** 对 $1\le n\le m$，每个可表示的 $n$ 阶整数 Gram 矩阵，包括退化情形，均满足 $\ell(G)\le n/\tau$。特别地

$$
 \boxed{g_{\mathbb Z}(m)\le4096(8\lceil\log_2(2m)\rceil^2+4)m^2.}
$$

[BCIL 定理 1.1 及命题 5.3、5.4](https://arxiv.org/pdf/1702.08854)给出 $\exp(O(\sqrt m))$ 型的一般上界，并用大最小值情形和降维处理。本文在对偶格上选择一个投影子空间，按一次降低的维数给原表示中的保留行计数。大最小值情形的关键在于用原二次型的固定坐标度量每一步误差，让整消元的额外代价在同一个空间相加。每次先实现第一列，再用少量进位精确修正内积。用逆迹势把各步误差的总算子范数控制在 $1/2$ 内。上界描述存在的行数，不作运行时间保证。

定理 A 和 B 共享同一条充分条件，即对偶格依次正交投影的每个最短长度平方都不超过 $\tau$。定理 A 从大最小值得到这个条件。定理 B 在条件失效时直接使用已有表示降维，详见第 6 节。

## 2. 固定原矩阵的坐标

暂只要求 $G$ 正定。令 $G$ 为欧氏格 $\Lambda$ 某基的 Gram 矩阵。通过整幺模合同重新选基，表示长度不变。对偶格取逐投影最短基，即每一步在先前所选基向量正交补的投影格中取最短非零向量并提升。这是通常的 Korkine–Zolotarev 选基。最短向量本原，可逐步补基。记所得正交化长度为 $a_1,\ldots,a_n$。取这组基的对偶基再逆序作为原格的基，记新 Gram 矩阵仍为 $G$。三角矩阵求逆转置并颠倒行列顺序给出

$$
 G=R^{\mathsf T}R,\qquad R=D U,\qquad D=\operatorname{diag}(h_j),
 \quad U\text{ 为单位上三角},\qquad h_i=1/a_{n+1-i}.
$$

若所有 $a_j^2\le\tau$，或 $\lambda(G)\ge T$，则有下列两个初等界。令 $\alpha=m^{1+\log m}$，$\log$ 为自然对数。则

$$
 h_i^2\ge T/m^2,\qquad h_i/h_j\le\alpha\quad(i<j). \tag{1}
$$

对偶长度条件下第一式直接成立。若改用大最小值条件，对 $a_p$ 所在的 $u=n-p+1$ 维投影格 $M$，其对偶是 $\Lambda$ 与投影空间的交。这由内积定义立即得到。因此 $M^*$ 的最短长至少为 $\sqrt T$。任意 $u$ 维格的最短长不超过 $\sqrt u$ 乘其余体积的 $1/u$ 次幂，取体积稍大于余体积的立方体内两个模格相同的点再取差即可。对 $M,M^*$ 相乘得 $a_p\sqrt T\le u$。

为证第二式，对 $p<q$，考虑从第 $p$ 到第 $q$ 个基向量在第 $p$ 步投影空间中的张成子格。其最短长恰为 $a_p$，余体积为 $\prod_{v=p}^q a_v$。令 $t=q-p$，对该格用立方体界得

$$
 \log(a_p/a_q)\le\frac{t+1}{2t}\log(t+1)
 +\frac1t\sum_{v=p+1}^q\log(a_v/a_q)
 \le H_t\log m ,
$$

其中最后一步对 $t$ 归纳，用 $H_0=0$、$\sum_{j=0}^{t-1} H_j=t(H_t-1)$。代回逆序对偶基即得 (1)。第二个比值界不要求最小值假设。

## 3. 一个不依赖后续余阵的误差坐标

令 $\mathcal S_i(M)$ 为消去原矩阵前 $i-1$ 个坐标的实 Schur 补。$S_i=\mathcal S_i(G)$ 等于 $R_{i:n,i:n}$ 的 Gram。实际第 $i$ 步面对正定整余阵

$$
 A_i=\begin{pmatrix}d&g^{\mathsf T}\\g&C\end{pmatrix}.
$$

取整列 $x$ 和整数矩阵 $Y$ 满足 $x^{\mathsf T}x=d,\ x^{\mathsf T}Y=g^{\mathsf T}$。把 $[x,Y]$ 前补 $i-1$ 个零列作为本次输出，把

$$
 Z=Y-xg^{\mathsf T}/d
$$

前补 $i$ 个零列得到 $\widehat Z_i$。因 $x^{\mathsf T}Z=0$，整数消元的余阵为
$A_{i+1}=C-gg^{\mathsf T}/d-Z^{\mathsf T}Z$。于是只要保持正定，就有精确恒等式

$$
 A_i=\mathcal S_i\left(G-\sum_{a<i}\widehat Z_a^{\mathsf T}\widehat Z_a\right). \tag{2}
$$

首步显然。新减项的前 $i$ 行列全为零，在消去前 $i$ 个坐标前后相减等价，这就完成归纳。定义

$$
 F_i=\sum_{a<i}(\widehat Z_a R^{-1})^{\mathsf T}(\widehat Z_a R^{-1}).
$$

若 $F_i\preceq I/2$，则 (2) 括号内的矩阵夹在 $G/2$ 与 $G$ 之间。实 Schur 补的二次型是对已消去坐标取极小值，故
$S_i/2\preceq A_i\preceq S_i$，特别是

$$
 2\le h_i^2/2\le d\le h_i^2. \tag{3}
$$

以下所有误差坐标均用原来的 $R$。对每个尾部行误差 $e$，前补 $i$ 个零后右乘 $R^{-1}$，其非零区恰为 $e U_*^{-1}D_*^{-1}$，星号表示取下标 $i+1,\ldots,n$ 的主块。

## 4. 精确修正与可选择的误差

**局部引理。** 在 (3) 成立时，给定任意 $n$ 阶对称正定权 $W$，可取至多 $s+4$ 行的 $[x,Y]$ 精确实现 $d,g$，并使

$$
 H=(\widehat Z_i R^{-1})^{\mathsf T}(\widehat Z_i R^{-1}),\qquad
 \operatorname{tr}(WH)\le\frac1{8m}\operatorname{tr}W . \tag{4}
$$

尾部为空时四平方足够，误差为零。以下设 $i<n$。

**进位坐标。** 令 $B=\lceil d^{1/(2s)}\rceil\ge2$。取最大的 $r$ 满足 $\sum_{j=0}^{r-1}B^{2j}\le d$，记 $p=B^{r-1}$、$u=r-1$。有 $1\le r\le s$，且
$d<\sum_{j=0}^{r}B^{2j}\le(4/3)B^2p^2$。把
$(1,B,\ldots,p)$ 作为 $x$ 的开头，余数用拉格朗日四平方定理补齐。全长 $a=r+4$，行标从零开始。

**三角取整。** 给定要取整的实行 $w$，从左到右取整数行 $y$。在第 $j$ 个尾坐标，令 $\theta_j=w_j+\sum_{i<l<j}\epsilon_l U_{lj}$，在 $\theta_j$ 的下整与上整中二选一作为 $y_j$，记 $\epsilon_j=y_j-\theta_j$。那么 $e=y-w=\epsilon U_*$。这两个选择有一个凸组合使 $\epsilon_j$ 的均值为零、二阶矩至多 $1/4$。即使 $w$ 依赖以往的选择，当步性质仍然成立。

**精确校正。** 先把 $xg^{\mathsf T}/d$ 逐行三角取整为 $Y_0$，记初误差为 $E$。应补的整数行为
$z=g^{\mathsf T}-x^{\mathsf T}Y_0=-x^{\mathsf T}E$。令 $f_j$ 为第 $j$ 个标准列。依次对 $j=u,u-1,\ldots,1$，将 $z/B^j$ 三角取整成 $q_j$，误差记 $e'_j$。在 $Y_0$ 的第 $j$ 行加上 $q_j$，并把 $z$ 更新为 $z-B^j q_j=-B^j e'_j$。最后把剩余整数行 $z$ 加到第零行。这样 $x^{\mathsf T}Y=g^{\mathsf T}$，且

$$
 Z=(I_a-f_u x^{\mathsf T}/p)E+
   \sum_{j=1}^u(f_j-B f_{j-1})e'_j. \tag{5}
$$

若 $u=0$ 直接在第零行校正，式 (5) 的和为空。记式 (5) 中所有系数按列拼为 $P$。其列向量在第一次取整前已定。平方 Frobenius 范数满足

$$
 \|P\|_F^2=a-2+d/p^2+(r-1)(1+B^2)\le4(s+4)B^2 . \tag{6}
$$

**逐项控制。** 记 $M=\widehat Z_i R^{-1}$。由三角取整和 (5)，每次标量取整对最终 $M$ 的贡献恰为 $\epsilon_j c e_j^{\mathsf T}/h_j$，其中 $c$ 是 $P$ 的对应列，$e_j$ 此处表示原 $n$ 维空间的第 $j$ 个标准列。维护已选贡献的和 $V$。每次选择使
$\operatorname{tr}(W V^{\mathsf T}V)$ 在加上该贡献后较小的选项。按上面的凸组合取平均，一次增加量至多 $\|c\|^2 W_{jj}/(4h_j^2)$，交叉项消去。这个论证只用当步平均，无需假定各误差独立。遍历完整个 $P$ 得

$$
 \operatorname{tr}(WH)
 \le \tfrac14\|P\|_F^2\sum_{j>i} W_{jj}/h_j^2 .
$$

对 $j>i$，由 (1)、(3) 有

$$
 \frac{B^2}{h_j^2}\le \frac{4(\alpha^2 h_j^2)^{1/s}}{h_j^2}
 \le\frac{4m^2}T\left(\alpha^2 T/m^2\right)^{1/s}
 \le\frac{32m^2}T.
$$

最后一步用 $\log_2\alpha\le L^2$，
$T/m^2\le 2^{16}L^2m$ 及
$2L^2+16+2\log_2 L+\log_2 m\le24L^2$。因此 (4) 左侧至多 $\operatorname{tr}(W)/(128m)$，有余量。局部引理证毕。

## 5. 逆迹控制所有步骤

令 $b=1/4$，每步增量 $\delta=1/(4m)$。进入一步时要求
$F=F_i\prec bI$ 且 $\Phi_b(F)=\operatorname{tr}(bI-F)^{-1}\le4m$。
初值 $F_1=0$ 满足。设

$$
 C=(b+\delta)I-F,\qquad
 \Delta=\Phi_b(F)-\operatorname{tr}C^{-1}
 \ge\delta\operatorname{tr} C^{-2}>0,\qquad
 W=C^{-1}+C^{-2}/\Delta .
$$

上面的不等式按每个特征值作差即得，因而 $\operatorname{tr} W\le4m+1/\delta=8m$。局部引理选出的 $H$ 满足

$$
 q+\operatorname{tr}(C^{-2}H)/\Delta\le1,\qquad
 q=\operatorname{tr}(C^{-1}H).
$$

当 $H\ne0$ 第二项为正，故 $q<1$。零增量时同样成立。令 $J=C^{-1/2}HC^{-1/2}$，则 $0\preceq J\preceq qI$，且
$(I-J)^{-1}-I\preceq J/(1-q)$。从而 $F+H\prec(b+\delta)I$，并有

$$
 \Phi_{b+\delta}(F+H)
 \le\operatorname{tr} C^{-1}
 +\frac{\operatorname{tr}(C^{-2}H)}{1-q}
 \le\Phi_b(F).
$$

这个估计允许 $H$ 有任意秩。由 $n\le m$，全过程 $b\le1/2$，从而 (3) 始终有效。最后一步后剩余零维，拼接全部输出行，再撤销基变换即得定理 A 以及只假设 $a_j^2\le\tau$ 时的同一行数界。逆迹势的背景可参见 [Batson、Spielman、Srivastava](https://arxiv.org/abs/0808.0163)，这里直接证明了所用的矩阵不等式。

## 6. 投影计数与定理 B

固定 $m,s,T,\tau$，对 $0\le n\le m$ 归纳。零维显然。给定整矩阵表示 $A^{\mathsf T}A=G$，先说明一个降秩事实。对任意一组保留待压的整行，若行秩为 $l$，取这些行生成的整数格的行基 $B_0$，把该组写成 $C B_0$。矩阵 $C$ 为整数且列满秩。对 $C^{\mathsf T}C$ 的任一整数分解，右乘 $B_0$ 便给出原组的同长度表示。$l=0$ 时直接删去这一组。若原矩阵奇异，取全体行即可归纳。以下假设 $G$ 正定。

沿用第 2 节的对偶基 $w_1,\ldots,w_n$ 和原格基。对原表示也作相应的整幺模列变换，记变换后第 $l$ 行为 $b_l$，仍写 $G=\sum_l b_l^{\mathsf T}b_l=R^{\mathsf T}R$。令 $v_l=R^{-\mathsf T}b_l^{\mathsf T}$。逐行有 $v_l\in\Lambda^*$，且

$$
 \sum_l v_l v_l^{\mathsf T}=I_n. \tag{7}
$$

若所有 $a_j^2\le\tau$，直接用第 2 至 5 节，行数至多 $(s+4)n\le n/\tau$。否则取任一 $a_i^2>\tau$，令 $\Pi$ 为到 $\operatorname{span}(w_1,\ldots,w_{i-1})^\perp$ 的正交投影。投影后的格中最短非零向量的长度为 $a_i$，而 (7) 给出

$$
 \sum_l\|\Pi v_l\|^2=\operatorname{tr}\Pi=n-i+1.
$$

所有投影非零的行原样保留，至多 $(n-i+1)/\tau$ 行。其余 $v_l$ 位于同一 $i-1$ 维子空间，故相应的整数行秩 $l_0\le i-1$。将上面的降秩事实用于这部分，归纳得到至多 $l_0/\tau$ 行。拼接后撤销列变换，总行数至多
$(n-i+1+l_0)/\tau\le n/\tau$。这就证明了定理 B。

这里计数的是原来给定的整行。正交投影只负责选择要保留哪些行，不作为新的表示。维数减少的数目和投影的秩同时出现，故不需要在每次降维都付出整个 $n/\tau$ 的代价。见[投影检验](../../verification/mq-gram-compression/projection.py)。

## 7. 较弱版本与适用范围

有两个可以拆开复核的备选论证。

* **省去投影计数。** 若 $\lambda(G)<T$，取一个本原整数向量值小于 $T$，并把它补成幺模列基。首列非零的行因平方和小于 $T$ 而不到 $T$ 行。保留它们，对剩余行删去全零首列后归纳。奇异时用本原整核向量。配合定理 A 给出 $nT=O(m^4\log^2(2m))$。
* **省去逆迹势。** 把门槛换为 $mT$，相应的对偶界换为 $\tau/m$。第 4 节的常数估计仍成立，因为 $2L^2+16+2\log_2 L+2\log_2 m\le24L^2$。每步只取 $W=I_n$，迹至多 $n/(128m^2)$，累计至多 $1/128$。配合第 6 节得到 $O(m^3\log^2(2m))$。同时省去两者则得 $O(m^5\log^2(2m))$。三个版本都仍需第 2 至 4 节。

本稿没有确定精确增长阶，也没有证明 $o(m^2)$ 的一般上界。将定理 A 用于稀疏矩阵时，只在高重数方向自身生成的格上使用，详见[稀疏补稿](gram-coded-sparse.md)。有限复算见[误差与势](../../verification/mq-gram-compression/potential.py)及[整消元](../../verification/mq-gram-compression/elimination.py)。
