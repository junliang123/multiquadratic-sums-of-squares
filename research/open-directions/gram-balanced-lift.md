# 归约到对角元近似相等且列间内积小的整数 Gram 矩阵

第三篇研究补记，2026 年 12 月 17 日。项目内 AI 辅助推导，待独立审读、形式化核验和文献查新。前提是[多项式高度归约式 (1)](gram-polynomial-reduction.md)与[单对数稿定理 B+](gram-adaptive-upper.md)。整数进位行的还原办法来自[按位拆列稿第 2 节](gram-digit-reduction.md)。下文用随机取整平衡低位列，用 Hadamard 矩阵分散高位列之间的内积。

## 1. 结论

对正定整矩阵 $G$，记 $\ell(G)$ 为满足 $A^{\mathsf T}A=G$ 的整数矩阵 $A$ 的最少行数。只在有这样一个表示时讨论长度。$g_{\mathbb Z}(m)$ 是所有可表示的 $m$ 阶正定整矩阵的长度上确界。本文的 $\log$ 用底二，矩阵范数 $\|\cdot\|_{\max}$ 表示条目绝对值的最大值。

固定任意 $\varepsilon>0$ 及 $a>0$，取

$$
 \tau=\min(1/24,\varepsilon/8),\qquad
 d=2+\left\lceil\frac{\max(38,2a+26)}{\varepsilon}\right\rceil .
$$

$n$ 取 $4$ 的幂，置 $s=\sqrt n$，$D=(d+2)n$，$H=D^{2+\varepsilon}/2$。令 $W$ 是 $n$ 阶 Sylvester 矩阵，即从 $(1)$ 开始反复把 $W_0$ 换成
$\left(\begin{smallmatrix}W_0&W_0\\ W_0&-W_0\end{smallmatrix}\right)$。故 $W^{\mathsf T}W=nI_n$，条目均为 $\pm1$。固定实对称矩阵

$$
 K_n=I_{dn}\ \oplus\
 \begin{pmatrix}I_n&-W^{\mathsf T}/s\\-W/s&I_n\end{pmatrix}.
 \tag{1}
$$

**定理。** 对充分大的 $n$，任给可表示、正定、阶数至多 $n$、最大对角元至多 $n^{11}$ 的整矩阵 $G$，存在可表示的 $D$ 阶正定整矩阵 $F$，使 $\ell(G)\le\ell(F)$，且

$$
 \|F/H-K_n\|_{\max}\le n^{-1/2-\tau},\qquad
 \|F/H-K_n\|_{\rm op}\le n^{-\tau},\qquad
 0<\lambda_n(F)\le n^{-a}.
 \tag{2}
$$

这里按从小到大排列特征值。因 $K_n$ 有 $n$ 个零特征值、$dn$ 个一和 $n$ 个二，按极小极大原理，其余特征值分成 $dn$ 个 $H(1+O(n^{-\tau}))$ 和 $n$ 个 $H(2+O(n^{-\tau}))$。对全部坐标有

$$
 |F_{ii}-H|\le H n^{-1/2-\tau},\qquad
 \max_{i\ne j}|F_{ij}|\le H(1+n^{-\tau})/\sqrt n .
$$

特别地，最大对角元小于 $D^{2+\varepsilon}$。任一表示的不同列，归一化后内积绝对值至多 $(1+o(1))/\sqrt n$。所有这些结论同时成立。小内积没有给出整个矩阵的最小特征值下界。

令 $B_*(n)$ 为满足 (2) 的可表示正定整矩阵 $F$ 的最大长度。只需对充分大的 $n=4^u$ 取这个最大值。对任意充分大的 $m$，取不小于 $21m$ 的最小的 $4$ 的幂 $n$，则

$$
 g_{\mathbb Z}(m)\le B_*(n)+O(m\log(2m)),\qquad
 B_*(n)\le g_{\mathbb Z}(D).
 \tag{3}
$$

第一式来自多项式高度归约式 (1) 与本定理，第二式来自定义。因 $21m\le n<84m$，对固定的 $\varepsilon,a$，一般 $O(m^2)$ 上界等价于 $B_*(n)=O_{\varepsilon,a}(D^2)$。同理可将两边同时换成小于二次量级的 $o(m^2)$ 和 $o(D^2)$，或同时换成带一个双对数因子的二次上界。

## 2. 列坐标和精确还原

先用单位阵直和把输入补到 $n$ 阶，仍记作 $G$。对新矩阵的任何表示，限制到原来的列就给出原输入的一份表示。由单对数稿 B+，可取

$$
 G=A^{\mathsf T}A,\qquad
 A\in\mathbb Z^{N\times n},\qquad N\le65536n^2\lceil\log(2n)\rceil .
$$

取 $b=\lceil n^{\varepsilon/4}\rceil$。新矩阵的前 $dn$ 列按每个原坐标各分一组 $d$ 列，称为低位。其余两组各有 $n$ 列，称为第一、第二高位。定义整数还原矩阵

$$
 v=(1,b,\ldots,b^{d-1})^{\mathsf T},\qquad
 T=\begin{pmatrix} I_n\otimes v\\ s b^d I_n\\ b^d W\end{pmatrix}
 \in\mathbb Z^{D\times n}.
 \tag{4}
$$

我们构造一个整数矩阵 $Z$。它的前 $N$ 行只有低位有条目，记这部分为 $Y$，满足 $Y(I_n\otimes v)=A$。后面的行都满足 $zT=0$，并张成这个行空间 $\ker T^{\mathsf T}$。因此 $ZT$ 是 $A$ 下补零行，且 $Z$ 满列秩。事实上 $Zx=0$ 先给出 $x=Tu$，再给出 $Au=0$，从而 $u=0$。于是 $F=Z^{\mathsf T}Z$ 正定，且任意整数表示 $F=V^{\mathsf T}V$ 都使 $VT$ 表示 $G$。这里既不要求 $Y$ 满列秩，也不要求其某个低位子块非奇异。

此外，$T^{\mathsf T}T\succeq2n b^{2d} I_n$，而 $\|G\|_{\rm op}\le\operatorname{tr}G\le n^{12}$。在 $\operatorname{im}T$ 上取 Rayleigh 商得到

$$
 \lambda_n(F)\le n^{11}/(2b^{2d})\le n^{-a}.
 \tag{5}
$$

本估计直接使用 $T^{\mathsf T}FT=G$，不从 (1) 的谱近似估计微小的特征值。

## 3. 低位的独立取整

用 $e_j$ 记相应维数的标准列。令 $C$ 是 $(d-1)\times d$ 矩阵，行依次为 $b e_j^{\mathsf T}-e_{j+1}^{\mathsf T}$，$1\le j<d$。其行在实数上张成 $v^\perp$，且 $\|C\|_{\rm op}\le b+1$。

对 $A$ 的每个条目 $x$，先取任一整数行 $y_0$ 满足 $y_0v=x$，例如 $(x,0,\ldots,0)$。再令

$$
 \bar y=(0,\ldots,0,x/b^{d-1}),\qquad
 y_0+zC=\bar y .
$$

这个实数行 $z$ 存在，因为 $\bar yv=x$。由 $|x|\le n^{11/2}$ 和 $d$ 的选择，$\|\bar y\|\le n^{-4}$。

对 $z$ 的每个实坐标 $u$，记 $\theta=u-\lfloor u\rfloor$。先以概率 $\theta$ 取 $\lfloor u\rfloor+1$，其余情况取 $\lfloor u\rfloor$。随后再独立地加上一个取值 $1,-1,0$ 的整数，前两种取值的概率各为 $(1-\theta(1-\theta))/2$，第三种的概率为 $\theta(1-\theta)$。所得整数的期望为 $u$，方差恰为一，且离 $u$ 至多二。即使 $u$ 本身是整数，也使用这条规则。

所有坐标和所有条目分别独立作此选择。将结果写成 $z^*$，置

$$
 y=y_0+z^*C=\bar y+(z^*-z)C .
$$

于是 $y$ 是整数行，$yv=x$，且 $\mathbb E y=\bar y$，$\mathbb E[(y-\bar y)^{\mathsf T}(y-\bar y)]=C^{\mathsf T}C$。把这些行依原坐标和行号拼成 $Y$，其均值矩阵记为 $\bar Y$。同一个 $d$ 列组内部允许有相关性。不同组间的中心化项独立，故

$$
 \mathbb E(Y^{\mathsf T}Y)
 =N(I_n\otimes C^{\mathsf T}C)+\bar Y^{\mathsf T}\bar Y,
 \qquad
 \|\bar Y^{\mathsf T}\bar Y\|_{\rm op}\le Nn\cdot n^{-8}.
 \tag{6}
$$

**同时控制两种误差。** 置 $E=Y^{\mathsf T}Y-\mathbb E(Y^{\mathsf T}Y)$。每个条目是 $N$ 个独立中心化实变量的和，因 $|y_j|\le n^{-4}+2(b+1)$，每个变量的绝对值为 $O(b^2)$。六次幂展开后，任何只出现一次的行号都会使该项期望为零。剩余项至多涉及三个不同的行号，所以

$$
 \mathbb E|E_{ij}|^6=O(N^3b^{12}),\qquad
 \mathbb E\|E\|_F^2=O_d(n^2 N b^4).
$$

对第一式逐项用 Markov 不等式并取并集，对第二式直接用 Markov 不等式。则

$$
 \Pr(\|E\|_{\max}>b^2 n^{17/12})
 =O_d(n^{-1/2}\log^3(2n)),\qquad
 \Pr(\|E\|_F>n^{2+3\varepsilon/4})
 =O_d(n^{-\varepsilon/2}\log(2n)).
$$

这两项都趋零，故可以固定一个同时符合两个上界的 $Y$。利用 $\|E\|_{\rm op}\le\|E\|_F$ 和 (6)，得到

$$
 \begin{split}
 \|Y^{\mathsf T}Y-N(I_n\otimes C^{\mathsf T}C)\|_{\max}
 &=o(H n^{-1/2-\tau}),\\
 \|Y^{\mathsf T}Y-N(I_n\otimes C^{\mathsf T}C)\|_{\rm op}
 &=o(H n^{-\tau}).
 \end{split} \tag{7}
$$

其中第一式的幂次余量为 $1/12+\varepsilon/2-\tau$，第二式为 $\varepsilon/4-\tau$。此后不再使用随机性。

## 4. 用整数进位行补足低位

对每个原坐标，在该坐标的 $d$ 个低位及相应的一个第一高位上取 $d$ 条整数行

$$
 [L,-e_d],\qquad
 L=\begin{pmatrix}C\\ s b\,e_d^{\mathsf T}\end{pmatrix}.
$$

最后一行为 $s b\,e_d^{\mathsf T}$ 配上高位系数 $-1$，因此与其余各行一样都使 (4) 还原为零。$L$ 是可逆上三角矩阵，$\|L\|_{\rm op}=O(sb)$。定义

$$
 S=(H I_d-N C^{\mathsf T}C)^{1/2},\qquad B=S L^{-1}.
$$

这里用正定平方根。因 $N(b+1)^2/H=O(n^{-\varepsilon/2}\log(2n))=o(1)$，对充分大的 $n$ 有 $H I_d/2\preceq S^2\preceq H I_d$。即使 $C^{\mathsf T}C$ 奇异，或实际的低位 Gram 降秩，这个平方根仍正定。我们补的是 (6) 中已知的协方差项与目标之差，均值项和偏差已由 (7) 控制。

若允许实数行，左乘 $B$ 后的低位块为 $BL=S$，恰好补足所需的 Gram。实际取 $\widehat B$ 为 $B$ 的逐项最近整数，使用 $\widehat B[L,-e_d]$ 作为新增行。这样每行仍严格满足核关系。记

$$
 J=\widehat B L=S+E_0,\qquad t=\widehat B e_d .
$$

由 $\|\widehat B-B\|_{\rm op}\le d/2$，

$$
 \|E_0\|_{\rm op}=O_d(sb)=o(\sqrt H),\qquad
 \|J^{\mathsf T}J-S^2\|_{\rm op}
 =O_d(\sqrt H\,s b)=o(H n^{-1/2-\tau}).
 \tag{8}
$$

最后的相对误差为 $O_d(n^{-1/2-\varepsilon/4})$。又因 $S$ 的最小奇异值至少 $\sqrt{H/2}$，$J$ 及 $\widehat B$ 都可逆，整数取整不会损失这 $d$ 条核行的独立性。

还需控制这些行在第一高位的贡献。解 $Lx=e_d$ 得 $x_d=1/(sb)$、$x_j=x_{j+1}/b$，故

$$
 \|L^{-1}e_d\|\le 2/(sb),\qquad
 \|t\|=O_d(\sqrt H/(sb)+1).
$$

所以 $\|J^{\mathsf T}t\|=O_d(H/(sb)+\sqrt H)$，$\|t\|^2=O_d(H/(sb)^2+1)$，两者都为 $o(Hn^{-1/2-\tau})$。各个原坐标对应的这类块支撑互不相交，合起来取算子范数时只取最大值，不再乘以 $n$。结合 (7)、(8)，第一批 $N$ 行与本节 $dn$ 行的 Gram 总和为

$$
 H(I_{dn}\oplus 0_{2n})+E_1,\qquad
 \|E_1\|_{\max}=o(H n^{-1/2-\tau}),\quad
 \|E_1\|_{\rm op}=o(H n^{-\tau}).
 \tag{9}
$$

## 5. 高位的补行和总秩

取 $k$ 为最接近 $\sqrt{H/n}$ 的整数，在两组高位上添加 $n$ 行

$$
 k[W,-sI_n].
$$

由 $W(s b^d I_n)=s(b^d W)$，它们也在还原矩阵的左核中。其高位 Gram 恰为

$$
 n k^2
 \begin{pmatrix}I_n&-W^{\mathsf T}/s\\-W/s&I_n\end{pmatrix},
 \qquad
 |nk^2-H|=O(\sqrt{nH}+n)=o(Hn^{-1/2-\tau}).
 \tag{10}
$$

括号内的算子范数为二。将 (9) 与 (10) 相加得到 (2) 的前两项。高位行在第二高位上给出非奇异块 $-ksI_n$，第 4 节的行在全部低位上给出非奇异块 $I_n\otimes J$。故两批补行共 $(d+1)n=D-n$ 行线性无关。它们张成 $\ker T^{\mathsf T}$，第 2 节所需的秩条件成立，式 (5) 也随之适用。全部构造只用了 $N+(d+1)n$ 行来给出 $F$ 的一份表示。最终归约按 $\ell(F)$ 计行数，补行无需额外再计。

## 6. 范围

只要固定 $\varepsilon,a$，就可以把问题限制在 (1) 附近的矩阵。输入的条件数仍可能很大。举例说，(2) 强制至少 $n$ 个特征值不超过 $n^{-a}$，而每个坐标方向的平方长都接近 $H$。只看固定个数坐标上的主子阵看不到这一现象。由条目界，任取 $o(\sqrt n)$ 个坐标，其主子阵除以 $H$ 后与相应单位阵之差的算子范数都趋零。

在 $D=(d+2)n$ 且保留上述小特征值要求时，非对角元相对高度的幂次 $n^{-1/2}$ 已不能进一步降低。事实上，只假设各对角元一致为 $H(1+o(1))$ 及 $\lambda_n(F)\le n^{-a}$，就有

$$
 \|F/H-I_D\|_F^2\ge n(1-n^{-a}/H)^2.
$$

对角项只贡献 $o(n)$，故某个非对角元绝对值至少为 $(1-o(1))H\sqrt{n/(D(D-1))}$。这一比较固定了小特征值的个数，不涉及所有可能的高度归约。

本稿没有给出一般二次长度上界。这里的 $d$ 随 $\varepsilon$ 和 $a$ 选定，不能令 $\varepsilon$ 趋零后仍沿用固定的扩维倍数。逐行还原方式仍受[按位拆列稿第 4 节的计数下界](gram-digit-reduction.md)限制。

## 7. 进一步归约到一个固定的奇异整数模板附近

前六节的平衡定理不依赖[固定模板稿](gram-fixed-template.md)。本节单独使用该稿的定理 1，在同一组输入上同时得到平衡和逐项小扰动。半径下界另用该稿第 5 节。本节使用第 4、5 节的补行公式，不需要再做第 3 节的六阶矩估计。

固定 $\delta=\varepsilon>0$ 和 $a>0$。本节把 $d$ 取为满足下式的任一固定整数

$$
 d\ge\max\left(
 2+\left\lceil\frac{\max(38,2a+26)}{\delta}\right\rceil,\quad
 1+\left\lceil\frac{36+3\delta}{\delta}\right\rceil
 \right).
$$

沿用 $n=4^u$、$D=(d+2)n$、$s=\sqrt n$、$H=D^{2+\delta}/2$ 及第 1 节的 $\tau,K_n$。本节另取

$$
 b=2\left\lceil n^{\delta/3}/2\right\rceil,\qquad M=\lceil n^{1+\delta/8}\rceil^2 .
$$

式 (4) 及矩阵 $v,C,L$ 均使用这里的 $b$。有 $b^{d-1}\ge n^{12+\delta}$。固定模板中的逐项最近整数统一在平局时取较小值。

**加强结论。** 对每个充分大的 $n$，有一个只依赖上述参数的 $D$ 阶半正定整数 Gram 矩阵 $F_0$，使

$$
 \ker F_0=\operatorname{im}T,\qquad
 \operatorname{rank}F_0=(d+1)n,\qquad
 \ell(F_0)\le 2dn.
$$

这里把最少整数行数的定义也用于半正定矩阵。对第 1 节的每个输入 $G$，均可取一个满足 (2) 且 $\ell(G)\le\ell(F)$ 的可表示正定整数 $F$，使

$$
 F-F_0=\Delta\oplus 0_{2n},\qquad
 \|\Delta\|_{\max}\le b^2/2.
 \tag{11}
$$

因此与两组高位有关的所有条目都完全固定。模板本身也满足 (2) 的前两项平衡估计。对 (3) 中的最大值，还可同时要求 (11)。在 $0<\delta<3$ 时，对这里固定的 $F_0,T$，半径 $b^2/2$ 精确最优。

**低位输入。** 仍把 $G$ 补到 $n$ 阶。令 $K_0=I_n\otimes C$，$T_0=I_n\otimes v$。由固定模板稿，存在可表示正定整数矩阵 $F_{\rm low}$，满足

$$
 T_0^{\mathsf T}F_{\rm low}T_0=G,\qquad
 F_{\rm low}=M K_0^{\mathsf T}K_0+\Delta,\qquad
 \|\Delta\|_{\max}\le b^2/2 .
$$

这一步负责把依赖原输入的部分限制到小范围。低位模板 $M K_0^{\mathsf T}K_0$ 用 $\sqrt M K_0$ 的 $(d-1)n$ 个整数行表示。

**固定补行。** 在第 4 节把 $S$ 换成

$$
 S=(H I_d-M C^{\mathsf T}C)^{1/2}.
$$

因为 $M(b+1)^2/H=O_d(n^{-\delta/12})=o(1)$，仍有 $H I_d/2\preceq S^2\preceq H I_d$。逐项取整 $S L^{-1}$ 得 $\widehat B$，对每个原坐标添加 $\widehat B[L,-e_d]$ 的 $d$ 行，再按第 5 节在高位添加 $k[W,-sI_n]$。将这 $(d+1)n$ 行组成矩阵 $Q$，其每个条目都与输入 $G$ 无关。定义

$$
 \begin{split}
 F_0&=(M K_0^{\mathsf T}K_0\oplus 0_{2n})+Q^{\mathsf T}Q,\\
 F&=(F_{\rm low}\oplus 0_{2n})+Q^{\mathsf T}Q .
 \end{split}
$$

两者都是整数 Gram，且差恰为 (11)。由 $K_0T_0=0$ 和 $QT=0$，有 $F_0T=0$ 及 $T^{\mathsf T}FT=G$。

**平衡、秩和还原。** 置 $J=\widehat B L$、$t=\widehat B e_d$。仍有 $\|J-S\|_{\rm op}=O_d(sb)=o(\sqrt H)$，故 $J$ 可逆。第 4 节各块的相对误差依次为

$$
 \frac{\|J^{\mathsf T}J-S^2\|_{\rm op}}H=O_d(n^{-1/2-\delta/6}),\qquad
 \frac{\|J^{\mathsf T}t\|}H=O_d(n^{-1/2-\delta/3}),\qquad
 \frac{\|t\|^2}H=O_d(n^{-1-2\delta/3}).
$$

这里第一项来自 $sb/\sqrt H$，第二、三项来自 $\|L^{-1}e_d\|\le2/(sb)$。由于 $S^2+M C^{\mathsf T}C=H I_d$，所有低位主项精确相加。支撑互不相交的各块仍只取最大算子误差。由 (10)，高位的相对误差为 $O_d(n^{-1/2-\delta/2})$。再用

$$
 \|\Delta\|_{\rm op}/H
 \le dn\|\Delta\|_{\max}/H
 =O_d(n^{-1-\delta/3}),
$$

可知 $F_0/H$ 和 $F/H$ 到 $K_n$ 的算子范数距离甚至都为 $o(n^{-1/2-\tau})$，于是 (2) 的前两项成立。

矩阵 $Q$ 的低位块和第二高位块分别提供 $dn$ 和 $n$ 个独立行，故 $\ker Q=\operatorname{im}T$。因此 $\ker F_0=\operatorname{im}T$，且 $F_0$ 由 $(d-1)n+(d+1)n$ 行表示。若 $Fx=0$，由半正定性先得 $Qx=0$，于是 $x=Tu$，再由 $u^{\mathsf T}Gu=0$ 得 $u=0$，故 $x=0$。式 (5) 用本节的 $b,d$ 仍成立，给出 (2) 的最后一项。最后，$F$ 的任何整数表示右乘 $T$ 都还原 $G$。对已补到 $n$ 阶的 $G$，固定模板稿定理 1 还给出

$$
 \ell(G)\le\ell(F)\le
 \ell(G)+24(d-1)n\lceil\log(2(d-1)n)\rceil+(d+1)n,
$$

因为补行矩阵 $Q$ 有 $(d+1)n$ 行。

**半径下界。** 另设 $0<\delta<3$，则 $r=2b+1\le n$ 对充分大的 $n$ 成立。取[固定模板稿第 5 节](gram-fixed-template.md)的输入，用 $e_i-e_r$（$1\le i<r$）及 $x=(b/2)(e_1+e_2)$ 的 Gram 直和单位阵补到 $n$ 阶。该节证明了在任一整数表示中，对应 $x$ 的列都恰有两个非零坐标，绝对值为 $b/2$。对于任一可表示的 $F=V^{\mathsf T}V$ 满足 $T^{\mathsf T}FT=G$，由于两组高位在 (4) 中的系数全是 $b$ 的倍数，$VT$ 的这列模 $b$ 仍等于 $V$ 的相应最低位列。其平方长模 $b^2$ 等于 $b^2/2$，这里使用 $b$ 偶及 $(b/2+jb)^2\equiv b^2/4\pmod{b^2}$。另一方面，$F_0$ 给出的表示中每条整数行 $z$ 都满足 $zT=0$，所以每个最低位系数都是 $b$ 的倍数，最低位对角元都被 $b^2$ 整除。于是 $\|F-F_0\|_{\max}\ge b^2/2$。下界没有要求高位条目固定，也没有要求 $F$ 正定。本节对 $\delta\ge3$ 只给出上界。
