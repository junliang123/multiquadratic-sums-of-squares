# 一般整数 Gram 长度向多项式高度的归约

第三篇研究稿，2026 年 12 月 17 日。AI 辅助推导，尚待独立同行审读、形式化核验及文献查新。[核格延拓](gram-kernel-extension.md) · [单对数稿](gram-adaptive-upper.md) · [整数提升算例](../../audits/mq-gram-graded/reduction.md) · [维数反查与截取限制](../../audits/mq-gram-graded/cutoff.md) · [英文证明](../../papers/mq-gram-graded/main.tex) · [总复核](../../audits/mq-gram-graded/review.md)

## 1. 主要结论

设 $\ell(G)$ 为用整数行表示 $G$ 所需的最少行数，$g_{\mathbb Z}(m)$ 为可表示的 $m$ 阶正定整矩阵的长度上确界。取

$$
 B(n,H)=\max\bigl\{\ell(G):\ G\text{ 可表示且正定，阶数至多 } n,\ \max_{ij}|G_{ij}|\le H\bigr\}
$$

其中 $n\ge1$ 为整数，$H\ge1$。这是有限集合的最大值。下文 $\log$ 为二进对数，$L_0=\lceil\log(2m)\rceil$。

**定理。** 对充分大的 $m$ 有

$$
 \boxed{\displaystyle
 g_{\mathbb Z}(m)\le B(21m,(21m)^{11})+O(m\log(2m)).}
 \tag{1}
$$

更一般地，固定实数 $\alpha>1/2$，任取 $c>1+(\alpha+4)/(\alpha-1/2)$，有

$$
 g_{\mathbb Z}(m)\le
 B(\lceil cm\rceil,\ \lceil cm\rceil\, m^{2\alpha+8} L_0^8)
 +O_{\alpha,c}(mL_0). \tag{2}
$$

取 $\alpha=3/4,c=21$ 即得 (1)。任给 $\varepsilon>0$，取 $\alpha=1/2+\varepsilon/4$，可将条目上界降到 $m^{10+\varepsilon}$，维数因子依赖于 $\varepsilon$。反向有 $B(n,H)\le g_{\mathbb Z}(n)$，因为可给较小的 Gram 直和补入单位阵，再将任一表示限制回去。

所以证明 $g_{\mathbb Z}(m)=O(m^2)$ 等价于证明 $B(m,m^{11})=O(m^2)$。若只想把现有上界改进到 $O(m^2(1+\log\log(2m)))$，或要证 $o(m^2)$，两边也分别等价。这里的阶数上限很重要。对只研究恰好 $n$ 阶、条目至多 $n^{11}$ 的表述，可用同样的直和补齐。

证明沿用[核格延拓稿](gram-kernel-extension.md)的截取和保护行办法。关键的改变是允许用**任意**短表示替换未保护的部分。即使新行无法由原行分成互不相交的组后逐组带号求和得到，仍能精确补回交叉项。无需预设系数受控的整数变换。第二个改变是控制截取维数和整数修正的二阶矩，使归约中的高度只需一个固定幂次。

## 2. 截取与维数控制

给定任意一个可表示的 $m$ 阶正定整矩阵。由[单对数稿定理 B+](gram-adaptive-upper.md)先取 $G=A^{\mathsf T}A$，其中 $A$ 有 $N\le65536m^2L_0$ 行。这里不使用待证的二次界。记

$$
 P=m^\alpha,\qquad R=m^{\alpha+4}L_0^4 .
$$

在原行坐标空间 $\mathbb R^N$ 中，对有理子空间 $L$ 写 $\mathcal L(L)=L\cap\mathbb Z^N$，$\Delta(L)$ 为这个饱和格的余体积，零维时取一。任一有理空间的 $\Delta$ 至少为一，且 $\Delta(L)=\Delta(L^\perp)$，后者见[核格延拓稿第 2 节](gram-kernel-extension.md)。

从 $L=0$ 开始，反复做以下两步。

1. 在 $K=L^\perp$ 的整数格中，逐次取正交投影最短向量并提升，只取正交化长度不超过 $P$ 的前段。在第一次超过 $P$ 时停止。记已选实张成空间为 $K'$，更新 $L'=(K')^\perp$。新增加的空间 $W=K\cap L'$ 的维数记为 $a$。若 $a>0$，投影格 $\Pi_W\mathcal L(K)$ 最短长大于 $P$，其对偶为 $\Pi_W\mathcal L(L')$。由立方体估计，
   $$
   \Delta(L)/\Delta(L')\ge(P/\sqrt a)^a. \tag{3}
   $$
   选后一个格的逐投影最短基，提升后可延续原有饱和格基。每个新正交化长度至多 $a/P$，因为各投影空间内的对偶均为前一个格与相应空间的交。更新 $L=L', K=K'$。
2. 若像格 $\Pi_K A\mathbb Z^m$ 为零或其最短非零长度至少为 $R$，就停止。否则取一个 $y\in A\mathbb Z^m$，使 $0<\|\Pi_K y\|<R$，将 $y$ 加到 $L$ 的实张成空间，延续饱和格基。此次正交化长度小于 $R$，故余体积至多乘 $R$。回到第一步。

各步的本原性、对偶及余体积公式见[核格延拓稿第 2、3 节](gram-kernel-extension.md)。第二步每次加入一列都会增加 $\dim(L\cap A\mathbb R^m)$，故这样的加入至多有 $m$ 次。终局的 $\mathcal L(K)$ 有正交化长度都至多 $P$ 的基。

**控制一次截取的维数。** 置 $\nu=(\alpha+4)/(\alpha-1/2)$，固定 $C>1+2\nu$。以下证明每步都有 $a\le Cm$。若第一次违反，则此前所有正的 $a$ 都有 $P/\sqrt a\ge m^{\alpha-1/2}/\sqrt C>1$。由 (3)，此前这些维数的总和 $v$ 满足

$$
 1\le\Delta(L)\le R^m\bigl(\sqrt{Cm}/P\bigr)^v,\qquad
 v\le(\nu+o(1))m .
$$

故出现违反之前 $r=\dim L\le(1+\nu+o(1))m$。若此次 $a>Cm$，取 $t=\lfloor Cm\rfloor$ 个坐标组成集合 $I$，使相应标准向量到 $W$ 的正交投影线性无关。可以这样取，因为所有标准向量的投影张成 $W$。在坐标空间 $\mathbb R^I$ 内，$K\cap\mathbb R^I$ 的维数 $s\ge t-r$。其任一非零整数向量投到 $W$ 仍非零，故长度大于 $P$。

另一方面，记 $\pi_I$ 为只保留这些坐标的投影，则

$$
 \Delta(K\cap\mathbb R^I)=\Delta(\pi_I L)\le\Delta(L).
$$

等号在 $\mathbb R^I$ 内使用正交补余体积相等。为证不等式，将 $\mathcal L(L)$ 在 $\pi_I$ 下的核格基补成全格基。对补入的向量先正交投影掉核空间，所得体积为 $\Delta(L)$ 除以核格余体积，至多 $\Delta(L)$。再投到 $\mathbb R^I$ 不增体积且不改变其最终投影，所得格再饱和也只会减小余体积。

立方体估计给出 $K\cap\mathbb R^I$ 的整数格最短长至多

$$
 \sqrt s\,R^{m/s}
 \le m^{1/2+(\alpha+4)/(C-1-\nu)+o(1)}<P .
$$

这里用了 $s\le Cm$ 和 $s\ge(C-1-\nu-o(1))m$。矛盾。故上面的总和估计可用于全过程。终局的饱和基矩阵 $X$ 有 $N$ 行、$r\le(1+\nu+o(1))m\le\lceil cm\rceil$ 列。每个正交化长度都至多 $R$，因为 $a/P\le Cm/P<R$。且 $\Delta(L)\le R^m$。

## 3. 只压缩一个低高度正定矩阵

按[核格延拓稿第 4 节](gram-kernel-extension.md)在 $X$ 中选保护行。先取行列式绝对值最大的 $r$ 行为一个方阵，在其行格的商群中再取极大的子集和互异行族。记保护行矩阵为 $X_0$，行数为 $p$。有

$$
 p\le r+\log\Delta(L)=O_{\alpha,c}(mL_0),\qquad
 X=D X_0,\quad D\in\mathbb Z^{N\times p},\quad
 |D_{ij}|\le1+p .
$$

事实上极大性使每个原行模方阵行格成为带号子集和。最大行列式使每个原行在方阵上的实系数绝对值至多一，扣去带号子集和后这些系数为整数。$r=0$ 时允许保护集和矩阵都为空。由此

$$
 \|D\|_F^2\le Np(1+p)^2=O_{\alpha,c}(m^5 L_0^4). \tag{4}
$$

删去保护行，得矩阵 $X_1$，允许降秩。取其列生成的整数格，在列的原有次序中每遇到秩增加，就对当前实张成空间在**这个列格内部**取饱和，并延续此前基。得到基矩阵 $Z$，有 $s\le r$ 列，且 $X_1=ZB_1$，$B_1$ 为整数矩阵。每个新增正交化长度至多 $R$。原因是删行收缩欧氏范数，因而一列到此前列实张成空间的距离不会增大。秩增加时，一维商格的生成元也不会比该列的投影更长。

从前往后作大小约化，即在每列上从最后一个此前正交化方向往前依次减去整倍基向量，使系数绝对值至多 $1/2$。这不改变正交化长度。于是 $Z$ 每列的平方范数至多 $rR^2$。若 $s>0$，$Z^{\mathsf T}Z$ 是可表示的正定整数矩阵，条目绝对值至多 $\lceil cm\rceil R^2$。取其最短整数表示并右乘相应的新坐标矩阵 $B_1$。若 $s=0$，这部分直接省去。

与 $p$ 个保护行拼接得到 $X'$，满足

$$
 (X')^{\mathsf T}X'=X^{\mathsf T}X,\qquad
 N'=\#\operatorname{rows}(X')\le p+B(\lceil cm\rceil,\lceil cm\rceil R^2).
$$

也有 $N'\le N$，因为 $Z$ 本身已用至多 $N-p$ 行表示。下面只需要上述 Gram 等式和保护行原样出现。

## 4. 允许任意短表示的整数提升

取从 $L$ 到 $L'=\operatorname{im}X'$ 的实等距映射 $T$，由 $TX=X'$ 定义。对任意 $y\in\mathbb Z^N$ 和任意 $u\in(L')^\perp$，置 $a=T\Pi_L y+u$。将证明存在 $y'\in\mathbb Z^{N'}$ 满足

$$
 y'=a+\epsilon,\qquad \epsilon\perp L',\qquad
 \|\epsilon\|=O_{\alpha,c}(m^{\alpha+5/2} L_0^2). \tag{5}
$$

首先将 $a$ 的各坐标独立地取上整或下整，按无偏概率得到 $y_0$，使 $a-y_0$ 的均值为零、协方差至多 $I/4$。差额

$$
 z=X^{\mathsf T}y-(X')^{\mathsf T}y_0=(X')^{\mathsf T}(a-y_0)
$$

是整数向量。由于 $X$ 是 $\mathcal L(L)$ 的基，可补成整数幺模矩阵，故 $X^{\mathsf T}:\mathbb Z^N\to\mathbb Z^r$ 满射。任取整数提升 $w_0$ 使 $X^{\mathsf T}w_0=z$。有

$$
 \Pi_L w_0=T^{-1}\Pi_{L'}(a-y_0).
$$

这是将两边与每个 $X$ 的列作内积的结果。右侧是作用于 $a-y_0$ 的固定收缩，故 $\mathbb E[(\Pi_L w_0)(\Pi_L w_0)^{\mathsf T}]\preceq\Pi_L/4$。

现在给定 $y_0,w_0$。沿 $\mathcal L(K)$ 的上述基从末位往前逐步减去整倍的基向量。每次使用当前正交化系数的无偏上下整，得到 $v\in\mathcal L(K)$。在正交化方向上，最终的系数误差就是该次的取整误差，因为后面只改动更早的基向量。它相对于已经做出的选择条件均值为零、条件二阶矩至多 $1/4$。故不同方向的误差交叉期望为零。由各正交化长度至多 $P$，

$$
 \mathbb E[\Pi_K w_0-v\mid y_0,w_0]=0,\qquad
 \mathbb E[(\Pi_K w_0-v)(\Pi_K w_0-v)^{\mathsf T}\mid y_0,w_0]
 \preceq P^2\Pi_K/4 .
$$

于是 $w=w_0-v$ 仍为整数提升，且 $\mathbb E[ww^{\mathsf T}]\preceq P^2 I/4$，这里 $P\ge1$。将 $D^{\mathsf T} w$ 嵌到新表示的保护行位置，其余位置补零，所得列记为 $c_0$。则

$$
 (X')^{\mathsf T}c_0=X_0^{\mathsf T}D^{\mathsf T}w=z,\qquad
 \mathbb E\|c_0\|^2\le P^2\|D\|_F^2/4 .
$$

取 $y'=y_0+c_0$，误差已与 $L'$ 正交，且

$$
 \mathbb E\|y'-a\|^2\le (N'+P^2\|D\|_F^2)/2.
$$

由 (4) 存在满足 (5) 的选择。整个上界与目标 $u$ 的长度无关。若 $y\in L$ 且 $u=0$，直接取 $Ty$，因为 $y$ 在 $X$ 的列基上有整数坐标。

## 5. 尾部余阵

按[核格延拓稿第 6 节](gram-kernel-extension.md)，在原定义域取幺模基，将 $A$ 变为 $[Y_0,Y_1]$，其中 $Y_0$ 的列在 $L$ 内，$F=\Pi_KY_1$ 的列为剩余像格的一组基。若像为零，直接用 $TA$。否则记像秩为 $q$。像格最短长至少 $R$，对其对偶逐投影取最短基，再取逆序对偶基，可使 $F=Q D_F U$，其中 $Q$ 列正交归一、$U$ 单位上三角、$D_F$ 的每个对角元至少 $R/q$。这是对每个投影格及其对偶各用一次立方体界的结果。

保持 $TY_0$。逐列对 $Y_1$ 应用 (5)，在第 $j$ 列用 $u_j=\sum_{i<j}\epsilon_i U_{ij}$，每次都在 $(L')^\perp$ 中。于是新列为 $T\Pi_LY_1+E U$，其中 $E$ 以 $\epsilon_i$ 为列。由 (5)，

$$
 \|E D_F^{-1}\|_{\rm op}
 \le\sqrt q\, O_{\alpha,c}(m^{\alpha+5/2} L_0^2)\, q/R
 =O_{\alpha,c}(L_0^{-2}) .
$$

故对充分大的 $m$，尾部缺少的 Gram 矩阵为

$$
 H_1=F^{\mathsf T}F-U^{\mathsf T}E^{\mathsf T}EU\succeq F^{\mathsf T}F/2 .
$$

它是新旧两个整数 Gram 矩阵的尾块之差，前块及交叉项已经精确实现。故 $H_1$ 是整矩阵，最小值至少 $R^2/2$。由[单对数稿定理 A+](gram-adaptive-upper.md)，可再用至多 $24mL_0$ 行表示。将这些行前补零列，拼接并撤销原幺模变换，得 (2)。

## 6. 归约的含义

对满足 $m\log(2m)=o(f(m))$ 且 $f(21m)=O(f(m))$ 的正函数，若 $g_{\mathbb Z}(m)/f(m)$ 无界，则由 (1)，$B(21m,(21m)^{11})/f(21m)$ 也无界。对于二次界，若存在长度除以 $m^2$ 趋于无穷的输入序列，也必有这样的正定输入序列，其条目至多为自身阶数的十一次幂，取需要时补齐的阶数即可。

本稿保留了单对数上界作为起点，得到的是系数高度归约。没有证明有限高度输入都满足二次上界，也未给出比单对数稿更小的一般显式行数上界或多项式时间算法。
