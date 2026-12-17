# 对偶最短基消元中的归一化误差下界

2026 年 12 月 17 日，第三篇补注。AI 辅助推导，尚待独立审读和形式化核验。[一般上界](gram-adaptive-upper.md) · [原坐标下的计数](gram-block-obstruction.md) · [复核](../../audits/mq-gram-compression/normalized.md) · [Schur 补的有限检验](../../verification/mq-gram-compression/schur.py)

## 1. 结论

固定正整数 $Q$，取 $d=Qt\ge2^{16}$、$D=\log_2 d$、$t\ge32bD$，其中 $b,t$ 为正整数，令 $m=b+t$。存在可表示的正定整矩阵

$$
 G=\begin{pmatrix} dI_b & A\\ A^{\mathsf T} & C\end{pmatrix},
 \qquad S=C-A^{\mathsf T}A/d,\qquad 64dI\preceq S\preceq145dI ,
$$

有如下性质。

1. 原格最小平方长为 $d$。对偶格每次在先前选取向量的正交补上取投影格最短向量并提升，再在原格取逆序对偶基。无论如何处理并列最短或提升，原格的前 $b$ 列生成的整数格恰为最初的主列格。若再作通常的尺寸约化，则这组主列只相差带符号置换。所有正交化平方长 $h_j^2\ge d$。
2. 在这种基中，记主块为 $M$，交叉块与 Schur 补仍记为 $A,S$。设整数行块 $[X,Y]$ 精确实现前 $b$ 列，即 $X^{\mathsf T}X=M$、$X^{\mathsf T}Y=A$。令 $Z=Y-XM^{-1}A$。无论该块能否延拓为完整表示，归一化代价满足

$$
 \mathcal E=\operatorname{tr}(S^{-1}Z^{\mathsf T}Z)>
 \frac{bD}{512\cdot145Q}. \tag{1}
$$

存在可延拓的选择使 $Z^{\mathsf T}Z\preceq S/2$ 且 $\mathcal E=O(bD)$。任意完整表示中，在前 $b$ 列有非零项的行数大于 $b+bD/(512\cdot145Q)$，也有一个完整表示使这一行数至多 $b(D/2+5)$。

3. 按[主稿](gram-adaptive-upper.md)的逐列消元，允许任意选择实现整数交叉项的方法。若做完前 $b$ 列时实际累计归一化误差 $F=\sum_{i\le b}H_i\prec I$，则 $\operatorname{tr}F\ge\mathcal E$，这里的 $\mathcal E$ 取这 $b$ 步输出堆成的行块。

对每个固定 $Q$，平均到一个主元必须承担 $\Omega_Q(\log m)$ 的归一化迹。取 $b=1$ 已可排除单主元的常数迹预算。取 $b=\lfloor t/(32D)\rfloor$ 时这一限制作用于约 $m/\log m$ 个连续主元。因为 $d/m\to Q$，可让所有 $h_j^2$ 超过任意预给常数乘 $m$。该例本身有线性行数的表示，尚不能排除 $g_{\mathbb Z}(m)=O(m^2)$。

## 2. 同时控制目标难度与 Schur 补

按[正交主元块命题](gram-block-obstruction.md)第 1 至 3 节，选一张 $b\times t$ 的整数目标表 $A$，使每种整数实现的原坐标误差都有

$$
 \|Y-XA/d\|_F^2>tbD/512. \tag{2}
$$

下面对任意这样的目标构造一个实现 $[X_0,Y_0]$，记误差为 $Z_0$。目的在于同时控制 $\|Z_0\|_{\rm op}^2$，以免 (2) 在乘上 $S^{-1}$ 后失效。

每个主列占不交的行段。取 $r$ 最大使 $\sum_{j=0}^{r-1}4^j\le d$，令 $p=2^{r-1}$。主列在本行段的向量 $x$ 以前 $r$ 个二的幂 $1,\ldots,p$ 开始，末四项补足平方和 $d$。于是 $r\le1+D/2$，$d/p^2<16/3$。对目标表的相应行 $g$，按[初稿式 (5)](gram-polynomial-upper.md)取 $B=2$，所有尾坐标用原坐标直接取整。具体地，先对 $xg/d$ 逐行取整为 $Y'$，再对差额 $z=g-x^{\mathsf T}Y'$ 从高位到低位修正。在第 $j$ 位将 $z/2^j$ 取整为 $q_j$，加到对应行并从 $z$ 扣去 $2^jq_j$。最后剩余 $z$ 加到第零行。

把初始及修正误差行依公式顺序叠成 $E_0$。在此段上输出误差为 $P E_0$，其中 $u=r-1$，从零编号，

$$
 P=\left[I-f_u x^{\mathsf T}/p\ \big|\ (f_j-2f_{j-1})_{j=1}^{u}\right].
$$

在 $f_u$ 方向第一块为零，对 $v\perp f_u$，像的平方长为 $\|v\|^2+|x^{\mathsf T}v|^2/p^2\le(d/p^2)\|v\|^2$。第二块范数至多 $3$。故 $\|P\|_{\rm op}^2\le d/p^2+9<16$。各段合用同一估计，令 $E$ 为所有取整误差行组成的矩阵，则 $Z_0^{\mathsf T}Z_0\preceq16E^{\mathsf T}E$。

共有 $b(2r+3)\le b(D+5)\le t$ 条取整误差行。在实际选择顺序下，逐行保持 $K=\sum_\epsilon\epsilon^{\mathsf T}\epsilon/(8t)$ 的逆迹势。初值 $K=0$，门槛从 $1/4$ 开始，每行增加 $1/(4t)$。如[单对数稿第 4 节](gram-adaptive-upper.md)，每行开头的正定权 $W$ 满足 $\operatorname{tr}W\le8t$。逐坐标选上下整，使 $\epsilon W\epsilon^{\mathsf T}\le\operatorname{tr}W/4$，故本行增量的加权迹至多 $1/4$。该节的秩一逆矩阵公式即保证更新后逆迹势不增。这一论证只需每行开始前目标已知，适用于进位修正。最后 $K\preceq I/2$，给出

$$
 E^{\mathsf T}E\preceq4tI,\qquad Z_0^{\mathsf T}Z_0\preceq64tI.
$$

取 $c=\lceil8\sqrt d\rceil$，用下列矩阵定义 $G$，

$$
 B=\begin{pmatrix}X_0&Y_0\\0&cI_t\end{pmatrix},\qquad G=B^{\mathsf T}B .
$$

则 $S=c^2I_t+Z_0^{\mathsf T}Z_0$，下界为 $64dI$，上界由 $c^2\le81d$、$t\le d$ 得到。并且 $Z_0^{\mathsf T}Z_0\preceq S/2$。$B$ 的行数至多 $t+b(D/2+5)\le2t$。

## 3. 哪些换基能保留代价

原格任一向量的平方长可写为

$$
 d\|v+Aw/d\|^2+w^{\mathsf T}Sw,\qquad v\in\mathbb Z^b,\quad w\in\mathbb Z^t.
$$

最短非零向量恰为前 $b$ 个标准列及其负向量。对偶格在相应对偶坐标 $(u,z)$ 下的平方长为

$$
 \|u\|^2/d+
 (z-A^{\mathsf T}u/d)^{\mathsf T}S^{-1}(z-A^{\mathsf T}u/d).
$$

在湮灭这 $b$ 个主列的子空间 $u=0$ 内，每个尾部标准向量的平方长至多 $1/(64d)$。向其中已选向量的正交补投影时，只要还未张满该子空间，至少一个这样的标准向量投影非零，且长度不会变大。任何 $u\ne0$ 的向量，在投掉这个子空间的任何一部分后，平方长仍至少 $1/d$。故前 $t$ 次只选 $u=0$ 的向量。该子空间投完后，投影格为正交的 $d^{-1/2}\mathbb Z^b$。后 $b$ 个正交化方向只有带符号置换的自由度，提升可加先前的主方向及尾方向。

这里有一个基选择细节。若在**后 $b$ 次提升时允许任意增加先前已选的主方向**，则原格前 $b$ 列可以再带一个整幺模三角剪切，其张成的整数子格仍完全相同。若对正交的主方向作通常的尺寸约化，可消去这些整数倍，得到带符号置换。以下论证保留所有提升的自由度。

确切地说，原格逆序对偶基的前 $b$ 列都与已选的前 $t$ 个对偶基向量正交，故属于主列空间。它们是整格基的一部分，所生成子格饱和，故生成整个主列格。于是换基矩阵可写为

$$
 T=\begin{pmatrix}V&W\\0&U\end{pmatrix},\quad
 V\in{\rm GL}_b(\mathbb Z),\quad U\in{\rm GL}_t(\mathbb Z).
$$

主块变为 $M'=V^{\mathsf T}(dI_b)V$，交叉项为 $A'=V^{\mathsf T}(dW+AU)$。一批实现行同步变为 $X'=XV,\ Y'=XW+YU$，有

$$
 S'=U^{\mathsf T}S U,\qquad Z'=Y'-X'(M')^{-1}A'=ZU .
$$

因此 $\operatorname{tr}((S')^{-1}(Z')^{\mathsf T}Z')=\mathcal E$。逆变换仍是整数变换。任何新基中的部分实现都可带回原坐标，且主列非零行集合不变。归一化代价随同一实现换基保持，不同实现的数值可以不同。各 $h_j^2$ 是相应对偶正交化平方长的倒数，故全部至少为 $d$。

## 4. 归一化迹和主列支撑

由 (2) 和 $S\preceq145dI$ 得 (1)。第 2 节的部分实现用至多 $b(D/2+5)$ 行，且归一化误差矩阵 $S^{-1/2}Z_0^{\mathsf T}Z_0S^{-1/2}$ 特征值至多 $1/2$，故迹为 $O(bD)$。

对任一完整表示，只保留主列非零的行，记其数为 $l$。余行只对尾部 Gram 有贡献，故 $Z^{\mathsf T}Z\preceq S$。又因 $X^{\mathsf T}Z=0$，有 $\operatorname{rank}Z\le l-b$。归一化误差矩阵的特征值至多为一，故 $\mathcal E\le l-b$。若误把完整表示的全部行都算入 $Z$，就有 $Z^{\mathsf T}Z=S$，迹恒为 $t$，不能据此估计主列支撑。

## 5. 逐列实现也必须承担这项代价

在选定的基中写 $G=R^{\mathsf T}R$，$R$ 上三角，尾部主块为 $R_2$，故 $S=R_2^{\mathsf T}R_2$。以下 $S$ 等记号取当前基中的值。按[初稿第 3 节](gram-polynomial-upper.md)逐列完成前 $b$ 个主元。将输出行堆成 $[X,Y]$，它们实现整个主列块与交叉项。实际余阵是 $S-Z^{\mathsf T}Z$，也等于 $R^{\mathsf T}(I-F)R$ 消去前 $b$ 列的 Schur 补。对前 $b$ 个实坐标取极小值，得

$$
 R_2^{-\mathsf T} Z^{\mathsf T}Z R_2^{-1}
 =F_{22}+F_{21}(I-F_{11})^{-1}F_{12} .
$$

因为 $0\preceq F\prec I$，由 $F^2\preceq F$ 的左上块有 $F_{12}F_{21}\preceq F_{11}(I-F_{11})$。与 $(I-F_{11})^{-1}$ 相乘取迹，第二项的迹至多 $\operatorname{tr}F_{11}$。左侧的迹恰为 $\mathcal E$，故

$$
 \sum_{i=1}^b\operatorname{tr}H_i=\operatorname{tr}F\ge\mathcal E>
 bD/(512\cdot145Q).
$$

在 $h_j^2\ge C m$ 时，不能保证既让前 $b$ 步每步的 $\operatorname{tr}H_i$ 都不超过与维数无关的常数，又始终保持 $F\prec I$。这个限制针对固定的逐列误差预算。用非均匀的总预算、另选主子格或使用原表示中的其他结构，仍可能改进一般长度界。
