# 任意等 Gram 替换后的交叉项与条件方差

复核[多项式高度归约稿](../../research/open-directions/gram-polynomial-reduction.md)第 3 至 5 节的整数提升接口，特别是第 4 节的两次取整。[原核格延拓](../../research/open-directions/gram-kernel-extension.md) · [有限精确检验](../../verification/mq-gram-graded/reduction.py) · [记录](../../verification/mq-gram-graded/reduction.json)。项目内 AI 辅助推导及审读，尚待独立同行评审、形式化核验和文献查新。

## 1. 核对结论与假设

这一部分成立。新表示要原样包含指定保护行，其他行允许使用任意整数表示，只需对应的 Gram 相同。旧证明中每个原行号恰好属于一个带号行组的条件可去掉。这里仍需区分以下三点。

1. 旧矩阵 $X$ 的列是一组饱和格基，所以 $X^{\mathsf T}$ 整满射。因而新整数行总能写成旧行的整数线性组合。要避免依赖的是整系数的大小和不交分组的限制。
2. 删去保护行后，余下的列格可在**自身**内部取基和做整幺模换基。即使删行导致秩下降，若 $X_1=ZB_1$ 且 $Z'^{\mathsf T}Z'=Z^{\mathsf T}Z$，就有 $(Z'B_1)^{\mathsf T}Z'B_1=X_1^{\mathsf T}X_1$。把大整数系数放回 $B_1$ 后无须再按新行高度收费。
3. Gram 等式只给子空间上的实等距。保护行的整数表达负责把旧空间中的小修正送往新空间。只凭 Gram 等式不够，例如全一的四维列和单个整数 $2$ 有同一 Gram，后者无法实现内积 $1$。

## 2. 整提升的两部分

沿用主稿符号，$X$ 有 $N$ 行、$r$ 列，$L=\operatorname{im}X$，$K=L^\perp$，$X'$ 有 $N'$ 行。设 $X_0$ 有 $p$ 个保护行，$X=DX_0$。用 $J$ 把 $\mathbb R^p$ 嵌入 $\mathbb R^{N'}$ 的保护行位置，故 $J^{\mathsf T}X'=X_0$。当 $r>0$ 时置

$$
\Gamma=T\Pi_L=X'(X^{\mathsf T}X)^{-1}X^{\mathsf T}.
$$

有 $\Gamma^{\mathsf T}\Gamma=\Pi_L$，$\Gamma X=X'$。$r=0$ 时取 $\Gamma=0$，修正为空。固定 $y\in\mathbb Z^N$，$u\perp\operatorname{im}X'$，取 $a=\Gamma y+u$。每个坐标独立无偏地取上整或下整得到 $y_0$，记 $\xi=a-y_0$，则

$$
\mathbb E\xi=0,\qquad \mathbb E\xi\xi^{\mathsf T}\preceq I/4.
$$

由 $X'^{\mathsf T}a=X^{\mathsf T}y$，差额 $z=X'^{\mathsf T}\xi$ 必为整数列。任取整数提升 $X^{\mathsf T}w_0=z$。因 $X^{\mathsf T}$ 限制在 $L$ 上单射，

$$
\Pi_Lw_0=\Gamma^{\mathsf T}\xi .
$$

因此即使整提升的范数很大，其 $L$ 分量的二阶矩仍至多为 $\Pi_L/4$。此处先对随机的 $\xi$ 作估计，不能只用 $\|\xi\|^2\le N'$ 代替协方差。

条件给定 $y_0,w_0$。取 $K\cap\mathbb Z^N$ 的基 $b_i$，正交化向量为 $b_i^*$，$\|b_i^*\|\le P$。从末位往前，用当前剩余向量在 $b_i^*$ 方向的系数作无偏取整，减去这个整数乘原基向量 $b_i$。基向量之和记为 $v$，所得

$$
e=\Pi_Kw_0-v=\sum_i\eta_i b_i^* .
$$

$\eta_i$ 是当步系数减所选整数。随后的较小下标基向量都垂直于 $b_i^*$，不会改动该坐标。条件于已经做出的选择，$\eta_i$ 均值为零且二阶矩至多为 $1/4$。对 $i<j$，轮到 $i$ 时 $\eta_j$ 已知，故混合项的条件期望为零。这个论证不要求各位独立。于是

$$
\mathbb E[e\mid y_0,w_0]=0,\qquad
\mathbb E[ee^{\mathsf T}\mid y_0,w_0]
\preceq\frac14\sum_i b_i^*(b_i^*)^{\mathsf T}
\preceq P^2\Pi_K/4.
$$

$K=0$ 时误差和为空。令 $w=w_0-v$，则 $w$ 为整提升且 $w=\Gamma^{\mathsf T}\xi+e$。两个分量的混合矩阵期望为零，这在施以 $D^{\mathsf T}$ 后仍成立，虽然两个像不必垂直。因此

$$
\mathbb E\|D^{\mathsf T}w\|^2
\le \tfrac14\big(\|\Pi_LD\|_F^2+P^2\|\Pi_KD\|_F^2\big)
\le P^2\|D\|_F^2/4
$$

（最后一步用 $P\ge1$）。这也蕴含较松的 $(1+P^2)\|D\|_F^2/4$ 估计。

## 3. 归还保护行与尾部接口

设 $y'=y_0+JD^{\mathsf T}w$。由 $D J^{\mathsf T}X'=X$ 得 $X'^{\mathsf T}y'=X^{\mathsf T}y$，故 $\epsilon=y'-a\perp\operatorname{im}X'$。主稿的 $(N'+P^2\|D\|_F^2)/2$ 界由两项平方和直接得到。还可保留相关项，

$$
\epsilon=(JD^{\mathsf T}\Gamma^{\mathsf T}-I)\xi+JD^{\mathsf T}e,\qquad
\operatorname{tr}(JD^{\mathsf T}\Gamma^{\mathsf T})=r .
$$

迹等式用 $\Gamma^{\mathsf T}JD^{\mathsf T}=X(X^{\mathsf T}X)^{-1}X^{\mathsf T}=\Pi_L$。对两个条件正交的随机项分别估计，可得

$$
\mathbb E\|\epsilon\|^2
\le\frac{N'-2r+\|\Pi_LD\|_F^2+P^2\|\Pi_KD\|_F^2}{4}.
$$

主稿只需较松界。代入 $N'\le N=O(m^2L_0)$、$\|D\|_F^2=O_{\alpha,c}(m^5L_0^4)$ 和 $P=m^\alpha$，给出一次确定选择使 $\|\epsilon\|=O_{\alpha,c}(m^{\alpha+5/2}L_0^2)$。此前列确定后可再指定任意垂直的 $u$，故可按尾部三角系数逐列使用。这里不需要所有目标共用同一个取整结果。若尾秩为 $q\le m$，则 $q^{3/2}m^{\alpha+5/2}L_0^2/R\le L_0^{-2}$，恰能控制尾部归一化误差。若 $y\in L$ 且 $u=0$，应直接保留其整数基坐标，避免额外误差。

## 4. 两个精确反查

**任意短表示。** 取

$$
X=\begin{pmatrix}6&1\\1&-1\\2&1\\3&0\\4&0\end{pmatrix},\qquad
X'=\begin{pmatrix}6&1\\1&-1\\2&1\\5&0\end{pmatrix},\qquad
D=\begin{pmatrix}1&0&0\\0&1&0\\0&0&1\\0&1&1\\1&0&-1\end{pmatrix}.
$$

前两行的绝对行列式 $7$ 最大，第三行在相应商群中非零，末两行在商中分别等于第三行及其相反元。故前三行为合法的保护选择。两矩阵的 Gram 都是 $\left(\begin{smallmatrix}66&7\\7&3\end{smallmatrix}\right)$。允许每条旧行被丢弃，或带任一符号送入一个新位置，枚举 $9^5=59049$ 种映射，连第一列都不能实现。因此该替换超出不交带号分组的范围。

脚本检查 $X^{\mathsf T}$ 的整右逆，检查右逆列与核格基拼成的行列式绝对值为一。所用核格基正交化平方长度为 $19,3,149/57$。本例只需这组基给出的上界 $P^2=19$，未要求它由截取算法生成。取

$$
y=(1,0,0,-1,1)^{\mathsf T},\qquad
a=(1/2,1/3,5/6,2/5)^{\mathsf T},
\qquad X^{\mathsf T}y=X'^{\mathsf T}a=(7,1)^{\mathsf T}.
$$

第一轮共 $16$ 个分支，其中 $15$ 个须修正。两轮共有 $93$ 条正概率路径，全部以有理数计算。对每个第一轮结果，在核格方向单独检查条件均值、二阶矩与混合矩。再把原提升增加一组很大的核格整组合，核余差分布逐项相同。各末端均得到整数列和准确内积。

|检查量|精确值|
|---|---|
|$\|\Pi_LD\|_F^2,\ \|\Pi_KD\|_F^2$|$451/149,\ 592/149$|
|两部分分别贡献的期望平方范数|$274583/399618,\ 11524316/999045$|
|混合项与总修正期望平方范数|$0,\ 163903/13410$|
|保留投影的修正上界与主稿修正上界|$11699/596,\ 133/4$|
|末端误差期望平方范数与最小观测值|$817457/67050,\ 337/450$|
|保留相关项的末端上界与主稿末端上界|$11699/596,\ 137/2$|

**最近整数不能直接替换第一轮。** 取 $X=X'=D=\mathbf1_9$ 为全一列，仅保护首行。令 $y$ 为四个一和五个零，$a=(4/9)\mathbf1_9$。核格基 $e_i-e_9$（$1\le i\le8$）的最大正交化平方长度为 $2$。若第一轮逐坐标取最近整数，唯一选择是零，修正集中在首行，给出 $y'=4e_1$，误差平方为 $128/9$，大于主稿的期望预算 $27/2$。此处 $D^{\mathsf T}$ 在核格上为零，第二轮无论如何取整都无法补救该选择。用独立无偏取整，枚举全部 $512$ 个结果，修正期望平方为 $20/9$，末端误差期望平方为 $320/81$。这只否定直接替换该步骤时沿用同一预算，不否定其他确定性修正方法。

## 5. 复算范围

在仓库根目录运行下列命令。脚本使用 Python 3.10 及更新版本的标准库，无参数重建同名 JSON，检查模式逐字节比较，记录含原始脚本的 SHA256。两次运行均返回 PASS。

```text
py -3 -B verification/mq-gram-graded/reduction.py
py -3 -B verification/mq-gram-graded/reduction.py --check
```

这两个算例核对整数提升及条件二阶矩，没有检验一般截取维数、任意最短表示的存在范围或文献新颖性。
