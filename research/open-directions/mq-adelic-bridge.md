# 阿代尔比较、四标签码与多列降层

2026 年 12 月 17 日。用户转交的侧对话提出对照三篇 OpenAI 原稿，借助两种高度、码张量和外积研究降层。本文分别记录外部原稿的陈述和项目自行证明的推论。主线[双高度定理](mq-dual-height.md)只使用初等标量范数论证。

## 1. 查到的版本和证明状态

以 OpenAI 官方仓库 [d8a83e9](https://github.com/openai/math/tree/d8a83e95f2784780115951f4e26343f0de305676) 为准。核查时该提交是 main 的头部。[更新记录](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md)最新一节为 2026 年 12 月 14 日。在这个快照里未见以下三个版本被后来的修订或撤回记录取代。前两篇目录版本为 12 月 11 日，源文件署期都是 12 月 9 日。第三篇目录和源文件均为 12 月 14 日。下文依据三个版本各自的 LaTeX 源文核对定义、定理及相关证明段落，没有重新验证整套理论。

[仓库说明](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/README.md)将这些稿件列为模型产生、核验程度不一的研究材料。[第 382 组的形式化范围](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/382.md#L24)明确排除了通用张量界和 Hodge 滤过的阿代尔比较。[第 385 组说明](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md#L12-L14)指出其中的 Lean 证明采用不同论证，未覆盖同组其余三篇的主要结果。因此没有依据把下列一般定理标记为已由官方 Lean 项目完整验证。本项目未运行其 Lean 代码。

## 2. 三篇原稿分别能提供什么

* [Arithmetic tensor geometry，主定理和双误差界](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L268)讨论平面上放置的张量、同一点处的线性变换、共享指标的乘积。双误差估计以这样的乘积为目标，分别限制二进分母、可整除误差以及实范数误差，还需文中两个相对误差参数之和小于一。尚未证明一般的 $B^{\mathsf T}B$ 表示问题能转成其要求的共享指标乘积。下节使用该稿[附录 A 的高斯切割公式](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6991-L7047)的特殊情形。
* [Adelic comparison for tensors and Hodge filtrations，A.1](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L326-L422)固定一个全虚数域 $K$，标度 $\lambda>0$，在平面上放置指标。用 $n_v=[K_v:\mathbb Q_{v_0}]/[K:\mathbb Q]$，无穷位使用系数欧氏范数，有限位使用最大绝对值。对非零张量，几何泛函 $H$ 与各处局部泛函满足 $P_v\le H+\lambda\log F_v$ 和 $\sum_v n_v(\mathbb E P_v-H)\ge0$。可在数域上添 $i$ 进入该框架，但原项目的正平方和论证仍应在全实域内做。
* [Simultaneous adelic comparison and arithmetic tensor geometry，主比较定理](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L187-L254)把系数放在 $\overline{\mathbb Q}$，各素数处取一个赋值与局部泛函的联合分布，限制到数域时赋值按 $n_v$ 分布。各尺度由同一份随机选择按 $P_\lambda(T;\mathbf x)=\lambda P_1(T;\mathbf x/\lambda)$ 得出。对非零、代数整数系数、平面上放置的张量和每个 $\lambda>0$，有限位局部值不超过共同的几何值，各素数的期望损失和至多为 $\lambda$ 乘所有复嵌入下 Frobenius 范数的平均对数。这种同时性允许先用同一局部选择计算多个量再取期望。标量情形就是乘积公式。

第三篇[矩阵式](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026/build/main.tex#L93-L103)对非零整数矩阵 $T$，秩 $r$、非零 Smith 因子 $d_i$，两指标距离为一，取自然对数。它也能初等证明。逐素数对 $|d_i|_p^\lambda$ 用算术几何平均，求和得

$$
\sum_p \log\frac{r}{\sum_i|d_i|_p^\lambda}
\le\frac{\lambda}{r}\log\prod_i|d_i|
\le\lambda\log(\|T\|_F/\sqrt r).
$$

最后一步用 Smith 因子之积是全部最高阶子式的正最大公因数，它不超过这些子式的平方和开根号，后者是非零奇异值之积，再用均方根。这个推导在矩阵情形还保留了 $\sqrt r$，无需引用一般张量定理。若对未知的分解矩阵 $B$ 使用它，则仍须从目标 $G$ 控制所有 $B$ 的 Smith 因子。[模能量稿](gram-modular-energy.md)给出该思路的局限及一个用小范数结构得到的下界。

## 3. 严格的码张量对应

在同一个选层间隔内，给每个素数 $p$ 写一行 $v_p=(1_{p\in A},1_{p\in B_0})\in\mathbb F_2^2$。拼接若干块时使用相同的两位标签 $j$。以这些行为矩阵 $V$，把四个形式标签全部纳入，所得候选分母支撑正是二元仿射码 $R+C$，$C=\operatorname{im}V$。可能只有一或两个不同码字。在最后一个主间隔中，实际使用的位置只取 $j_2=0$。构造张量

$$
T_{R+C}=\sum_{s\in R+C}\bigotimes_p e_{s_p}.
$$

这里对不同码字各取一次。若直接对四个标签求和，在秩退化时会多出核的大小，特征二中甚至可能变成零张量。另一方面，降层的平均权重始终按四个标签计。

对任意一组素数 $S$，记 $r_S$ 为 $V$ 的对应行的二元秩。则在任意域上，

$$
\log_2\operatorname{rank}\operatorname{Flat}_S(T_{R+C})
=r_S+r_{S^c}-r_{\mathrm{all}} .
\tag{1}
$$

直接证明如下。平移 $R$ 只是各腿置换基向量。在线性情形，令 $C_S,C_{S^c}$ 是支撑分别落在两侧的子码。沿 $C/(C_S+C_{S^c})$ 分组，每组在展平中成为一个全一矩形，不同组的行支撑和列支撑各自不交。因而秩等于组数。由核与像的维数即得 (1)。

若各腿放在实线上 $x_1\le\cdots\le x_n$，按第一篇附录 A.1 的假设取定义在整条直线上的普通谱系统，使用二进对数，则该公式给出的值是

$$
\sum_{k=1}^{n-1}(x_{k+1}-x_k)
\big(r_{[1,k]}+r_{[k+1,n]}-r_{\mathrm{all}}\big).
\tag{2}
$$

因为一维标准高斯的绝对一阶矩为 $\sqrt{2/\pi}$，正好抵消附录常数。这个谱值用到了原文的高斯切割定理，(1) 的有限线性代数证明与之独立。

**为何这个量无法决定最优平移。** 取两个非零行分别为 $(1,0),(0,1)$，两权取任意正值。改变 $R$ 可使同一个指定标签对应空集或全集。所有切割秩保持。若两个相邻块均如此，两个最大值标签可以相同，也可不同。这里的满并模型说明仿射不变量的局限。在每块再加一个不属于并集且权重最大的标记素数，现象仍保留，最大权改为并重。事实上在任意块中，若最大标签唯一，就可以逐块平移，将其同时对准同一个标签。必须证明选择能避开这种情况，不能把各层独立地当作平均情形。

**把相关性写成三个数。** 令 $t_p$ 为素数的任意非负代价，取 $v_p\ne0$ 的坐标。对每种 $a\in\mathbb F_2^2\setminus\{0\}$ 写 $D_a=\sum_{v_p=a}(-1)^{R_p}t_p$，$W=\sum_p t_p$。同一标签的总损失为

$$
L_j=\tfrac12\left(W-\sum_{a\ne0}(-1)^{a\cdot j}D_a\right).
\tag{3}
$$

这只是展开指示函数。选 $t_p=\log p$ 就可以跨层顺序累计。四个损失的方差为 $\sum D_a^2/4$。两个块关于均匀标签的协方差为 $\sum D_aD'_a/4$，平移其中一个块会令两个相应符号同时改变。于是可以精确判定给定支撑选择的相关方向。公式允许跨层相同标签时使用，跨过主合并后须重新定义。它不代替[四权递推](mq-dual-height.md)对每个位置的严格不等式。

## 4. 多列 Gram 联合降层的行列式检验

以下是独立的数域论证。沿用双高度稿的 $E_v,P_v,\tau$。给定 $k$ 个列组成矩阵 $X$，第 $j$ 列是 $S_j$ 型。设 $G=X^{\mathsf T}X$ 在旧层，且在旧层有同类型的见证矩阵给出同一 $G$。令 $M_j=M_{v-1}(S_j)$，$D=X-\tau X$，并对每个新素数令 $n_p=\#\{j:p\mid S_j\}$。若 $D$ 列满秩，则

$$
\boxed{\displaystyle
 \prod_{p\mid P_v}p^{\max(0,k-2n_p)}
 \ \le\ 4^k\left(\prod_j M_j\right)H_\mathrm{geo}(\det G).
}
\tag{4}
$$

**证明。** $Z=X+\tau X$ 在旧层且每列保持对应类型。令 $A=D^{\mathsf T}D=4G-Z^{\mathsf T}Z$。对任意素位，$A_{ij}$ 的赋值至少为 $-(v(M_i)+v(M_j))/2$，因为 $Z$ 及旧见证均满足这些列界。故 $d=(\prod M_j)\det A$ 是整元。满秩及全实性保证它不为零。新素数 $p$ 处，第 $j$ 列的反不变项赋值至少为 $1/2-1_{p\mid S_j}$。每个 $k$ 行子式的赋值至少为 $k/2-n_p$。Cauchy–Binet 公式给出 $v_p(d)\ge k-2n_p$，再用整性取正部。逐实嵌入有 $0\prec A\preceq 4G$，行列式比较给 $\det A\le4^k\det G$。在有限定义域取范数即得。$\square$

同一公式适用于任何列子集，取 $k=1$ 恢复单列检验。若某阶全部子集都违反必要条件，便得到反不变部分的秩严格小于该阶。举例，取 $G$ 为列 $(n,1),(n+1,1)$ 的 Gram 矩阵，行列式为一，类型均整。新素积大于四时 (4) 排除反不变秩二，单列界对很大的 $n$ 可以没有判别力。排除秩二后仍可能剩秩一。没有由此推出两列都下降，也未用它来降低双高度稿的指数。

## 5. 状态

本稿 3 节的秩恒等式和相关性公式、4 节的多列必要条件均有独立推导。高斯谱值的解释按外部原稿的假设使用。尚未从一般张量的同时比较推出更强的 Gram 长度或排除全部低秩反不变项。[有限检查](../../verification/mq-dual-height/bridge.py) · [结果](../../verification/mq-dual-height/bridge.json)
