# 多二次域中按次数可达的最大 Pythagoras 数

2026 年 12 月 16 日。AI 辅助研究稿，经项目内交叉核对，尚待独立同行评审，未做形式化验证。[英文稿源码](../../papers/mq-affine-shifts/main.tex) · [超线性下界的组合证明](mq-mask-gram.md)

## 1. 主要结果

设 $R=\mathcal O_B$ 为全实代数扩张 $B$ 的整数环。称 $A$ 可表示，是指存在 $R$ 上有限行矩阵 $Z$ 使得 $Z^{\mathsf T}Z=A$。记这种表示的最少行数为 $\ell_R(A)$。对 $q$ 列的问题取上确界得到 $g_R(q)$，即二次型写成整系数线性型平方和时所需的最大长度。单列时为通常的 Pythagoras 数 $P(R)$。本文允许列相关。在 $\mathbb Z$ 上，整数核饱和且可分裂，换整基后删去零列，再正交直加单位阵补足变量数，不会减小长度。所以这个约定与正定型版本的 $g_{\mathbb Z}$ 一致。

**定理一。** 固定 $m=2^k$，$k\ge1$，并任意预先指定有限多个正整数 $q$。存在无穷多个次数为 $m$ 的全实多二次域 $F$，同时满足

$$
g_{\mathcal O_F}(q)=g_{\mathbb Z}(mq).
$$

特别地，对于 $m$ 为二的幂，

$$
\boxed{\max_{F\text{ 全实多二次},\ [F:\mathbb Q]=m} P(\mathcal O_F)
=g_{\mathbb Z}(m).}
$$

这也是所有同次数全实数域中的最大值。结合[独立的组合构造](mq-mask-gram.md)，当 $m\ge512$ 时，该最大值至少为 $m^{6/5}/512$。小次数可用文献给出的更好数值。例如由 [Kim 与 Oh 的 Theorem 4.2](https://www.math.snu.ac.kr/~mhkim/thesis/thesis_29.pdf#page=11)，八次的最大值至少为 13。[另一个显式八次例子](mq-affine-octic.md)中指定元素的长度为 12，二者讨论的对象不同。

**定理二。** 固定含无穷多个素数平方根的实多二次域 $K$。对每个 $m=2^k\ge512$，其中存在一个次数至多为 $2m$ 的子域及其中一个整元 $S$，使得在整个 $\mathcal O_K$ 中

$$
\ell_{\mathcal O_K}(S)\ge m^{6/5}/512,
$$

且该表示唯一，允许换序、变号、增删零行。此外，给定 $n,L_0$，可另取 $n$ 个整元 $x_i$，使任意子集 $I$ 和任意整数 $1\le L\le L_0$ 同时满足

$$
\ell_{\mathcal O_K}\left(L^2\sum_{i\in I}x_i^2\right)=|I|.
$$

下文给出更一般的局部条件。定理二的第一个结论只约束写出见证所需的子域次数，允许竞争表示使用 $K$ 中任意整元。定理一给出各次数的最大值，未证明所有同次数域都达到此值。[Daans 等论文第 4 节问题 4](https://arxiv.org/html/2502.11222v2#S4)询问所有全实数域的次数下界，量词不同。

## 2. 关键步骤是恢复所有交叉项

设 $E/B$ 为全实二次扩张，允许 $B$ 无限次。设 $R=\mathcal O_B$ 有非零整理想 $\mathfrak a$，并有

$$
\mathcal O_E=R\oplus\mathfrak a\theta.
$$

最常用的是 $\mathfrak a=R$。给定 $2q$ 列的表示 $(U_1,\ldots,U_q,V_1,\ldots,V_q)$，前一半条目在 $R$，后一半在 $\mathfrak a$。令 $H\ge1$ 为每个实嵌入下每列欧氏范数平方的共同上界。取普通整数 $C_j$，令 $t_j=\theta+C_j$。在 $B$ 的每个实嵌入上把两延拓标记为正支、负支，使

$$
1+|t_j^-|\le D,\qquad s=|\theta^+-\theta^-|>8HD,\qquad
|C_j-C_l|>2H\quad(j\ne l).
\tag{1}
$$

**引理。** 将 $2q$ 列合为 $q$ 列 $Y_j=U_j+t_jV_j$。对任意行数，原 Gram 矩阵在上述模中的表示与 $Y^{\mathsf T}Y$ 在 $\mathcal O_E$ 中的表示一一对应。

**证明。** 正向代入只用原矩阵各项内积。反向对任一竞争表示逐条目唯一展开为 $Y'_j=U'_j+t_jV'_j$。在每个实嵌入下

$$
\|Y_j^{\prime -}\|=\|Y_j^-\|\le\sqrt H D,\qquad
\|Y_j^{\prime +}\|=\|Y_j^+\|\le\sqrt H(s+D).
$$

用 $\Delta$ 表示新旧内积之差。两支列向量相减得 $(\theta^+-\theta^-)V_j'$。展开两列这种差的内积，正正项与负负项分别被已知的 Gram 等式消去，余下四个交叉项。因此

$$
|\Delta\langle V_j,V_l\rangle|\le 4HD(s+D)/s^2<1.
$$

每项都是代数整数，所有共轭绝对值都小于 1，只能为零。现在写

$$
a=\Delta\langle U_j,U_l\rangle,\qquad
b=\Delta\langle V_j,U_l\rangle,\qquad
c=\Delta\langle U_j,V_l\rangle.
$$

剩余等式为 $a+t_jb+t_lc=0$，比较 $1,\theta$ 两项得到

$$
b+c=0,\qquad a+(C_j-C_l)b=0.
$$

对角线上 $b=c$，所以三个量均为零。这就先恢复了全部 $U_j$ 的平方范数。非对角线上由 Cauchy 不等式有 $|a|\le2H$，故 $|b|<1$ 对所有实嵌入成立。再次用整性得 $b=0$，于是 $a=c=0$。恢复全部内积后即得逆映射。整个过程没有要求竞争表示的行数预先有界。

**为何平移量要分开。** 取 $U_1=e_1,U_2=e_2,V_1=-e_2,V_2=e_1$。将两个 $V$ 同时变号会改变原 Gram 矩阵。合并后两个对角项均不变，非对角项从 $t_2-t_1$ 变为 $t_1-t_2$。若 $t_1=t_2$，这两组不同的原内积无法区分。

## 3. 自由相对整基与达到最大值的塔

设 $d>1$ 为奇平方自由数，所有 $p\mid d$ 在 $B$ 的每个有限层都不分歧。若 $\delta\in R$ 满足 $\delta^2\equiv d\bmod4R$，则

$$
E=B(\sqrt d),\qquad w=(\delta+\sqrt d)/2,\qquad
\mathcal O_E=R\oplus Rw .
$$

在含 $\delta$ 的任意有限层上，$d$ 在每个上方素位处的赋值为一，因而扩张次数为二。$w$ 满足首一整方程，$1,w$ 的相对判别式理想为平方自由的 $(d)$，非平凡局部指数会贡献平方因子。因此这是一组相对整基。任意整元只需在某个有限层验证。取

$$
\theta=\lfloor\sqrt d/2\rfloor+w,\quad
C_j=j(\lfloor2H\rfloor+1),\quad
D=2+\max_j|C_j|+\max_\sigma|\sigma\delta|.
$$

此时 $s=\sqrt d$，故 $d>(8HD)^2$ 便满足 (1)。下一层可取 $H_{\rm new}=H(\sqrt d+D)^2$。当 $d\equiv1\bmod4$ 时可取 $\delta=1$。

若上层整数环在下层上自由且秩为 $e$，沿相对整基展开任一 $q$ 列表示，得到下层的 $eq$ 列。保持其 Gram 矩阵并缩短表示，再代回即可得到 $g_{\mathcal O_E}(q)\le g_R(eq)$。参见 [Krásenský 与 Yatsyna 的定理 1.1、1.2 和推论 1.3](https://arxiv.org/pdf/2112.15243#page=2)以及 [Kala 与 Yatsyna 的推论 3.3](https://arxiv.org/pdf/1808.02262#page=6)。特别地，绝对次数为 $m$ 时上界为 $g_{\mathbb Z}(mq)$，文献已知该数有限。

**定理一的证明。** 对每个指定的 $q$ 取一个达到 $g_{\mathbb Z}(mq)$ 的矩阵。有限性与长度取整数保证这样的矩阵存在。取模四余一的充分大新素数，对所有矩阵同时应用引理，使列数减半且长度完全不变。重复 $k$ 次，每一步的新素数均未在先前分歧，且可在当前 $H,D$ 确定后再选。最终 $q$ 列的长度恰等于上述上界。改变最后一个素数使分歧集改变，故得到无穷多个域。由同一篇论文的格版本上界 $g_{\mathcal O_F}(q)\le G_{\mathcal O_F}(q)\le g_{\mathbb Z}(mq)$，这些域的格不变量也同时达到上界。

对固定全实数域 $B$ 和固定 $q$，同理可得所有充分大且模四余一的素数 $p$ 都满足 $g_{\mathcal O_{B(\sqrt p)}}(q)=g_R(2q)$。对指定矩阵，(1) 的界可直接计算。对最大值，尚需知道一个达到上界的矩阵才能按此法给出数值阈值。

### 一份可逐项复算的八次域十三平方见证

令 $A(a,b)$ 表示对角为 $a,b$、非对角为 1 的二阶矩阵。取 [Kim 与 Oh 1996 年论文定理 3](https://www.researchgate.net/publication/252466257_A_LOWER_BOUND_FOR_THE_NUMBER_OF_SQUARES_WHOSE_SUM_REPRESENTS_INTEGRAL_QUADRATIC_FORMS) 的特例

$$
G=A(2,2)^{\perp 3}\perp A(2,3).
$$

在 $\mathbb Z$ 上长度恰为 13。每个 $A(2,2)$ 的两列各用两个符号单位，内积一要求恰重合一处。变号换序后可取 $(1,1,0),(0,1,1)$。与两列正交的整数列在这三行上形如 $(u,-u,u)$。所以后续每个平方范数为二的列均不能使用这三行。前三块共用九行。最后一块的首列又占两行，末列平方范数三，必须与首列内积一，故也不能在前三块花费三。若总共只准十二行，则末列剩下三个整数 $a,b,c$ 满足 $a+b=1$ 和 $a^2+b^2+c^2=3$，这与三者均为符号单位矛盾。第十三行加一个单位即可实现。

[精确参数](../../verification/mq-affine-shifts/gram.json)的 octic_thirteen 部分给出三步专化及全部十三个根。按 steps 依次取三个素数 $p_l$，域为 $F=\mathbb Q(\sqrt{p_1},\sqrt{p_2},\sqrt{p_3})$。令

$$
t_{l,j}=\lfloor\sqrt{p_l}/2\rfloor+(1+\sqrt{p_l})/2+C_{l,j}.
$$

其中 $C_{l,j}$ 在各步的 shifts 中从 1 编号。令 $w$ 从单列 $(1)$ 开始，按 $l=3,2,1$ 依次将 $(t_{l,j}w_j)_j$ 追加到当时的 $w$ 下方。结果即 weight_factors 所记的八个乘积，空积为 1。于是 $\ell_{\mathcal O_F}(w^{\mathsf T}Gw)=13$，十三个整根是 root_coefficients 的各行乘 $w$。给出长度下界的是第二节引理及上述原型论证。[脚本](../../verification/mq-affine-shifts/gram.py)负责核对三步大小条件、素性证书和原始表示。这个例子也没有断言 $P(\mathcal O_F)=13$。

## 4. 固定基域上所有二次扩张的最终值

仍固定全实数域 $B$，记 $R=\mathcal O_B$。给定非零整理想 $\mathfrak a$，令 $h_{\mathfrak a}(q)$ 表示在行向量限于 $R^q\oplus\mathfrak a^{\oplus q}$ 时，可表示 Gram 矩阵的最短行数的上确界。沿各模的整基展开并代回，知它至多为 $g_{\mathbb Z}(2q[B:\mathbb Q])$，故能取到最大值。行模的 Steinitz 类为 $[\mathfrak a]^q$。两个同类的这种模同构，同构张量到 $B$ 后是右乘可逆矩阵 $T$，由 $Z\mapsto ZT$ 与 $A\mapsto T^{\mathsf T}AT$ 看出 $h_{\mathfrak a}(q)$ 只依赖 $[\mathfrak a]^q$。

**定理三。** 除去有限多个全实二次扩张 $E/B$，有

$$
g_{\mathcal O_E}(q)=h_{\mathfrak a}(q),\qquad [\mathfrak a]=[\mathcal O_E/R].
$$

特别地，当 $[\mathfrak a]^q=1$ 时，最终值为 $g_R(2q)$。

**证明。** 每个理想类固定一个整理想代表。$\mathcal O_E/R$ 是无挠秩一模，在 Dedekind 环上投射，故商映射分裂。从 $\mathfrak a$ 到 $\mathcal O_E$ 的截面延拓到 $B$ 后是乘以某个 $\theta\in E$，得到第二节的直和分解。沿此分解展开再代回，立即得到上界。

记相对对合为 $\tau$，相对判别式为 $\mathfrak d$。逐素位取局部基计算得 $\mathfrak d=\mathfrak a^2((\theta-\tau\theta)^2)$。设 $b=[B:\mathbb Q]$，则 $b$ 个实处的两支间距的几何平均为

$$
\left(N\mathfrak d/(N\mathfrak a)^2\right)^{1/(2b)}.
$$

将 $\theta$ 乘以 $R$ 的单位不改变分解。由 Dirichlet 单位定理，将各间距的对数减去均值后可模单位对数格移到有界基本域，于是各间距均与几何平均相差有界倍数。每个实处选一支，利用 $\mathfrak a^{-1}$ 的 Minkowski 格覆盖半径作一次平移，使所有选中支的绝对值均有统一上界，分解仍不变。每类选一个极值矩阵并固定 $C_j$，则 $H,D$ 有界，而间距随 $N\mathfrak d$ 一致趋于无穷。由引理取得下界。剩余判别式有界的域由 Hermite–Minkowski 定理只有有限多个。

## 5. 在预先给定的无限域中逐步合并

设实多二次域 $K$ 中有无穷多个两两互素的奇平方自由数 $d>1$ 所给的分解

$$
K=B_d(\sqrt d),\qquad p\mid d\ \Longrightarrow\
p\text{ 在 }B_d\text{ 的各有限层中不分歧}.
\tag{2}
$$

若 $K$ 含无穷多个素数平方根，对各奇素数根取在 $K$ 中翻转该根的单独翻号的不动域即可。它包含在其他素根的合成域中。更一般地，对任一固定有限子域，除去有限多个 $d$，它都包含在 $B_d$ 内。事实上若 $\sqrt a\in K\setminus B_d$，相对对合将其变号，故 $\sqrt{ad}\in B_d$，于是每个 $p\mid d$ 必整除平方自由的 $a$。固定有限子域只需要有限多个这种生成根式。

给定 $\mathcal O_K$ 上有限多个 $m=2^k$ 列可表示矩阵，存在公共整列 $w$，使每个矩阵 $A$ 的所有表示 $Z$ 通过 $Z\mapsto Zw$ 与 $w^{\mathsf T}Aw$ 的所有表示逐行数一一对应。只用次数至多 $2m$ 的一个子域就能写出 $w$。

为此取模四相同的无穷子列。余一时取 $\delta=1$，余三时先留出其中一个 $r$，令 $\delta=\sqrt r$。每轮选足够大的新 $d$，使 $B_d$ 含有 $\delta$、此前乘子、当前所有矩阵及各自一组表示。在 $B_d$ 上使用同一 $H$ 和同一批平移。

还须证明所有竞争表示也在引理的定义域内。对当前输入矩阵的任意 $\mathcal O_K$ 表示，每个条目 $a$ 在所有嵌入下至多为 $\sqrt H$，因为其所在列的平方范数已指定。展开 $a=u+\theta v$，两支相减知 $|\sigma v|\le2\sqrt H/\sqrt d<1$，所以 $v=0$。由此每步都在整个 $\mathcal O_K$ 上保持表示集。连做 $k$ 步得到公共乘子列 $w$，只用了 $\delta$ 和 $k$ 个新根式。

对[组合构造](mq-mask-gram.md)的整数 Gram 矩阵应用此结论，长度和唯一性传至单个整元。对给定 $n$，补零列至二的幂，将所有非零对角元等于 $L^2$ 的对角矩阵按子集及 $1\le L\le L_0$ 一并处理。原矩阵所需行数由秩及显然表示确定，故同一组乘子给出定理二的全部等式。

任意无限实多二次域的[未缩放结论](mq-involution.md)另有独立证明。对不满足 (2) 的域，还可用[局部支撑计数](mq-affine-count.md)检验另一组充分条件。一般域的四倍问题仍单独保留。
