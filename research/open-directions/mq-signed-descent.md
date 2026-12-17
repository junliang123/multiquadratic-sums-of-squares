# 用多数符号约束实多二次域上的平方和表示

2026 年 12 月 16 日。本文是项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。矩阵输入取自[全实整数环上的唯一表示定理](mq-exact-length.md)第 1 节。下文证明从矩阵到标量的全部步骤。

## 1. 平方类的分割与主要结果

固定无限实多二次域 $K\subseteq\mathbb R$，正根号表示在这个嵌入下的取值。记 $\mathcal O_K$ 为其中的代数整数环。把正平方自由数与其素因子集合等同，以对称差 $\oplus$ 为加法。写

$$
V=\{d:\ d\text{ 为正平方自由数且 }\sqrt d\in K\}.
$$

对 $d\in V\setminus\{1\}$ 定义

$$
M(d)=\min\{t:\ d=uv,\quad u,v>1,\quad (t,d)=1,\quad tu\in V\}.
$$

这里所有数均为正整数。若集合为空，定义 $M(d)=+\infty$。条件 $tu\in V$ 自动给出 $tv\in V$。所以 $M(d)$ 衡量把 $d$ 分成两块非空支撑，分别配上同一批外部素因子得到两个平方类，所需外部素因子乘积的最小值。

**定理。** 假设存在 $\varepsilon>0$，使得无穷多个 $d\in V\setminus\{1\}$ 满足

$$
M(d)\ge d^\varepsilon .
\tag{1}
$$

对每个充分大的二幂 $D$，在 $K$ 内有无穷多个不同的数域 $F$，各有 $[F:\mathbb Q]=D$。在每个这样的 $F$ 内可以取

$$
n\ge c_\varepsilon D^2/(\log D)^2
$$

个整元 $y_1,\ldots,y_n$，其中 $c_\varepsilon>0$ 仅依赖于 $\varepsilon$，对数取自然对数。令 $S_I=\sum_{i\in I}y_i^2$，其中 $I\subseteq[n]=\{1,\ldots,n\}$。同时有下列结论。

1. $S_I$ 在整个 $\mathcal O_K$ 中的最短整平方长度为 $|I|$。任意有限项表示都由给定表示通过置换、逐项变号和增删零项得到。
2. 不同子集的平方和在 $F/\mathbb Q$ 上的迹互异，故两两不共轭。
3. 每个非零子集差 $S_I-S_{I'}$（$I\ne I'$）在 $F/\mathbb Q$ 上完全正规。也就是说，对任一中间域 $\mathbb Q\subseteq E\subseteq F$，它在 $\operatorname{Gal}(F/E)$ 下的共轭构成 $F$ 的一组 $E$ 向量空间基。特别地，每个非空 $I$ 都有 $\mathbb Q(S_I)=F$。

完全正规性涉及域的基，不要求共轭构成整基。定理允许挑选子域，未给出所有同次数子域的一致估计。

### 1.1. 哪些域满足条件

对出现在 $V$ 中的素数 $p$，令

$$
\lambda(p)=\min_{e\in V,\ p\mid e}\log e .
$$

若沿一列不同的 $d$ 有

$$
\min_{p\mid d}\lambda(p)+\max_{p\mid d}\lambda(p)\ge(1+\gamma)\log d
\quad(\gamma>0),
\tag{2}
$$

则 (1) 可取 $\varepsilon=\gamma/2$。事实上，任取定义中的分割，将 $\lambda$ 最大的素数放在 $v$ 端。由于 $tu,tv\in V$，$\log(tu)+\log(tv)=\log d+2\log t$ 至少为 (2) 左边。这也包括最小值至少为 $\gamma_0\log d$、最大值为 $(1-o(1))\log d$ 的情形，其中 $\gamma_0>0$ 固定。

特别地，若 $V$ 是无穷多个非零有限维平方类空间的直和，且各空间的素数支撑两两不交，则在每块选一个最小的非平凡平方自由数 $d$。对每个 $p\mid d$ 都有 $\lambda(p)=\log d$，因为任何含 $p$ 的字限制到该块后仍是非平凡字。故 (1) 可取 $\varepsilon=1/2$。各块秩可无界，块内不要求有单独的素根。即使还有额外的支撑，只要对无穷多个互不相交的有限素数块，$V$ 在该块的限制像都非零且每个像都能由仅在该块有支撑的字实现，同一论证仍然适用。

### 1.2. 选取固定的辅助域

沿满足 (1) 的序列令 $d\to\infty$。对每个固定的 $e\in V$，最终都有 $(e,d)=1$。否则 $u=(e,d)>1$，当 $d>e$ 时这是 $d$ 的真因子，而 $t=e/u$ 有界，违反 (1)。因此可以避开任意给定的有限多个字的支撑。若序列出现偶数，固定其中任一个就能避开其余充分大的偶数。可取一个全由奇数构成且模四余数相同的无穷子列。

固定一个充分大的奇整数 $h$，只依赖 $\varepsilon$，使得

$$
\theta_h=\frac{\binom{h-1}{(h-1)/2}}{2^{h-1}}<2\varepsilon .
\tag{3}
$$

这由中心二项式系数估计 $\theta_h=O(h^{-1/2})$ 可行。先从子列中取 $h$ 个两两互素的数 $r_1,\ldots,r_h$，写

$$
H=\mathbb Q(\sqrt{r_1},\ldots,\sqrt{r_h}),\qquad m_H=[H:\mathbb Q]=2^h .
$$

后续的 $d$ 一律与它们互素。令 $\delta=1$ 当该子列模四余一，令 $\delta=\sqrt{r_1}$ 当模四余三，这样 $\delta^2\equiv d\bmod4$。将 $G=\operatorname{Gal}(H/\mathbb Q)$ 的元素 $\sigma$ 与各 $\sqrt{r_j}$ 的符号向量 $(g_1,\ldots,g_h)$ 等同。置

$$
\rho(\sigma)=\operatorname{sign}(g_1+\cdots+g_h).
$$

正负号各占一半。令 $\tau_j$ 只翻转第 $j$ 个符号，则 $\rho(\sigma)\ne\rho(\sigma\tau_j)$ 的比例恰好是 $\theta_h$，因为其余 $h-1$ 个符号必须正负各半。

## 2. 有界整元的二幂分母

实多二次域中的元素均可唯一写成有限和 $x=\sum_{e\in V}c_e\sqrt e$，$c_e\in\mathbb Q$。在包含所用素根的有限合成域中，不同根式给出不同的翻号特征。固定 $K$ 的翻号必须固定每个非零项，这就给出所述支撑限制。记 $T$ 为在任一容纳所用数的数域中计算的归一化绝对迹。由特征正交性，

$$
T(x^2)=\sum_e e c_e^2 .
$$

**分母引理。** 设 $x\in\mathcal O_K$，$T(x^2)\le C d$，$C$ 为固定常数。则全部 $c_e$ 有一个共同的二幂分母 $Q\le d^{o(1)}$，其中 $o(1)$ 随 $d\to\infty$ 趋于零，对这样的 $x$ 一致。

为证明这一点，在辅助域 $\mathbb Q(i,\sqrt 2)$ 上对所用的每个奇素数 $p$ 引入

$$
\xi_p=\begin{cases}\sqrt p,&p\equiv1\bmod4,\\ i\sqrt p,&p\equiv3\bmod4,\end{cases}
\qquad w_p=(1+\xi_p)/2 .
$$

逐个加入这些根式时，前层在新素数 $p$ 不分歧。确实，初始域只在 2 分歧，已加的各二次域只可能在对应的奇素数处分歧。$1,w_p$ 的相对判别式为 $\pm p$，其理想平方自由，故构成相对整基。这里用到的局部判据是，若一个整格在某个素位的指数非平凡，它的判别式在该处便含有指数的平方因子。因此 $x$ 是各 $w_p$ 的多仿射多项式，系数在初始域的整数环中。

设 $x\ne0$，令 $k$ 为其非零根式项所含奇素因子数的最大值。按 $\prod_{p\in a}\xi_p$ 展开时，系数为 $i$ 的某次幂乘以 $c_f+c_{2f}\sqrt2$，其中 $f=\prod_{p\in a}p$，缺项的系数记为零。故这个多项式的总次数为 $k$，在 $w_p$ 与 $\xi_p$ 之间逐变量作仿射换元不会改变总次数。把 $w_p$ 写回 $(1+\xi_p)/2$ 可知 $2^k(c_f+c_{2f}\sqrt2)$ 为整元。由 $\mathcal O_{\mathbb Q(\sqrt2)}=\mathbb Z[\sqrt2]$ 得 $2^kc_e\in\mathbb Z$。

取达到 $k$ 的一项，则 $k!\le e$ 且 $|c_e|\ge2^{-k}$，所以 $k!/4^k\le Cd$。由阶乘下界得 $k=O_C(\log d/\log\log d)$。于是 $Q=2^k$ 满足要求，零元取 $Q=1$。$\square$

## 3. 小支排除所有真分割

在 $K$ 的实嵌入中，若限制到 $H$ 为 $\sigma$，且 $\sqrt d$ 的符号是 $-\rho(\sigma)$，就称该嵌入在小支上。对每个 $\sigma$，两种符号的延拓都存在。定义

$$
B_d=\mathbb Q(\sqrt e:e\in V,\ (e,d)=1),\qquad E_d=B_d(\sqrt d)\subseteq K .
$$

**下降引理。** 固定 $C\ge1$。若 $x\in\mathcal O_K$ 满足

$$
|\iota x|\le C\sqrt d\quad\text{对所有实嵌入 }\iota,\qquad
|\iota x|\le C\quad\text{对所有小支嵌入 }\iota,
\tag{4}
$$

则对该子列中充分大的 $d$，必有 $x\in\mathcal O_{E_d}$。阈值与 $x$ 无关。

**证明。** 记 $P$ 为全部 $r_j$ 的素因子集，$V_H\subseteq V$ 为 $H$ 对应的平方类空间。按模 $V_H+\langle d\rangle$ 的陪集分组展开 $x$。固定 $H$ 上的嵌入及 $\sqrt d$ 的符号后，不同陪集的代表在剩余的翻号群上给出相互正交的特征。具体地，若两代表之差不在 $V_H+\langle d\rangle$ 中，就有固定这些约束而将两代表异号翻转的自同构。故在此条件下取平方平均，结果为各组值的平方和。这些操作均可在同时包含 $x,H,\sqrt d$ 的有限多二次层内完成。每组的绝对值都满足 (4) 中相应的界。

固定一个非零组。取该陪集的一个代表，写作 $a_0tu$，其中 $a_0$ 只含 $P$ 中的素数，$u\mid d$，$t$ 与 $P$ 及 $d$ 的支撑均不交。令 $v=d/u$。该组的全部指标是

$$
a\,tu\quad\text{或}\quad a\,tv,\qquad a\in a_0\oplus V_H ,
$$

允许部分系数为零。这里 $a_0$ 本身不一定属于 $V_H$，故不可直接把全部 $P$ 支撑去掉。置

$$
A=\sum_{a\in a_0\oplus V_H}c_{atu}\frac{\sqrt a}{\sqrt{a_0}},\qquad
B=\sum_{a\in a_0\oplus V_H}c_{atv}\frac{\sqrt a}{\sqrt{a_0}} .
$$

两个系数都在 $H$ 中，因为 $\sqrt a/\sqrt{a_0}$ 是 $\sqrt{a\oplus a_0}$ 的有理倍数。由第 2 节，有 $Q_0\le d^{o(1)}$ 使 $Q_0 A,Q_0 B$ 均为 $H$ 中的整元，取 $Q_0=a_0Q$ 即可。$a_0$ 只有固定有限种选择。该组的值为

$$
\sqrt{a_0tu}\left(A+\frac{\sqrt d}{u}B\right).
$$

前面的根式本就在 $K$ 中。对同一 $\sigma\in G$ 的两种延拓，外部根式的符号可以变化，绝对值不变。分别利用小支及两支界，得到

$$
\begin{aligned}
\left|\sigma A-\rho(\sigma)\frac{\sqrt d}{u}\,\sigma B\right|
  &\le \frac C{\sqrt{tu}},\\
|\sigma A|&\le C\sqrt{\frac d{tu}},&
|\sigma B|&\le C\sqrt{\frac d{tv}}=C\sqrt{\frac ut}.
\end{aligned}
\tag{5}
$$

最后两式来自对两个符号的括号取半和、半差。下面证明 $u,v$ 不可能都大于一。

**只有一端出现。** 若 $B=0$，则 $A\ne0$，由 (5) 在所有嵌入上均有 $|\sigma A|\le C/\sqrt{tu}$。非零整元 $Q_0 A$ 的绝对范数至少为一，故 $tu\le C^2Q_0^2=d^{o(1)}$。若 $A=0$，同理有 $tv\le d^{o(1)}$。

**两端都出现且 $A/B$ 为有理数。** 对恰一半的 $\sigma$，$\rho(\sigma)$ 与该有理数异号。这些嵌入上 (5) 第一式左边等于两项绝对值之和。所以

$$
|\sigma A|\le C/\sqrt{tu},\qquad |\sigma B|\le C/\sqrt{tv}.
$$

其余一半嵌入使用 (5) 的第二行。分别取范数，得

$$
tu,\ tv\le C^2 Q_0^2\sqrt d,\qquad t\le C^2Q_0^2=d^{o(1)} .
$$

**两端都出现且 $A/B\notin\mathbb Q$。** 因 $\tau_1,\ldots,\tau_h$ 生成 $G$，可取其中一个 $\tau$，使

$$
W=A\,\tau B-(\tau A)B\ne0 .
$$

若 $\rho(\sigma)=\rho(\sigma\tau)$，将 (5) 第一式分别用于 $\sigma,\sigma\tau$。算 $\sigma W$ 时两个带 $\sqrt d/u$ 的主项相消，由 (5) 对 $B$ 的界得到

$$
|\sigma W|\le \frac{2C^2}{\sqrt{tu}}\sqrt{\frac ut}=\frac{2C^2}{t}.
$$

在余下比例恰为 $\theta_h$ 的嵌入上，由 (5) 第二行直接得 $|\sigma W|\le2C^2\sqrt d/t$。对非零整元 $Q_0^2W$ 取绝对范数后开 $m_H$ 次方，得到

$$
1\le 2 C^2 Q_0^2\, d^{\theta_h/2}/t,\qquad
t\le d^{\theta_h/2+o(1)} .
\tag{6}
$$

三种情形都给出 (6) 的最后一个界。若 $u,v>1$，则由 $a_0tu\in V$，在 (1) 的定义中可以取外部因子 $a_0t$。这将给出

$$
d^\varepsilon\le M(d)\le a_0t\le d^{\theta_h/2+o(1)},
$$

与 (3) 矛盾。所有界均对组及 $x$ 一致，所以每个出现的根式要么与 $d$ 互素，要么含有 $d$ 的全部素因子。后一种写成 $\sqrt d\sqrt e$ 时，$e\in V$ 且 $(e,d)=1$。故 $x\in E_d$，再由整性即得结论。$\square$

这里允许 $K$ 严格大于 $E_d$。两种大小约束将所需的竞争表示限制在 $E_d$ 中，下一节只须在该域内使用相对整基。

## 4. 在整个整数环上逐行数恢复矩阵

给定一个有限行矩阵 $Z_0$，称任意满足 $Z^{\mathsf T}Z=Z_0^{\mathsf T}Z_0$ 的矩阵 $Z$ 为其 Gram 矩阵的表示。以下表示的条目均要求在 $\mathcal O_K$ 中。所用的列合并步骤与[多列专化](mq-affine-shifts.md)第 2 节相同，此处写出在下降引理之后的论证。

### 4.1. 相对整基与平移

$B_d$ 的任一数域都在每个 $p\mid d$ 不分歧，因为它包含在有限个于该奇素数不分歧的二次域的合成域中。特别地 $\sqrt d\notin B_d$。又有 $H\subseteq B_d$。置

$$
\theta_d=(\delta+\sqrt d)/2,\qquad
\theta_d^2-\delta\theta_d+(\delta^2-d)/4=0 .
$$

常数项为整数。$1,\theta_d$ 的相对判别式为 $d$，在 $B_d$ 中包含 $H$ 的任一数域上生成平方自由理想。由第 2 节所用的局部判据，这是一组相对整基。任一 $E_d$ 中的整元都在这样的某个有限层添入 $\sqrt d$ 后得到，故

$$
\mathcal O_{E_d}=\mathcal O_{B_d}\oplus\theta_d\mathcal O_{B_d}.
\tag{7}
$$

对每个 $d$ 选一个 $a_d\in\mathcal O_H$，满足

$$
\left|\sigma a_d+\frac{\sigma\delta}{2}
               -\rho(\sigma)\frac{\sqrt d}{2}\right|\le C_H
\qquad(\sigma\in G).
\tag{8}
$$

其中 $C_H$ 与 $d$ 无关。事实上，一组整基的实嵌入矩阵可逆。把目标向量按这组列向量表示，再把系数分别舍入到最近整数，误差的每个坐标都不超过对应行绝对值之和的一半。

### 4.2. 合并引理

给定有限多个 $2l$ 列的输入矩阵，条目属于 $K$ 中某个固定数域的整数环。将每个矩阵的列按两半记为 $U_1,\ldots,U_l,V_1,\ldots,V_l$，设全部列在每个实嵌入下的欧氏范数平方都不超过 $H_0\ge1$。按第 1 节可取充分大的 $d$ 使先前的条目都在 $B_d$ 中。选定普通整数 $c_1,\ldots,c_l$，使

$$
|c_j-c_k|>2H_0\qquad(j\ne k).
$$

另给定一个固定非空有限集 $\mathcal A\subseteq\mathcal O_H$。对 $z\in\mathcal A$，令

$$
t_j=\theta_d+a_d+c_j+z,\qquad Y_j=U_j+t_j V_j.
\tag{9}
$$

**合并引理。** 在偏移量与 $\mathcal A$ 固定后，对充分大的 $d$，对全部给定输入、全部 $z\in\mathcal A$、任意给定的行数，(9) 从原 Gram 矩阵在 $\mathcal O_K$ 上的表示集到合并后 Gram 矩阵在 $\mathcal O_K$ 上的表示集给出双射。

**证明。** 对 $B_d$ 的每个实嵌入，标记使 $\sqrt d$ 符号为 $-\rho(\sigma)$ 的延拓为负支，另一支为正支，其中 $\sigma$ 是在 $H$ 上的限制。由 (8)，可取与 $d$ 无关的 $R_0\ge1$ 使

$$
1+|t_j^-|\le R_0,\qquad |t_j^+-t_j^-|=\sqrt d,\qquad
1+|t_j^+|\le \sqrt d+R_0 .
$$

要求 $\sqrt d>8H_0R_0$。合并列的范数在小支上至多为 $\sqrt{H_0}R_0$，在另一支上至多为 $\sqrt{H_0}(\sqrt d+R_0)$。所有竞争表示都有相同的列平方范数，故其中每个条目均满足 (4)，常数可统一取 $\sqrt{H_0}(1+R_0)$。合并前所有表示的条目绝对值在各处至多为 $\sqrt{H_0}$，也满足同一条件。由第 3 节，合并前后的全部表示都在 $\mathcal O_{E_d}$ 上。

进一步，合并前的每个表示条目 $x$ 按 (7) 写成 $u+\theta_d v$。两支作差得 $v\in\mathcal O_{B_d}$ 的各实像绝对值至多为 $2\sqrt{H_0}/\sqrt d<1$。由非零整元的绝对范数至少为一，必有 $v=0$。因此合并前全部表示均在 $\mathcal O_{B_d}$ 上。

正向代入只用原列之间的内积。反向由 (7)，任一合并后的竞争表示均可唯一写成 $Y_j'=U_j'+t_j V_j'$，系数列在 $\mathcal O_{B_d}$ 上。用 $\Delta$ 记带撇内积减去原内积。对固定补域嵌入，列的两支之差为 $\pm\sqrt d\,V_j$，符号与 $j$ 无关，带撇列也有相同公式。展开两列的两支之差的内积并相减，同支的项由 Gram 相等消去，余下四个异支项给出

$$
|\Delta\langle V_j,V_k\rangle|
\le\frac{4H_0R_0(\sqrt d+R_0)}d<1 .
$$

此式对每个嵌入成立，故所有这些整差为零。写

$$
A=\Delta\langle U_j,U_k\rangle,\qquad
B=\Delta\langle V_j,U_k\rangle,\qquad
C=\Delta\langle U_j,V_k\rangle .
$$

由 $A+t_j B+t_k C=0$ 比较 $1,\theta_d$ 的系数，得到

$$
B+C=0,\qquad A+(c_j-c_k)B=0 .
$$

当 $j=k$ 时 $B=C$，所以三个差均为零。已恢复 $U_j$ 的平方范数，故对任意 $j,k$，由 Cauchy 不等式，$A$ 的各实像绝对值至多为 $2H_0$。当 $j\ne k$ 时，偏移间距给出 $B$ 的各实像绝对值严格小于一，所以 $B=0$，继而 $A=C=0$。原 Gram 全部恢复，证明双射。所有估计都与表示行数无关。$\square$

## 5. 精确次数、唯一表示与完全正规性

固定 $D=2^{h+b}$，其中 $b\ge1$ 充分大，令 $m=2^b$。由[全实整数环上的唯一表示定理](mq-exact-length.md)第 1 节，可取

$$
n=\left\lfloor\frac{e^{-10^7}m^2}{2(\log m)^2}\right\rfloor
$$

个非零整数行向量 $u_i\in\{0,\pm1\}^m$。对每个 $I\subseteq[n]$，矩阵 $G_I=\sum_{i\in I}u_i^{\mathsf T}u_i$ 在 $\mathcal O_K$ 上的全部表示都等价于原表示，允许行置换、独立变号和增删零行。各 $G_I$ 两两不同。因为 $h$ 只依赖于 $\varepsilon$，故 $n\ge c_\varepsilon D^2/(\log D)^2$。

### 5.1. 让一个整数参数同时适用于各轮

选取最后分量等于一的整数列 $v$，使 $a_I=v^{\mathsf T}G_Iv$ 两两不同。事实上，对每个 $I\ne I'$，非零对称矩阵 $G_I-G_{I'}$ 所给的齐次二次式在 $v_m=1$ 上仍不恒为零。有限多个非零多项式之积不能在整个整数格上为零，故这样的 $v$ 存在。取 $P=(e_1,\ldots,e_{m-1},v)$，其中 $e_j$ 为标准单位列。由于 $\det P=1$，将原行换成 $u_iP$，对每个行数都可用 $P^{-1}$ 还原全部表示。

对 $a\in V_H$ 记 $\beta_a=\sqrt a$，这些元素组成 $H$ 的一组有理基。令

$$
\eta=\sum_{a\in V_H}\beta_a,\qquad
R=1+2bD\,4^n,\qquad
\mathcal A=\{Z\eta: Z=0,1,\ldots,R-1\}.
$$

因为 $\beta_a\beta_{a'}$ 是 $\beta_{a\oplus a'}$ 的正有理倍数，$\eta$ 的每个正整数次幂在这组基上的全部坐标均严格为正。

将 $m$ 列依次对半合并 $b$ 轮。每轮用同一个整数变量 $Z$，取第 4 节的 $z=Z\eta$。第 $j$ 轮的乘子为

$$
t_{j,\nu}(Z)=\frac{\delta+\sqrt{d_j}}2+a_{d_j}+c_{j,\nu}+Z\eta .
\tag{10}
$$

先对上一轮的全部允许参数、所有子集、各列和各实嵌入取共同上界 $H_0$，再选该轮的偏移 $c_{j,\nu}$，最后从子列中取充分大的 $d_j$，同时避开 $H$ 及此前选取的所有支撑。前面输入只有有限多个，且位于固定数域内，故第 4 节的选择可以统一做到。这样 (10) 中除 $Z$ 外的一切量都与最终所取的参数值无关。

令

$$
F=H(\sqrt{d_1},\ldots,\sqrt{d_b}) .
$$

由支撑不交，$[F:\mathbb Q]=2^{h+b}=D$。最终各行给出整元 $y_i(Z)\in\mathcal O_F$。连续的表示双射与行置换、变号及增删零行相容。因此每个允许的 $Z$ 和每个子集 $I$ 都有第 1 节的全部表示唯一性及精确长度，竞争表示的条目可在整个 $\mathcal O_K$ 中选取。

### 5.2. 同时避免各根式坐标为零

采用 $F$ 的有理基

$$
\beta_a\prod_{j\in J}\sqrt{d_j}\qquad(a\in V_H,\ J\subseteq[b]).
$$

在两半列按对应位置合并时，原来只有最后一个坐标在每一轮都落入后一半。该坐标的乘子 $T_*(Z)$ 是各轮各取一个 (10) 所得的乘积。其他原坐标的乘子都至多含 $b-1$ 个因子。故对 $I\ne I'$，

$$
S_I(Z)-S_{I'}(Z)=(a_I-a_{I'})T_*(Z)^2
      +\text{至多含 }2b-1\text{ 个因子的各乘积的整数线性组合}.
$$

取 $\prod_{j\in J}\sqrt{d_j}$ 对应的 $H$ 系数。其关于 $Z$ 的次数至多为 $2b-|J|$，因为每个 $j\in J$ 至少要从该轮取一次 $\sqrt{d_j}/2$。这个次数的系数只能来自第一项，恰为

$$
(a_I-a_{I'})\,\eta^{2b-|J|}.
$$

确实，从 $T_*(Z)^2$ 中每个 $j\in J$ 对应的两份因子中任选一份取根式，选择数恰好抵消所有 $1/2$，其余因子均取 $Z\eta$。由于 $2b-|J|\ge b\ge1$，上述系数的全部 $\beta_a$ 坐标均非零。

所以每个差的每个有理基坐标都是非零多项式。至多 $D\,4^n$ 个多项式，每个次数至多 $2b$，总共排除的整数参数少于 $R$ 个。可选同一个允许的 $Z$ 避开全部零点。固定此值后，任一差的常数坐标非零，乘以 $D$ 就是该差的迹，因为其他基向量都被某个自同构变号。因此不同子集的迹互异。

最后记 $\Gamma=\operatorname{Gal}(F/\mathbb Q)$，把上述基按其根式特征记为 $(s_\chi)_{\chi\in\widehat\Gamma}$。对任一差 $\alpha=\sum_\chi c_\chi s_\chi$，有 $c_\chi\in\mathbb Q^\times$。给定任一中间域 $E$，令 $\Lambda=\operatorname{Gal}(F/E)$。对每个 $\Lambda$ 的特征 $\psi$，有

$$
\frac1{|\Lambda|}\sum_{\sigma\in\Lambda}\psi(\sigma)\sigma(\alpha)
=\sum_{\chi|_\Lambda=\psi}c_\chi s_\chi\ne0 .
$$

每个 $\psi$ 都能延拓至 $\Gamma$，因为二元向量空间的子空间上的线性泛函可延拓到全空间。右边因此非空，且基向量在 $\mathbb Q$ 上线性无关。不同 $\psi$ 对应的非零投影在 $E$ 上线性无关，逐个施加特征投影即可验证。它们共有 $|\Lambda|=[F:E]$ 个，均在 $\alpha$ 的 $\Lambda$ 共轭的 $E$ 线性包内，故这些共轭是 $F$ 的一组 $E$ 基。取 $I'=\varnothing$ 即给出非空子集和的完全正规性，进而得到 $\mathbb Q(S_I)=F$。

在前 $b-1$ 轮及 $H$ 固定后，最后一轮仍可选无穷多个两两互素的 $d_b$。每个选择都引入其他选择未使用的奇素因子，在对应的域中分歧而在其他域中不分歧，故得到无穷多个不同的 $F$。定理得证。

## 6. 适用范围

第 3 节的估计只使用两支大小、固定辅助域的多数符号及整元分母界。把估计转换为在 $E_d$ 中的表示，依赖于 (1)。下面给出一个不满足 (1) 的无限域。

选取两两互异的奇素数 $s_0,s_1,\ldots$ 及 $p_1,p_2,\ldots$，使得

$$
d_j=p_j s_{j-1}s_j,\qquad \log d_{j-1}=o(\log p_j)\quad(j\to\infty).
$$

每一步在此前数据固定后选充分大的新素数 $p_j$ 即可。令 $V$ 为这些 $d_j$ 张成的空间。各字含有其独有的 $p_j$，故它们独立。任取非平凡字 $d$，设其展开中使用的最大下标为 $j\ge2$。它含有 $p_j$，且与 $d_{j-1}$ 必有交集。若展开中使用了 $d_{j-1}$，则共有 $p_{j-1}$。若未使用，则共有 $s_{j-1}$，因为该素数只出现在两个相邻生成字中。因此 $u=(d,d_{j-1})$ 是 $d$ 的非平凡真因子，且

$$
M(d)\le d_{j-1}/u\le d_{j-1}=d^{o(1)} .
$$

最后一步用 $d\ge p_j$，且只有有限多个字的最大下标有给定上界。故这个无限域对任何固定 $\varepsilon>0$ 都不满足定理的假设。这里仅说明分割条件的局限，该例中近二次长度见证的存在性仍需另行研究。
