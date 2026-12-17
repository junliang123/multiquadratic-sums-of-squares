# 两类分式理想与素因子反复重叠时的唯一平方和

2026 年 12 月 16 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文将[相邻层共享素数的构造](mq-chain.md)推广到后续根式可反复使用旧素数的情形。新根式的系数有时只能恢复到一个分式理想中。把这类列也作为下一次合并的输入，可在不增加每轮域次数的条件下继续恢复。矩阵存在性输入为[全实整数环上的唯一表示定理](mq-exact-length.md)第 1 节。

## 1. 假设与结论

设 $w_i$ 为一列奇正平方自由数，其平方类在 $\mathbb Q^\times/\mathbb Q^{\times2}$ 中线性无关。令

$$
K_0=\mathbb Q,\qquad
K_i=\mathbb Q(\sqrt{w_1},\ldots,\sqrt{w_i}),\qquad
K=\bigcup_{i\ge1}K_i .
$$

根号取指定实嵌入下的正值。以 $\oplus$ 表示平方自由数的素因子集合的对称差。令 $V_i$ 为前 $i$ 个字张成的平方类空间，$V=\bigcup_i V_i$，均以正平方自由数为代表。令 $Q_0=1$，$P_i$ 为 $w_i$ 中不整除 $Q_{i-1}$ 的全部素因子的乘积，$Q_i=Q_{i-1}P_i$。

假定每层可选一枚素数 $q_i\mid P_i$ 及实数 $L_i\ge1$，使

$$
e\in V,\ q_i\mid e\quad\Longrightarrow\quad
\gcd(e,P_i)\ge L_i .
\tag{1}
$$

另要求

$$
\frac{L_i}{4^i Q_{i-1}}\longrightarrow\infty,\qquad
\frac{P_i}{Q_{i-1}^2}\longrightarrow\infty .
\tag{2}
$$

例如，若每个 $P_i$ 中有一个非空素数块，其素数都不出现在其他生成字中，则可任取块内一枚为 $q_i$，取整个块的素数乘积为 $L_i$。条件 (1) 也允许该块上的投影有更高维数。

**定理。** 对每个充分大的二幂 $D=2^{b+1}$，$K$ 中有无穷多个不同的 $D$ 次子域 $F$，每个都能取

$$
n\ge c\,D^2/(\log D)^2
$$

个非零且模符号互异的 $y_i\in\mathcal O_F$，其中 $c>0$ 是绝对常数。令 $S_I=\sum_{j\in I}y_j^2$，$I\subseteq[n]$。可同时做到以下各点。

1. 在整个 $\mathcal O_K$ 中，每个 $S_I$ 的全部有限平方和表示都由给定表示经过置换、逐根变号及增删零项得到，最短长度恰为 $|I|$。
2. 任意非空有限个差 $S_I-S_J$（各因子 $I\ne J$，允许重复）的乘积在 $F/\mathbb Q$ 上完全正规，即对每个中间域 $E$，它在 $\operatorname{Gal}(F/E)$ 下的共轭构成 $F$ 的一组 $E$ 基。其绝对值在指定实嵌入下严格大于其余共轭的绝对值。不同子集和的迹互异。

本文允许在整个上层 $K$ 中竞争。结论针对可以选择的子域，未给出对任意同次数子域的统一估计。

## 2. 生成字的规范化和极限支撑

先按顺序逐层改写生成字。对第 $i$ 个字，依次从 $i-1$ 向下到 1，若当前字含 $q_j$，就加上已经改写的第 $j$ 个字，消去 $q_j$。较早的字不含后面各层的新素数，故不重新引入已消去的 $q_j$。这是可逆的三角形换基，保持各 $K_i,V_i,P_i,Q_i$ 以及 (1)、(2) 不变。仍记所得字为 $w_i$。于是 $q_j$ 只在 $w_j$ 中出现。

固定一个模四同余的无穷子列，取其中一项为 $R$，并在其后的子列中用对角选取，使每个固定素数的出现与否最终恒定。记选出的无穷下标集为 $\mathcal N$。令 $H_i\mid Q_i$ 等于沿此子列最终恒定的 $\gcd(w_n,Q_i)$，置 $H_0=1$。因此 $H_i\mid H_{i+1}$，且 $H_i$ 不含任何 $q_j$。不要求这些 $H_i$ 的乘积或并集有限。以后所选的合并层均在 $\mathcal N$ 中，且晚于 $R$ 所在层。

对 $M\mid Q_i$，若

$$
\frac{P_j}{\gcd(M,P_j)}\ge L_j
\qquad(1\le j\le i),
\tag{3}
$$

就称 $M$ 满足补集下界。若 $M$ 是某个 $e\in V$ 在 $Q_i$ 中的素因子投影，且不含 $q_1,\ldots,q_i$，则 (3) 成立。事实上，$w_j\oplus e$ 属于 $V$，含 $q_j$，并且在 $P_j$ 上的投影恰是 $M$ 在该块内的补集。由 (1) 即得。特别地，$1,H_i$ 都满足 (3)。两个这样的无标记素数投影的对称差仍是这样的投影，这一点将用于允许未稳定的中间层。

## 3. 两种列及加权迹降层

当 $M\mid Q_i$ 时，令

$$
\mathcal I_i(M)=\{x\in K_i: Mx^2\in\mathcal O_{K_i}\}.
$$

这是一个分式理想。确实，在各有限素位按 $v_q(q)=2$ 归一赋值，$q\mid M$ 时条件为 $v_q(x)\ge-1$，其余处要求 $v_q(x)\ge0$。这些条件在每个 $q$ 上方的全部素位同时使用。由此 $x,y\in\mathcal I_i(M)$ 蕴含 $Mxy\in\mathcal O_{K_i}$。若 $t\le i$，则

$$
\mathcal I_i(M)\cap K_t=\mathcal I_t(\gcd(M,Q_t)).
\tag{4}
$$

这是因为 $M$ 中不整除 $Q_t$ 的素数为奇数，在 $K_t$ 不分歧，所以对 $K_t$ 内的非零元素，其上述赋值为偶整数，不能取 $-1$。不分歧性由 $K_t$ 是有限个在该素数处不分歧的二次域的合成域得到。

设

$$
\mathcal L_0=\mathcal O_K,\qquad
\mathcal L_1=\bigcup_i\mathcal I_i(H_i).
$$

按 (4)，第二个并集递增，且在 $K_i$ 上的限制正是 $\mathcal I_i(H_i)$。称一列为 0 型或 1 型，是指其条目分别要求属于 $\mathcal L_0$ 或 $\mathcal L_1$。给定矩阵的列类型后，竞争表示必须逐列服从相应要求。不同列可以有不同类型。最终的单列将为 0 型。

记 $T$ 为归一化绝对迹，在任一容纳被取迹元素的数域内取有理迹再除以次数。若 $x\in\mathcal I_t(M)$，写

$$
x=\sum_{e\in V_t} c_e\sqrt e,\qquad c_e\in\mathbb Q .
$$

用根式的符号特征对全部共轭加权求和，得 $2^t c_e\sqrt e\in\mathcal I_t(M)$。因此 $M4^tc_e^2 e$ 是有理整数。$M,e$ 均平方自由，逐素数比较得

$$
2^t c_e\gcd(e,M)\in\mathbb Z,\qquad
T(x^2)=\sum_e e c_e^2.
\tag{5}
$$

第二式来自特征正交性。

**加权迹引理。** 给定一个有限列向量 $X$，其条目在 $\mathcal I_t(M)$，$M$ 满足 (3)。设 $t\ge1$ 是容纳全部条目的最小层，$\lambda=T(X\cdot X)$，$M'=\gcd(M,Q_{t-1})$，$h=\gcd(M,P_t)$。若正整数 $a$ 使 $a4^t M'\lambda$ 为整数，则

$$
a4^t M'\lambda\ge P_t/h\ge L_t .
\tag{6}
$$

事实上，按 (5) 写 $2^t X=\sum_{e\in V_t} b_e\sqrt e/\gcd(e,M)$，$b_e$ 为整数列。于是

$$
4^t M'\lambda
=\sum_{e\in V_{t-1}}\frac{M'e}{\gcd(e,M')^2}\|b_e\|^2
+\frac{P_t}{h^2}\sum_{\substack{e=P_t u\\e\in V_t}}
             \frac{M'u}{\gcd(u,M')^2}\|b_e\|^2 .
\tag{7}
$$

每个新出现的根式都含整个 $P_t$，且 $u\mid Q_{t-1}$。两个和均为非负整数，第二个和为正。乘以 $a$ 后，第二项是正整数，且因 $\gcd(P_t/h,h)=1$，它是 $P_t/h$ 的倍数。由此得 (6)。

有两个用法。

* 若 $\lambda$ 来自预先固定的有限个有理数，取 $a$ 为它们的公共分母。由 (2)、(6)，全部条目都落在某个固定的 $K_s$ 内，$s$ 与列的行数无关。即使最初给出的理想在更高层，先用 (4) 限制到最小层即可。
* 若目标列 $Y$ 在 $K_i$ 内，类型为 $\epsilon\in\{0,1\}$，并且
  $$
  H_i^\epsilon\,T(Y\cdot Y)\le C Q_i ,
  \tag{8}
  $$
  其中 $C$ 固定，则对充分大的 $i$，所有同类型、同平方范数的列都落在 $K_i$。否则设竞争列的最小层为 $t>i$。此时 $M'=H_{t-1}^\epsilon$，而 $2^i H_i^\epsilon T(Y\cdot Y)$ 为整数，因为 $H_i^\epsilon(Y\cdot Y)$ 为 $K_i$ 的整元。故可在 (6) 取 $a=1$。由 $M'/H_i^\epsilon\le Q_{t-1}/Q_i$ 得 $4^t M' T(Y\cdot Y)\le C4^t Q_{t-1}<L_t$，矛盾。

## 4. 单轮合并的参数及局部条件

给定有限批输入矩阵，要求各矩阵的列数相同，同一列位置在各矩阵中采用相同类型。每个矩阵有若干对列 $U_j,V_j$，其类型分别为 $\epsilon_j,1-\epsilon_j$，$j=1,\ldots,l$。输出列 $Y_j$ 的类型为 $\epsilon_j$。设所有输入列的平方范数在每个实嵌入下均不超过 $B_0\ge1$。以下选择在输入固定后进行。

由第 3 节的第一个用法，存在 $s$ 使所有输入表示的列都落在 $K_s$。事实上，只要分别有给定列的平方范数就足够。把 $s$ 取得也包含 $R$ 所在层。记 $H_*=H_s$。取 $i\in\mathcal N$ 充分大，令 $i>s$，$\gcd(w_i,Q_s)=H_*$。这个等式只在固定的前 $s$ 层要求。对每个输出位置，先省略下标 $j$，记类型为 $\epsilon$，置

$$
P=P_i,\quad Q=Q_{i-1},\quad B=\gcd(w_i,Q),\quad w_i=PB,
\qquad A=H_{i-1}^{\epsilon},\qquad
h=(H_i/H_{i-1})^{\epsilon},
$$

$$
D_0=\gcd(A,B),\qquad C=A\oplus B=\frac{AB}{D_0^2},
\qquad t=\frac{\sqrt{w_i}}{hD_0},\qquad u=|t|
\tag{9}
$$

其中 $u$ 指指定实嵌入下的绝对值。这样

$$
u^2=\frac{PC}{h^2 A},\qquad
A,C\mid Q,\qquad Ah=H_i^\epsilon,\qquad P/h\ge L_i .
\tag{10}
$$

$A,B$ 都是第 2 节所说的不含旧标记素数的投影，故 $C$ 满足 (3)，且

$$
\gcd(A,Q_s)=H_*^\epsilon,\qquad
\gcd(C,Q_s)=H_*^{1-\epsilon}.
\tag{11}
$$

只要 $s$ 最初按输入列平方范数的有限集合及 (2)、(6) 选取，上述固定层结论也适用于 $\mathcal I_{i-1}(C)$ 中有同样平方范数的列。

选取 $c_j$ 为 $H_*$ 的正奇倍数，$z_j$ 为 $H_*$ 的非负整数倍，令

$$
s_j=\frac{c_j\sqrt R}{2}+z_j,\qquad
Y_j=U_j+(s_j+t_j/2)V_j .
\tag{12}
$$

这里 $t_j$ 按 (9) 取决于类型。因 $H_*\mid Q_s$ 为奇数，$c_j$ 本身也是奇数。第 6 节将使 $c_j\sqrt R$ 与 $u_j$ 的差、$z_j$ 的大小在 $i$ 变化时均有界。

**局部分解。** 用 $\mathcal I_i^{\rm odd}(M)$ 表示只要求满足全部奇素位条件的集合，暂时不限制 2 上方的素位。若 $Y'=a'+t V'/2$ 是 $K_i/K_{i-1}$ 的唯一分解，则

$$
Y'\in\mathcal I_i^{\rm odd}(Ah)
\quad\Longleftrightarrow\quad
a'\in\mathcal I_{i-1}^{\rm odd}(A),\quad V'\in\mathcal I_{i-1}^{\rm odd}(C).
\tag{13}
$$

为证明它，令 $\tau$ 为翻转 $\sqrt{w_i}$、固定 $K_{i-1}$ 的对合。对奇素位，取 $Y'$ 的两个投影 $(Y'\pm\tau Y')/2$ 均保持相应的局部条件，这里同时考虑该素数上方的全部素位。常数投影由 (4) 给出。对另一投影，在旧素数 $q\mid Q$ 处按 $v_q(q)=2$ 计，$t$ 的赋值是 $\mathbf1_{q\mid B}-2\mathbf1_{q\mid D_0}$。要求 $v_q(tV')\ge-\mathbf1_{q\mid A}$ 恰等价于 $v_q(V')\ge-\mathbf1_{q\mid C}$。在新素数 $q\mid P$ 处，$t$ 的赋值是 $1-2\mathbf1_{q\mid h}$，而 $V'$ 属于在此不分歧的旧域，赋值为偶整数。因此无论 $q\mid h$ 与否，条件都是 $v_q(V')\ge0$。其余奇素位 $t$ 为单位。这也证明了反向蕴含。

在 2 处，$t^2=w_i/(hD_0)^2\equiv R\bmod4$，因为所有分母为奇数且 $w_i\equiv R\bmod4$。故 $\theta=(t+\sqrt R)/2$ 在 2 处整，其首一方程为

$$
X^2-\sqrt R X+(R-t^2)/4=0 .
$$

相对判别式 $t^2$ 在 2 处是单位，局部指数判据给出 $1,\theta$ 在 2 处为相对整基。$s_j-\sqrt R/2$ 在 2 处整，故 $1,s_j+t/2$ 同样为相对整基。

现在对任一输入表示，由 (11) 知 $V_j\in\mathcal I_{i-1}(C)$。且 $s_jV_j$ 在所有奇素位都整，因为 $H_*$ 清除了固定层允许的分母。由 (13) 和二进整基知 (12) 的输出符合要求。反向若输出表示已落在 $K_i$ 中，则由 (13) 及二进整基，可断言

$$
V'_j\in\mathcal I_{i-1}(C),\qquad
2a'_j\in\mathcal I_{i-1}(A),\qquad
U'_j=a'_j-s_j V'_j\text{ 在 2 处整}.
\tag{14}
$$

此时尚不能直接断言 $U'_j$ 在奇素位符合要求，因为 $V'_j$ 还可能在第 $s+1$ 至第 $i-1$ 层含有额外分母。下面先还原其平方范数。

## 5. 对角项的恢复

先约定偏移满足某个固定的界，在指定实嵌入下有

$$
|s_j-u_j/2|\le M_0,\qquad
|c_j\sqrt R-u_j|+z_j\le 2M_0 .
\tag{15}
$$

第 6 节会具体给出取法。对旧域的任一实嵌入，取使 $\sqrt{w_i}$ 与 $\sqrt R$ 异号的延拓为小支，另一延拓为大支。令 $M=2M_0+1$。由 (15)，小支上 $1+|s_j+t_j/2|\le M$，大支上 $1+|s_j+t_j/2|\le u_j+M$。故目标输出列在两支的范数分别至多为 $\sqrt{B_0}M$ 和 $\sqrt{B_0}(u_j+M)$。由 (10)，

$$
Ah\,T(Y_j\cdot Y_j)\ll_{B_0,M}Ah(1+u_j^2)
=Ah+\frac{PC}{h}\le2Q_i .
$$

所以第 3 节的第二个用法适用。任一输出表示都已落在 $K_i$ 中，可按 (14) 分解。

固定一列，省略下标。令 $D_a,D_V$ 分别为 $a'\cdot a'-a\cdot a$ 和 $V'\cdot V'-V\cdot V$，其中 $a=U+s_j V$。比较输出平方范数的常数项和翻号项，得

$$
4A D_a+\frac{P}{h^2} C D_V=0,\qquad
a'\cdot V'=a\cdot V .
\tag{16}
$$

由 (14)，$4A D_a$ 与 $C D_V$ 都是旧域整元。由 (16) 知 $(P/h)C D_V$ 被 $h$ 整除，而 $\gcd(P/h,h)=1$。因此

$$
(C/h)D_V\in\mathcal O_{K_{i-1}} .
\tag{17}
$$

在两支下的列之差等于 $\pm u V$，带撇列也同样。以差的平方范数相减，同支项因输出平方范数相同而抵消。余下的异支项由两支列范数界得到，在任一旧域实嵌入 $\sigma$ 下，

$$
|\sigma D_V|\le4B_0 M(u+M)/u^2 .
$$

乘上 (17) 的因子并用 (10)，得到

$$
\begin{aligned}
|\sigma((C/h)D_V)|
&\le4 B_0 M\left(\sqrt{AC/P}+\frac{M A h}{P}\right)\\
&\le4 B_0 M\left(\frac{Q}{\sqrt P}+\frac{M Q}{L_i}\right)
\longrightarrow0 .
\end{aligned}
\tag{18}
$$

由非零整元的绝对范数至少为一，得 $D_V=0$。即使 $u$ 很小也可使用这一估计。大分母正是 (17) 中额外整除性的来源。

由 $V'$ 的平方范数已恢复及第 3 节第一个用法，$V'$ 落在 $K_s$ 中。再由 (11)、(14)，$V'$ 属于规定的 $1-\epsilon$ 型。此时 $s_jV'$ 在奇素位整，故 $U'=a'-s_jV'$ 在奇素位满足 $\mathcal I_{i-1}(A)$ 的条件。结合二进条件，得 $U'\in\mathcal I_{i-1}(A)$。由 (16) 的第二式及 $D_V=0$，展开 $U'=a'-s_jV'$ 后得到

$$
U'\cdot U'=U\cdot U,\qquad U'\cdot V'=U\cdot V .
$$

于是 $U'$ 也落在 $K_s$，并由 (11) 属于规定的 $\epsilon$ 型。这就恢复了每一对的三个对角块内积。

## 6. 混合类型之间的交叉项和偏移选择

各列在第 5 节末尾已具有给定平方范数，且在 $K_s$ 上符合各自类型。因此任意两列的内积差 $\Delta$ 都满足

$$
H_*\Delta\in\mathcal O_{K_s},\qquad
|\sigma\Delta|\le2B_0\quad\text{对所有实嵌入}.
$$

这是两个条目都属于 $\mathcal I_s(H_*)$ 及 Cauchy 不等式的结果。故在指定实嵌入下，若 $\Delta\ne0$，取绝对范数得

$$
|\Delta|\ge\eta,\qquad
\eta=H_*^{-1}(2B_0H_*)^{1-2^s}.
\tag{19}
$$

下界不依赖 $i$ 和竞争行数。

先按 $u_j$ 从大到小排列，并列者任意排序，令 $e_j=s_j-u_j/2$ 取指定实嵌入下的数值。要求

$$
e_j>4B_0/\eta,\qquad e_k-e_j>4B_0/\eta\quad(j<k).
\tag{20}
$$

可令 $c_j$ 为距 $u_j/\sqrt R$ 最近的 $H_*$ 的正奇倍数，再取 $z_j=j N H_*$，其中整数 $N$ 预先固定得足够大，$j$ 从 1 开始。因为 $|c_j\sqrt R-u_j|\le H_*\sqrt R$，可同时满足 (15)、(20)，$M_0$ 也只依赖已有输入及固定层。这里排序只影响偏移的分配，无需改变原列的配对关系。若希望每个 $s_j$ 都是纯 $\sqrt R$ 倍数，也可令 $z_j=0$，在上述最近奇倍数的基础上给 $c_j$ 加 $2jNH_*$，仍满足两式。还可加入预先给定有限集中的整平移，只要保留 (12) 的倍数条件并把间距相应加大。

固定 $j<k$，写

$$
\alpha=\Delta\langle U_j,U_k\rangle,\quad
\beta=\Delta\langle V_j,U_k\rangle,\quad
\gamma=\Delta\langle U_j,V_k\rangle,\quad
D'=\Delta\langle V_j,V_k\rangle .
$$

这里 $\Delta$ 代表竞争内积减去原内积。因 $t_k/t_j=u_k/u_j=w$ 为正有理数且 $0<w\le1$，在输出内积差中比较 $\sqrt{w_i}$ 的系数，得

$$
\beta+w\gamma+(s_k+w s_j)D'=0.
$$

在指定实嵌入下 $s_k+w s_j\ge e_k>4B_0/\eta$，而 $|\beta+w\gamma|\le4B_0$，故 (19) 迫使 $D'=0$。于是 $\beta=-w\gamma$。比较剩余常数项即得

$$
\alpha+(s_k-w s_j)\gamma=0 .
$$

由 $u_k=w u_j$，

$$
s_k-w s_j=e_k-w e_j\ge e_k-e_j>4B_0/\eta .
$$

再用 (19)，得 $\gamma=0$，从而 $\alpha=\beta=0$。这同时处理了同类型与不同类型的两列。

综上，对预先固定的有限批矩阵，先由各输入列的平方范数取 $s$ 和 $B_0$，再固定 (19)、(20) 所需的间距和 (15) 的误差上界，最后沿 $\mathcal N$ 选充分大的 $i$，使 (11) 成立，并使 (8)、(18) 的结论适用。各输入表示都在 $K_s$，故由相对基作的反向分解会拆回原列。反过来，任一输出表示经上面的论证都给出合适类型的输入表示。于是 (12) 对每个有限行数给出表示集之间的双射，且与置换行、变号、增删零行相容。

## 7. 从两类型的矩阵到一个整元

取 $b\ge3$ 充分大，$D=2^{b+1}$，$m=2^{b-1}=D/4$。由[矩阵定理](mq-exact-length.md)可取

$$
n=\left\lfloor\frac{e^{-10^7}m^2}{2(\log m)^2}\right\rfloor
$$

个非零且模符号互异的行 $u_i\in\{0,\pm1\}^m$，使所有子集 Gram 矩阵 $G_I=\sum_{i\in I}u_i^{\mathsf T}u_i$ 两两不同，在 $\mathcal O_K$ 上均有全行数唯一表示。为第 8 节的同号结论，先作一次整幺模换列。以下简述[同号换列](mq-even-products.md)的取法。

对每个差 $A=G_I-G_J$，$I\ne J$，非零齐次二次式 $v^{\mathsf T}Av$ 限制到 $v_1=1$ 后仍不恒为零。其有限乘积是非零多项式，可在某个整数点同时避零。取这样的 $v$ 并置

$$
P=(v,Nv+e_2,\ldots,Nv+e_m).
$$

这是整幺模矩阵。对每个 $A$，$P^{\mathsf T}AP$ 的全部条目作为 $N$ 的多项式，首项系数均为 $v^{\mathsf T}Av$。故可取一个充分大的正整数 $N$ 使每个非零差的所有条目严格同号，符号可依赖于该对子集。用 $u_iP$ 作新行，由 $P^{-1}$ 保整知全部子集的表示唯一性保留。

把 $2^b$ 个列位置标为 $[b]$ 的全部子集 $B$，其类型取 $|B|\bmod2$。在偶数大小的位置放上这 $m$ 列，在奇数大小的位置全部填零。任何符合类型的竞争表示中，零列都由零平方范数强制为零。其余各列要求属于 $\mathcal L_0=\mathcal O_K$，故此初始矩阵的全部子集表示唯一性成立。这里没有假定允许非整条目的 1 型列自动落在 $\mathcal O_K$ 中。

依次消去 $1,\ldots,b$。在第 $\nu$ 轮，以每个 $B\subseteq\{\nu+1,\ldots,b\}$ 为标号，将当前 $B$ 与 $B\cup\{\nu\}$ 两列配对，前者为 $U$，后者为 $V$。它们的类型分别为 $|B|\bmod2$ 和其补，合并后仍以 $B$ 的奇偶决定类型。每一轮将全部子集作为固定的有限批输入，沿 $\mathcal N$ 取新的充分大的层 $i_\nu$，并用第 6 节中 $z_j>0$ 的偏移。所用下标严格递增，且均晚于 $R$ 所在层。由第 6 节的表示双射，最终单列的全部子集表示唯一性保留。单列的标号为空集，所以其类型为 0，所有条目都是 $\mathcal O_K$ 中的整元。逐行操作可逆，故每个非零行仍非零，不同的行仍然模符号互异。所得整元记为 $y_i$。

由 (9)、(12)，所用全部乘子都在

$$
F=\mathbb Q(\sqrt R,\sqrt{w_{i_1}},\ldots,\sqrt{w_{i_b}})
$$

中，故 $y_i\in\mathcal O_F$。由规范化后的生成字独立，$[F:\mathbb Q]=D$。并且 $m=D/4$ 给出 $n\gg D^2/(\log D)^2$，隐常数为绝对常数。每个子集的精确长度由非零行数及所有表示唯一性给出。

## 8. 非零子集差的完全正规性

令 $T_B$ 为偶数大小的初始位置 $B$ 在各轮得到的乘子之积。它恰在 $\nu\in B$ 的轮次含一个形如

$$
z_j+\frac{c_j}{2}\sqrt R+\frac{1}{2h_jD_{0,j}}\sqrt{w_{i_\nu}}
$$

的因子，其中三个有理系数都严格为正，$j$ 为该位置在该轮的配对标号。令 $T$ 是这些 $T_B$ 按初始列顺序组成的列向量。使用 $F$ 的有理基

$$
\beta_{\epsilon,J}=(\sqrt R)^\epsilon
  \prod_{\nu\in J}\sqrt{w_{i_\nu}},
\qquad \epsilon\in\{0,1\},\quad J\subseteq[b].
$$

两基元素之积为另一基元素的正有理倍数。即使不同生成字有公共素因子，此结论仍由按同一生成元的幂次奇偶归并得到。

可取两个偶数大小的集合 $B,C$，使 $B\cup C=[b]$ 且 $|B|+|C|>b$。若 $b$ 偶取 $B=[b],C=\{1,2\}$，若 $b$ 奇取 $B=[b]\setminus\{1\}, C=\{1,2\}$。对任一 $J$，从 $T_BT_C$ 中为每个 $\nu\in J$ 选一份相应因子取 $\sqrt{w_{i_\nu}}$ 项。至少剩下一个因子。要得到 $\epsilon=1$ 就在其中一份取 $\sqrt R$ 项，其他未用因子均取有理常数项。要得到 $\epsilon=0$ 则剩下的全取有理常数项。故 $T_BT_C$ 的全部基坐标均为正。其余乘子之积的坐标都非负。

对 $I\ne J$，

$$
S_I-S_J=T^{\mathsf T}P^{\mathsf T}(G_I-G_J)PT .
$$

中间矩阵的全部条目严格同号，故差的所有基坐标均非零且同号。这个性质保持到任意非空有限乘积 $\alpha$。常数坐标给出差的非零迹。非恒等自同构必改变某个非零项的符号而固定常数项，所以 $|\sigma(\alpha)|<|\alpha|$。

最后，对任一中间域 $E$ 和 $\Gamma=\operatorname{Gal}(F/E)$ 的任一特征 $\chi$，考察

$$
\frac{1}{|\Gamma|}\sum_{\sigma\in\Gamma}\chi(\sigma)\sigma(\alpha).
$$

每个 $\chi$ 都可延拓到 $\operatorname{Gal}(F/\mathbb Q)$，因为这些群为二元向量空间。故此投影为非空的根式项之和，由有理线性无关性可知非零。不同特征的投影在 $E$ 上线性无关，再逐一施加相同的特征投影即可验证。共得 $|\Gamma|=[F:E]$ 个向量，均在 $\alpha$ 的共轭的 $E$ 线性包内，所以共轭构成 $E$ 基。这说明了完全正规性。

固定前 $b-1$ 轮后，最后一层仍有无穷多种选择。不同末层给出的平方类空间不同，由生成字的独立性可知所得域不同。这就证明了第 1 节的全部结论。若在各轮使用第 6 节的纯 $\sqrt R$ 偏移，双射与唯一性部分照旧成立，上述使用正有理常数项的支撑论证则需另作处理。$\square$
