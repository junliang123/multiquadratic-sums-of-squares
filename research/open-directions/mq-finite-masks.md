# 有限合并树上的分母控制与快速增长的多二次域

2026 年 12 月 16 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文应用[随机选取标记素数与共同前缀](mq-random-marking.md)的筛选定理和[全实整数环上的矩阵唯一性定理](mq-exact-length.md)第 1 节。列合并沿用[两类分式理想稿](mq-two-ideals.md)的局部方法。这里每个节点的分母由从根到该节点的有限条边确定，筛选只需控制这次构造中会用到的平方类。

## 1. 结论

给定奇正平方自由数 $w_1,w_2,\ldots$，令

$$
Q_0=1,\qquad P_i=\frac{w_i}{\gcd(w_i,Q_{i-1})},\qquad Q_i=P_iQ_{i-1}.
$$

假设 $P_i>1$，并且

$$
\sum_{i\ge2}\frac{\log Q_{i-1}}{\log P_i}<\infty .
\tag{1}
$$

例如，最终有 $P_i\ge Q_{i-1}^{i^2}$ 即已足够。各个新素数块在后续生成字中的使用方式可以任意。写

$$
K_0=\mathbb Q,\qquad K_i=\mathbb Q(\sqrt{w_1},\ldots,\sqrt{w_i}),
\qquad K=\bigcup_i K_i .
$$

各根号在指定实嵌入下取正值。取任意有限指数子域 $K_*\subseteq K$，即 $[K:K_*]<\infty$。又令 $B$ 是任一全实代数域，其中每个数域都在所有整除某个 $P_i$ 的素数处不分歧。记 $E_i=BK_i$，$E=BK$。取 $B=\mathbb Q$ 即为在原上层 $K$ 中考察表示的情形。用 $\mathcal O_L$ 表示域 $L$ 的整数环。

**定理。** 对每个充分大的二幂 $D=2^b$，$K_*$ 中有无穷多个不同的 $D$ 次数域 $F$，每个都能取

$$
n\ge c D^2/(\log D)^2
$$

个非零且模符号互异的整元 $y_1,\ldots,y_n\in\mathcal O_F$，其中 $c>0$ 是绝对常数。令 $S_I=\sum_{j\in I}y_j^2$，$I\subseteq[n]$。它们同时满足以下结论。

1. 在整个 $\mathcal O_E$ 中，每个 $S_I$ 的全部有限平方和表示都由给定表示通过换序、逐项变号及增删零项得到，最短长度恰为 $|I|$。
2. 不同 $S_I$ 的 $F/\mathbb Q$ 迹互异。任意非空有限个差 $S_I-S_J$（各因子 $I\ne J$，允许重复）的乘积 $\alpha$ 都在 $F/\mathbb Q$ 上完全正规，即在任一中间域 $F_0$ 上，其 $\operatorname{Gal}(F/F_0)$ 共轭构成 $F$ 的一组 $F_0$ 基。并且
   $$
   |\sigma(\alpha)|<|\alpha|\qquad(1\ne\sigma\in\operatorname{Gal}(F/\mathbb Q)).
   $$

特别地，每个非空子集和都生成 $F$，且 $P(\mathcal O_F)\ge n$。定理只要求能选出这些子域。条件 (1) 是对给定生成序列的假设，本文没有在任意无限实多二次域中证明同阶估计。

## 2. 先固定矩阵，再选择全部层

以 $\oplus$ 表示素因子集合的对称差，用正平方自由数代表平方类。记 $V_i$ 为前 $i$ 个生成字张成的二元向量空间，$V=\bigcup_i V_i$。每层有新素数，故前 $i$ 个字线性无关，$[K_i:\mathbb Q]=2^i$。新素数在 $E_{i-1}$ 的任一有限层中不分歧，而在 $\mathbb Q(\sqrt{w_i})$ 中分歧，故 $[E_i:B]=2^i$。对于无限 $B$，只需在容纳所用系数的有限子域上先作这些论证。特别地，$\{\sqrt e:e\in V_i\}$ 是 $E_i/B$ 的一组基，各基向量给出不同的翻号特征。

### 2.1. 初始矩阵与同号换列

取 $b\ge3$ 充分大，置 $m=2^{b-1}=D/2$。由[矩阵定理](mq-exact-length.md)可取

$$
n=\left\lfloor \frac{e^{-10^7}m^2}{2(\log m)^2}\right\rfloor
$$

个非零且模符号互异的整数行 $u_j\in\{0,\pm1\}^m$。各行子集的 Gram 矩阵 $G_I=\sum_{j\in I}u_j^{\mathsf T}u_j$ 两两不同，且在所有全实代数整数上均有全行数唯一表示。对含条目的全实子环，这也给出唯一性。

按[偶乘积稿第 3 节](mq-even-products.md)先作一次整幺模换列。对任一非零差 $A=G_I-G_J$，齐次二次式 $v^{\mathsf T}Av$ 限制到 $v_1=1$ 后仍不恒为零。把所有这些多项式相乘，在整数格上同时避零，得到一个固定的整数列 $v$。令

$$
P=(v,Nv+e_2,\ldots,Nv+e_m).
$$

减去首列的倍数即知 $P$ 幺模。$P^{\mathsf T}AP$ 的各条目作为 $N$ 的多项式，首项系数均为 $v^{\mathsf T}Av$。取一个充分大的正整数 $N$，即可使每个差矩阵变换后各项严格同号，符号可依赖于该对子集。用 $u_jP$ 作新行，因 $P^{-1}$ 保整，全部子集的表示唯一性不变。记 $B_{\rm in}\ge1$ 为该矩阵的最大列平方范数与 1 的较大值。取行子集不会增大它。

### 2.2. 线性颜色和共同前缀

令 $V_*=\{e\in V:\sqrt e\in K_*\}$。商 $V/V_*$ 有限。事实上，每个素根合成域的子域由其所含的平方自由根式生成，这由固定某个元素的翻号逐项固定其非零根式坐标得到。或者直接把 $V$ 的符号特征限制到有限群 $\operatorname{Gal}(K/K_*)$，核正是 $V_*$。这里 $K/\mathbb Q$ 是初等阿贝尔二扩张。对奇字取模四余数 $1,3$ 并分别编码为 $0,1$ 也是线性映射。合并这两个颜色得到有限维二元向量空间上的线性着色。

取筛选定理的指数为 $32$。在矩阵及 $b$ 已经固定后，取充分大的前缀长度 $r$，满足

$$
\begin{gathered}
Q_r\ge\max(32,D,B_{\rm in}),\\
P_i\ge Q_{i-1}^{64},\qquad 4^i\le Q_{i-1}^{3}
\qquad(i>r),\\
32\cdot 2^b(2^{b+1}-1)
\sum_{i>r}\frac{\log Q_{i-1}}{\log P_i}<\frac12 .
\end{gathered}
\tag{2}
$$

由 (1) 可使这些要求同时成立，$4^i$ 的界也可直接从 $Q_{i-1}\ge3^{i-1}$ 看出。由[筛选定理](mq-random-marking.md)可先规范化生成字，再选

$$
r<n_0<n_1<\cdots<n_b .
$$

规范化只用可逆的三角形二元换基，保持所有 $V_i,K_i,P_i,Q_i$ 及 $E_i$ 不变。以下 $w_i$ 均指这次规范化后的字，有以下两条性质。

* 选中的 $b+1$ 个字在 $Q_r$ 上的投影 $\gcd(w_{n_j},Q_r)$ 相同，模四余数相同，模 $V_*$ 的类也相同。
* 对每个 $i>r$，若 $S$ 是任意一组下标严格大于 $i$ 的选中字的对称差，则
  $$
  \frac{P_i}{\gcd(P_i,S)}\ge Q_{i-1}^{32}.
  \tag{3}
  $$
  空组的对称差约定为 1，(3) 在此情形也成立。

置 $R=w_{n_0}$。由同色性，$\sqrt{R w_{n_j}}\in K_*$ 对每个 $1\le j\le b$ 都成立。第 $n_0$ 层只提供辅助根式 $\sqrt R$，并不进行列合并。可以要求所有选中下标超过任意预先指定的下界。每次构造允许重新选择标记、规范化生成字及下标。

## 3. 列的分母与相对迹

给定正奇平方自由数 $S$，其素因子来自本塔。记

$$
M_i(S)=\gcd(S,Q_i),\qquad
\mathcal J_i(S)=\{x\in E_i:M_i(S)x^2\in\mathcal O_{E_i}\}.
$$

这是分式理想条件。把每个 $q$ 上方的有限赋值按 $v_q(q)=2$ 归一，条件是在 $q\mid M_i(S)$ 时 $v_q(x)\ge-1$，其余处要求 $v_q(x)\ge0$。特别地，若 $x,y\in\mathcal J_i(S)$，则 $M_i(S)xy$ 为整元。对 $t\le i$，

$$
\mathcal J_i(S)\cap E_t=\mathcal J_t(S).
\tag{4}
$$

因为 $Q_i$ 中不在 $Q_t$ 内的素数在 $E_t$ 不分歧，$E_t$ 的非零元素在那里只能有偶整数赋值。对无限 $B$，各赋值条件都可在包含当前元素的有限合成域中检验。

**降层引理。** 设 $l\ge r$，有一个目标列 $X_0$ 定义在 $E_l$ 上，各条目在 $\mathcal J_l(S)$ 中，且 $g=X_0\cdot X_0$ 的全部实像至多为 $Q_l^3$。给定 $k\ge l$，若 (3) 对这个 $S$ 和所有 $l<t\le k$ 成立，则每个满足 $X\cdot X=g$、条目在 $\mathcal J_k(S)$ 的有限列 $X$ 都定义在 $E_l$ 上，且各条目均在 $\mathcal J_l(S)$。

**证明。** 假设容纳 $X$ 的最小层为 $t>l$，写 $M'=M_{t-1}(S)$，$h=M_t(S)/M'$。按 (4)，$X$ 的条目属于 $\mathcal J_t(S)$。展开

$$
X=\sum_{e\in V_t}b_e\sqrt e,\qquad b_e\text{ 为 }B\text{ 上的列向量}.
$$

按根式特征加权求和各共轭，知 $2^t b_e\sqrt e$ 逐项属于 $\mathcal J_t(S)$。因 $B$ 在塔中各奇素数处不分歧，得到

$$
z_e=2^t\gcd(e,M_t(S))b_e
\quad\text{逐项属于 }\mathcal O_B .
$$

确实，$M_t(S)e(2^tb_e)^2$ 逐项为整元，只有同时整除 $M_t(S)$ 和 $e$ 的素数才允许 $2^tb_e$ 有一个分母因子。对 $E_t/B$ 取相对迹，得

$$
4^t M'\,2^{-t}\operatorname{Tr}_{E_t/B}(g)
 =\sum_{e\in V_t}\frac{M'e}{\gcd(e,M_t(S))^2} z_e\cdot z_e .
\tag{5}
$$

左边属于 $\mathcal O_B$，因为 $M_l(S)g$ 已由目标列保证为整元，且 $M_l(S)\mid M'$。这里不可仅由 $g$ 在旧层就假定其分母符合条件。

$e\in V_{t-1}$ 时右边对应的项为整元。其余每个 $e$ 都含全部新素数 $P_t$，可写成 $P_t u$，$u\mid Q_{t-1}$。它们的总贡献为

$$
\frac{P_t}{h^2}\sum_{e=P_tu}
       \frac{M'u}{\gcd(u,M')^2} z_e\cdot z_e .
$$

和号内的总和在 $\mathcal O_B$ 中，且至少一列 $z_e$ 非零。由全实性，上式在每个嵌入下都严格为正。它还是整元，因为从 (5) 左边减去全部旧层项就得到它。由 $\gcd(P_t/h,h)=1$，它属于 $(P_t/h)\mathcal O_B$。非零整元的绝对范数至少为一，故在某个嵌入下这部分至少为 $P_t/h$。该嵌入下整个右边不小于此数。于是

$$
Q_{t-1}^{32}\le P_t/h
\le 4^t M' \max_\sigma|\sigma g|
\le Q_{t-1}^{3+1+3}=Q_{t-1}^7 ,
$$

矛盾。最后由 (4) 得所需分母条件。$\square$

## 4. 有限合并树和每轮参数

把 $2^b$ 个初始列位置标为 $[b]$ 的子集。自下向上依次合并 $b$ 轮。令

$$
l_0=r,\qquad l_j=n_j\quad(1\le j\le b).
$$

第 $j$ 轮完成后，位置为 $J\subseteq\{j+1,\ldots,b\}$ 的列在 $E_{l_j}$ 上，规定它的条目属于 $\mathcal J_{l_j}(S(J))$，其中

$$
S(J)=\bigoplus_{\nu\in J} w_{n_\nu}.
\tag{6}
$$

从根向下看，$J$ 正是到该节点为止走向第二个子节点的轮次集合。根的 $J$ 为空，所以最终一列要求整性。对初始叶子 $j=0$，由共同前缀知，若 $|J|$ 偶，则 $M_r(S(J))=1$。把第 2.1 节的 $m$ 个整列放在这 $m$ 个偶数位置。奇数位置均填零，所有表示中也只能是零列，因为该列平方范数为零且域全实。故在这些分母条件下，初始 Gram 的每个行子集仍只有所指定的表示。

每一步的表示均允许任意有限行数，但只在该步指定的层中竞争，且必须满足各列自己的分母条件。以下在这些表示集之间证明双射。最后再单独检验根以上各层的竞争表示。

固定第 $j$ 轮，记

$$
l=l_{j-1},\qquad i=n_j,\qquad q=Q_l,\quad Q=Q_{i-1},\quad P=P_i,\quad
W=\gcd(w_i,Q),\qquad w_i=PW .
$$

对一个输出位置 $J$ 令 $S=S(J)$，配对的输入列 $U,V$ 分别对应 $J,J\cup\{j\}$。其分母分别由 $S,S\oplus w_i$ 给出。置

$$
A=\gcd(S,Q),\qquad h=\gcd(S,P),\qquad
d_0=\gcd(A,W),\qquad C=A\oplus W=\frac{AW}{d_0^2},
\qquad t=\frac{\sqrt{w_i}}{hd_0}.
\tag{7}
$$

于是

$$
M_i(S)=Ah,\quad M_{i-1}(S)=A,\quad M_{i-1}(S\oplus w_i)=C,\quad
t^2=\frac{PC}{h^2 A},\qquad P/h\ge Q^{32}.
\tag{8}
$$

最后一个不等式利用了 (3)，因为 $S$ 只用下标严格大于 $i$ 的字。对于每个 $l<v<i$，两个子节点的 $S$ 和 $S\oplus w_i$ 都只使用下标严格大于 $v$ 的字，所以 (3) 对二者在全部这些层都成立。这也包括首轮时的 $v=n_0$。

### 4.1. 平移与大小递推

本轮输入的每列在每个实嵌入下的平方范数归纳地至多为 $q^3$。初始时由 (2) 成立。记 $u=|t|$ 为指定嵌入下的正实值。给各对列补上下标 $\nu$，依 $u_\nu$ 从大到小排序，数值相同时任意排列。记其序号为 $\nu=1,\ldots,L$，$L\le D$。这只用于分配偏移，不改变列标号或配对关系。取 $c_\nu^0$ 为距 $u_\nu/\sqrt R$ 最近的 $q$ 的正奇倍数，定义

$$
N=8q^3+4,\qquad c_\nu=c_\nu^0+2\nu Nq,\qquad
s_\nu=\frac{c_\nu\sqrt R}{2},\qquad
Y_\nu=U_\nu+(s_\nu+t_\nu/2)V_\nu .
\tag{9}
$$

每个 $c_\nu$ 都是 $q$ 的正奇倍数。令 $\varepsilon_\nu=s_\nu-u_\nu/2$ 为指定嵌入下的误差。由 $|c_\nu^0\sqrt R-u_\nu|\le q\sqrt R$，有

$$
\varepsilon_\nu>8q^4,\qquad
\varepsilon_\mu-\varepsilon_\nu>8q^4\quad(\nu<\mu).
\tag{10}
$$

又因 $D\le q\le Q$，$R\mid Q$，$Q\ge32$，故

$$
1+\varepsilon_\nu
\le 1+(DN+1)q\sqrt R
\le 1+13Q^{11/2}\le Q^7=:M .
\tag{11}
$$

对旧域 $E_{i-1}$ 的任一实嵌入，取 $\sqrt{w_i}$ 与 $\sqrt R$ 异号的延拓为小支，同号的为大支。小支上 $1+|s_\nu+t_\nu/2|\le M$，大支上 $1+|s_\nu+t_\nu/2|\le u_\nu+M$。于是输出在两支上的列范数分别至多为 $q^{3/2}M$ 和 $q^{3/2}(u_\nu+M)$。

由 (2)、(8)，$u_\nu\le\sqrt{P Q}=\sqrt{Q_i}$，$Q_i\ge Q^{65}$，故 $M\le\sqrt{Q_i}$，从而

$$
\max_\sigma\|\sigma Y_\nu\|^2
 \le q^3(u_\nu+M)^2
 \le 4q^3 Q_i\le Q_i^2\le Q_i^3 .
\tag{12}
$$

另外 $c_\nu\sqrt R=u_\nu+2\varepsilon_\nu\le3\sqrt{Q_i}$，所以偏移本身也在同一多项式界内。所有估计同时适用于原矩阵的任一行子集及给定子集的全部表示。各轮下标可先一次选定，无须逐轮加大已选中的某一层。

## 5. 单轮表示双射

### 5.1. 局部分解

省略列下标。任一 $Y'\in E_i$ 均可唯一写作

$$
Y'=a'+t V'/2,\qquad a',V'\in E_{i-1} .
$$

以下论证逐项适用于列向量。在所有奇素位，$Y'$ 满足 $\mathcal J_i(S)$ 的条件，等价于 $a'$ 满足 $\mathcal J_{i-1}(S)$ 的条件且 $V'$ 满足 $\mathcal J_{i-1}(S\oplus w_i)$ 的条件。确实，同时考察每个奇素数上方的全部素位，可用对合 $\tau$ 把 $Y'$ 拆成 $(Y'\pm\tau Y')/2$，两项仍满足相同的奇素位条件。常数项用 (4)。对另一项，在旧素数 $p\mid Q$ 处按 $v_p(p)=2$ 计，

$$
v_p(t)=\mathbf1_{p\mid W}-2\mathbf1_{p\mid d_0}.
$$

因此 $v_p(tV')\ge-\mathbf1_{p\mid A}$ 恰好要求 $v_p(V')\ge-\mathbf1_{p\mid C}$。在新素数 $p\mid P$ 处，$v_p(t)=1-2\mathbf1_{p\mid h}$，旧域 $E_{i-1}$ 在此不分歧，故 $V'$ 的非零条目的赋值为偶整数。不论 $p$ 是否整除 $h$，所需条件都是 $v_p(V')\ge0$。其余奇处 $t$ 为单位。

在 2 处，$t$ 是单位，且 $t^2=w_i/(hd_0)^2\equiv R\bmod4$，用到了 $w_i\equiv R\bmod4$ 及奇数分母。因为 $c$ 为奇数，$s+t/2$ 满足首一方程

$$
X^2-c\sqrt R\,X+(c^2R-t^2)/4=0 ,
$$

故在 2 处整。反向若 $Y'$ 在 2 处整，则 $V'=(Y'-\tau Y')/t$ 也在 2 处整，$U'=Y'-(s+t/2)V'$ 同样在 2 处整。

对正向合并，$U,V$ 在 $E_l$ 内符合各自的分母条件，且 $q\mid c$，故 $sV$ 在所有奇素位都整。这给出 $a=U+sV$ 在奇处所需的条件，再用上面两段的结论可知 $Y$ 符合规定。首轮 $l=r$，可能有 $\sqrt R\notin E_l$，但 $\sqrt R\in E_{i-1}$ 已足够。

### 5.2. 先恢复两个平方范数

对同一输出 Gram 的任一竞争表示，其各列按上节拆分。仍固定一列。由局部分解，$V'\in\mathcal J_{i-1}(S\oplus w_i)$，$2a'\in\mathcal J_{i-1}(S)$。令

$$
D_a=a'\cdot a'-a\cdot a,\qquad D_V=V'\cdot V'-V\cdot V .
$$

比较输出平方范数在 $1,t$ 下的两个系数，得

$$
4A D_a+\frac{P}{h^2}C D_V=0,\qquad
a'\cdot V'=a\cdot V .
\tag{13}
$$

其中 $4A D_a,C D_V$ 均为旧域整元。由 (13)，$(P/h) C D_V$ 被 $h$ 整除，因 $P/h$ 与 $h$ 互素，得到

$$
(C/h)D_V\in\mathcal O_{E_{i-1}} .
$$

现在比较实嵌入。取列在两支上的差，其平方范数为 $u^2 V\cdot V$，竞争表示也有相同公式。两表示相减时，同支项由输出 Gram 相等而消去，余下的异支项受第 4.1 节的两支范数界控制。于是对每个旧域嵌入 $\sigma$，

$$
\begin{aligned}
|\sigma D_V|&\le4q^3 M(u+M)/u^2,\\
|\sigma((C/h)D_V)|
 &\le4q^3 M\left(\sqrt{AC/P}+\frac{MAh}{P}\right)\\
 &\le4 Q^{10}\left(Q^{-31}+Q^{-24}\right)<1 .
\end{aligned}
\tag{14}
$$

末行用 $M=Q^7$，$A,C\le Q$，$P\ge Q^{64}$，$P/h\ge Q^{32}$。非零整元的绝对范数至少为一，故 $D_V=0$。这一估计没有要求 $u$ 自身很大。

此时 $V'$ 已具有旧目标列 $V$ 的平方范数，且二者均按 $S\oplus w_i$ 限制分母。应用第 3 节的降层引理，从 $E_{i-1}$ 降到 $E_l$，得到 $V'\in\mathcal J_l(S\oplus w_i)$。只有在这一步之后，才由 $q\mid c$ 知 $s V'$ 在奇素位都整，因而 $U'=a'-sV'$ 在奇素位符合 $\mathcal J_{i-1}(S)$ 的条件。结合 2 处的结论即可得到 $U'\in\mathcal J_{i-1}(S)$。

由 (13) 的第二式及 $D_V=0$，展开 $U'=a'-sV'$ 得

$$
U'\cdot U'=U\cdot U,\qquad U'\cdot V'=U\cdot V .
$$

再应用降层引理，这次用 $S$，得到 $U'\in\mathcal J_l(S)$。若 $i=l+1$，两次降层均直接由所在层得到。即使首轮的 $s$ 包含不在 $E_r$ 的 $\sqrt R$，恢复平方范数后仍可把 $U'$ 降回 $E_r$。

### 5.3. 不同列之间的内积

现在所有拆出的列都已降到 $E_l$。任意两列的内积差 $\Delta$ 满足

$$
q\Delta\in\mathcal O_{E_l},\qquad
|\sigma\Delta|\le2q^3\quad\text{对所有实嵌入 }\sigma .
\tag{15}
$$

这是因为各分母都整除 $q$，且 $q$ 乘两个允许条目的积为整元。第二式来自已恢复的各列平方范数及 Cauchy 不等式。

取两对列 $\nu<\mu$，以 $\alpha,\beta,\gamma,\delta$ 依次记竞争表示减去原表示的四个内积差

$$
\langle U_\nu,U_\mu\rangle,\quad
\langle V_\nu,U_\mu\rangle,\quad
\langle U_\nu,V_\mu\rangle,\quad
\langle V_\nu,V_\mu\rangle .
$$

令 $w=t_\mu/t_\nu=u_\mu/u_\nu\in\mathbb Q$，则 $0<w\le1$。在输出内积差中比较 $\sqrt{w_i}$ 的系数，得

$$
\beta+w\gamma+(s_\mu+w s_\nu)\delta=0 .
$$

由 (10)，指定嵌入下 $s_\mu+w s_\nu\ge\varepsilon_\mu>8q^4$。所有嵌入下其绝对值相同，因为它是纯 $\sqrt R$ 的有理倍数。故在每个嵌入下 $|\sigma(q\delta)|\le 4q^4/|s_\mu+w s_\nu|<1$，从而 $\delta=0$，$\beta=-w\gamma$。比较剩余常数项，得

$$
\alpha+(s_\mu-ws_\nu)\gamma=0,\qquad
s_\mu-ws_\nu=\varepsilon_\mu-w\varepsilon_\nu>8q^4
$$

其中最后的不等式在指定嵌入下使用。其绝对值同样与嵌入无关，由 (15) 得 $\gamma=0$，继而 $\alpha=\beta=0$。这就恢复了全部输入内积。

正向合并用同一组标量代入，输出内积只依赖输入 Gram。反向拆分由 $E_i/E_{i-1}$ 的相对对合唯一确定，原输入始终位于 $E_l\subseteq E_{i-1}$，故二者互逆。这给出每个有限行数上、各层规定的表示集之间的双射。这些操作都与换序、逐行变号及添删零行相容。

## 6. 根以上的层及有限指数子域中的结论

消去全部 $b$ 个指标后，最后一列在 $E_{n_b}$ 中，分母条件由空集给出，故其条目都是整元。任一在 $\mathcal O_E$ 中的有限竞争表示都在某个 $E_k$ 中。若 $k>n_b$，对空集类型 $S=1$ 应用第 3 节引理。目标平方范数由 (12) 控制，且 $P_v\ge Q_{v-1}^{64}$ 对 $v>n_b$ 成立。故全部竞争表示均已在 $E_{n_b}$ 内，可以依次拆回初始矩阵。从初始矩阵的唯一性得到每个 $S_I$ 在 $\mathcal O_E$ 中的全部表示唯一。逐行操作有逆，故非零行不会变成零，不同的行仍模符号互异，最短长度恰为 $|I|$。

令 $T_J$ 表示某个偶数大小的叶子 $J\subseteq[b]$ 经过各轮合并所得的乘子。每个 $\nu\in J$ 恰给一个形如

$$
\frac{c}{2}\sqrt R+\frac{1}{2hd_0}\sqrt{w_{n_\nu}}
$$

的因子，两个有理系数都严格为正。按对 $\sqrt R$ 的次数奇偶归并，$T_J$ 属于

$$
F=\mathbb Q\bigl(\sqrt{R w_{n_\nu}}:1\le\nu\le b\bigr)
\subseteq K_* .
$$

因此最终的根 $y_j$ 都在 $\mathcal O_F$ 中。规范化后的 $R,w_{n_1},\ldots,w_{n_b}$ 独立，所以 $[F:\mathbb Q]=2^b=D$。由 $m=D/2$ 得所需的行数下界。

使用 $F$ 的有理基

$$
\beta_A=(\sqrt R)^{|A|\bmod2}\prod_{\nu\in A}\sqrt{w_{n_\nu}},
\qquad A\subseteq[b].
$$

基元素相乘给出对称差对应基元素的正有理倍数。每个 $T_J$ 的全部坐标非负，且对每个 $A\subseteq J$，其 $\beta_A$ 坐标严格为正。可取两个偶数大小的 $J,J'$ 覆盖全部指标。若 $b$ 偶，取 $[b]$ 与空集，若 $b$ 奇，取去掉第一个指标的集合与头两个指标的集合。故 $T_J T_{J'}$ 的每个坐标都为正，因为每个 $A$ 都可以分配成分别落在这两个集合中的两个不相交子集。

令 $T$ 按初始列的顺序列出各启用叶子的乘子。对不同的行子集 $I,I'$，

$$
S_I-S_{I'}=T^{\mathsf T}P^{\mathsf T}(G_I-G_{I'})PT .
$$

这里 $P$ 为第 2.1 节的幺模矩阵。中间矩阵各项严格同号，故差的全部根式坐标严格同号，非空有限个差的乘积 $\alpha$ 也保留这一性质。差的常数坐标非零给出迹互异。任一非恒等自同构改变至少一个根式的符号，同时固定常数项，故 $|\sigma(\alpha)|<|\alpha|$。

任一中间域 $F_0$ 对应的子群 $\Gamma=\operatorname{Gal}(F/F_0)$ 的每个特征 $\chi$ 都能延拓到整个初等阿贝尔二群。故

$$
\frac1{|\Gamma|}\sum_{\sigma\in\Gamma}\chi(\sigma)\sigma(\alpha)
$$

是非空组根式项的和，由有理线性无关性可知非零。不同特征给出在 $F_0$ 上线性无关的各投影，且这些投影都在 $\alpha$ 的 $\Gamma$ 共轭的 $F_0$ 线性包内。共得 $|\Gamma|=[F:F_0]$ 个独立向量，证明完全正规性。一个非空子集和可取为空集之差，因而它本身就生成 $F$。

最后，可以反复从比此前全部选中下标更晚的地方选择整批 $b+1$ 个下标。尽管标记与规范化会随批次而异，每批最后一个生成字仍含全部 $P_{n_b}$，而此前各批的全部平方类都不含其中任何素因子。因此当前域中有此前各域不含的二次子域，所得 $F$ 两两不同。至此定理得证。$\square$
