# 迹的间隙与任意无限实多二次域中的唯一平方和

2026 年 12 月 16 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文沿用[两种平移尺度稿](mq-two-scales.md)第 3.1 节的二进整基论证，改用一个非负平方的迹恒等式。它直接控制每一个平移参数，先把可能失效的参数限制在两个端点附近，再由模 2 的行坐标约束完全排除左端。特别地，整列构造可统一取最小的正奇数平移 $k_j=1$。以下给出完整证明。

## 1. 两种见证及其定义次数

设 $K\subseteq\Omega=\mathbb Q(\sqrt p:p\text{ 为素数})$，$[K:\mathbb Q]=\infty$。对代数域 $L$ 写 $\mathcal O_L$ 为其整数环，$\ell_L(S)$ 为 $S$ 在该整数环中可表示成的最少平方项数，$P(\mathcal O_L)$ 是所有有限平方和的这一长度的上确界。用 $T$ 表示归一化绝对迹，在任一包含当前元素的数域中取有理迹再除以次数。各根号在指定实嵌入下取正值。对正平方自由数以 $\oplus$ 表示素因子集合的对称差。

**定理。** 可取固定的奇平方自由数 $r\ge1$、一列奇平方自由数 $d_j$ 和一列正奇数 $k_j$，满足 $\sqrt r,\sqrt{d_j}\in K$，$d_j\equiv r\bmod4$。对 $\epsilon\in\{0,1\}$ 令

$$
y_0^{(\epsilon)}=1,\qquad
y_j^{(\epsilon)}=\frac{\sqrt{d_j}+k_j\sqrt r}{2}+\epsilon
\quad(j\ge1).
$$

这些元素都在 $\mathcal O_K$ 中。对任一有限集 $I\subseteq\{0,1,2,\ldots\}$，写

$$
J=I\setminus\{0\},\qquad
S_I^{(\epsilon)}=\sum_{j\in I}(y_j^{(\epsilon)})^2,\qquad
g_j=d_j\oplus r,\qquad E_J=\mathbb Q(\sqrt{g_j}:j\in J).
$$

可同时做到以下各点。

1. 对每种 $\epsilon$，每个 $S_I^{(\epsilon)}$ 在整个 $\mathcal O_K$ 中的所有有限平方和表示都只与给定表示相差换序、各项独立变号及增删零项。特别地，$\ell_K(S_I^{(\epsilon)})=|I|$。在该种选择内，不同子集的平方和具有不同的归一化迹。
2. $[E_J:\mathbb Q]=2^{|J|}$。当 $J\ne\varnothing$ 时，两种选择各自的给定根均生成同一个域
   $$
   F_J=E_J(\sqrt r),\qquad [F_J:\mathbb Q]=2^{|J|+\mathbf1_{r>1}}.
   $$
3. 原始选择给出 $\mathbb Q(S_I^{(0)})=E_J$。当 $r>1$ 且 $J\ne\varnothing$ 时，$S_I^{(0)}$ 在自身定义域的整数环 $\mathcal O_{E_J}$ 中没有平方和表示。
4. 加一的选择在 $J\ne\varnothing$ 时给出 $\mathbb Q(S_I^{(1)})=F_J$。此时目标自己就生成容纳全部给定根的数域。

特别地，每个二幂 $D\ge4$ 都有 $K$ 中无穷多个不同的 $D$ 次子域 $F$，各自由一个整平方和 $S$ 生成，且

$$
\ell_F(S)=\ell_K(S)=\log_2 D+1-\mathbf1_{r>1}
\ \ge\ \log_2 D.
\tag{1}
$$

因此 $P(\mathcal O_F)\ge\log_2 D$。这里的子域可以选取，未对所有同次数子域作断言。原始选择还给出 $\ell_K(S_I^{(0)})=1+\log_2[\mathbb Q(S_I^{(0)}):\mathbb Q]$，其中 $0\in I$。两种选择的定义域有时不同，因而这最后一个等式不能直接代替 (1)。

## 2. 新平方类及平移区间

令

$$
V=\{e:e\text{ 是正平方自由数且 }\sqrt e\in K\}.
$$

任一 $z\in K$ 都在某个有限素根合成域内，并在其中唯一展开为 $z=\sum_e c_e\sqrt e$，$c_e\in\mathbb Q$。固定 $z$ 的翻号必须逐项固定每个非零项，故每一个出现的 $\sqrt e$ 都属于 $\mathbb Q(z)$。特别地，$K$ 由 $V$ 的根式生成，故 $V$ 是无穷维二元向量空间。其奇数部分余维至多为一，仍为无穷维。不同根式对应不同特征，因此

$$
T(z^2)=\sum_e e c_e^2 .
\tag{2}
$$

对每个正整数 $N$，取

$$
d=d(N)=\min\{e\in V:e\text{ 为奇数，且有素因子大于 }N\}.
$$

此集非空且 $d>N$。沿一列趋于无穷的 $N$，使 $d$ 的模四余数固定。若余一，取 $r=1$。若余三，取该列中某个 $d$ 为固定的 $r$。以下只用 $N>r$ 的项。若 $V$ 有偶数，再固定一个 $2r_0\in V$ 并要求 $N>2r_0$。

给定有限非空的一批旧目标 $\mathcal S$，各为 $\mathcal O_K$ 中的有限平方和。先固定这批目标，再令 $N$ 超过其根式展开用到的全部素数。任取 $p\mid d$ 且 $p>N$。只翻转 $\sqrt p$ 的自同构在 $K$ 上的限制记为 $\tau$。它固定每个 $S\in\mathcal S$ 和 $\sqrt r$，翻转 $\sqrt d$。由最小性，当 $e\in V$ 且 $p\mid e$ 时，

$$
e\ge d\quad(e\text{ 为奇数}),\qquad
e\ge 2d/r_0\quad(e\text{ 为偶数}).
\tag{3}
$$

第二种情况只有在 $r_0$ 已选时才出现，因为 $(e/2)\oplus r_0$ 是含 $p$ 的奇平方类且不超过 $er_0/2$。

记 $m=\sqrt d$。对每个满足 $0<k\sqrt r<m$ 的正奇数 $k$，以及 $\epsilon\in\{0,1\}$，令

$$
h=k\sqrt r+2\epsilon,\qquad y=\frac{\sqrt d+h}{2}.
\tag{4}
$$

由 $d\equiv r\bmod4$ 知 $(\sqrt d+k\sqrt r)/2$ 满足首一整方程 $X^2-k\sqrt r X+(k^2r-d)/4=0$，所以 $y$ 为整元。若存在 $S\in\mathcal S$、一种 $\epsilon$ 和 $S+y^2$ 的一个有限整平方和表示，其中没有 $\pm y$，就称 $k$ 为坏参数。

**平移定理。** 存在常数 $C>0$ 和二幂 $Q=Q(d)\le d^{o(1)}$，使对上述子列内充分大的 $d$，每个坏参数都满足

$$
k\le CQ\qquad\text{或}\qquad m-k\sqrt r\le CQ^3 .
\tag{5}
$$

其中 $C$ 和 $o(1)$ 的界可依赖固定的 $K,r,\mathcal S$，对 $k,\epsilon$、竞争表示及其行数一致。故整个区间至多有 $d^{o(1)}$ 个坏参数。对任意固定的 $0<\alpha<\beta<1$，所有满足

$$
\alpha m\le k\sqrt r\le\beta m
$$

的正奇数在充分大的 $d$ 上都同时适用于全部旧目标和两种选择。因而可以预先规定取离 $m/(2\sqrt r)$ 最近的正奇数。下面证明 (5)。

## 3. 共同分母和奇平方类的下界

取任意 $S\in\mathcal S$，任一允许的 $k,\epsilon$ 及任一表示

$$
Y\cdot Y=\sum_{j=1}^n Y_j^2=S+y^2,\qquad
Y_j=\sum_{e\in V} C_{je}\sqrt e\in\mathcal O_K.
$$

这里点积是各分量乘积之和。置

$$
Z=Y-\tau Y=\sum_{p\mid e} b_e\sqrt e,\qquad
W=Y+\tau Y=\sum_{p\nmid f} c_f\sqrt f ,
$$

其中列向量 $b_e,c_f$ 的分量分别为 $b_{je}=2C_{je}$、$c_{jf}=2C_{jf}$，缺项按零处理。展开只在 $V$ 中进行。相减与相加给出

$$
Z\cdot W=h\sqrt d,\qquad
Z\cdot Z+W\cdot W=4S+d+h^2.
\tag{6}
$$

**引理。** 存在与表示无关的二幂 $Q\le d^{o(1)}$，使所有 $Q C_{je}$ 为整数。并且

$$
\sum_{\substack{p\mid e\\e\ {\rm odd}}}\|b_e\|^2\ge1.
\tag{7}
$$

若 (7) 取等，则下文每个符号顶点处的高斯整数向量都恰有一个非零坐标，且该坐标为单位。

**证明。** 先看分母。每行的 $T(Y_j^2)$ 不超过 $T(S+y^2)\ll d$，因为 $k\sqrt r<m$，且旧目标已固定。在包含本次所有根式支撑中的奇素数的有限集合 $\mathcal P$ 上，取精确的合成域

$$
L=\mathbb Q(\zeta,\sqrt q:q\in\mathcal P),\qquad
\zeta=\exp(2\pi i/8),\qquad
R=\mathcal O_{\mathbb Q(\zeta)}=\mathbb Z[i]\oplus\zeta\mathbb Z[i].
$$

最后一式由 $X^4+1$ 的判别式仅含素因子 2，且平移后在 2 处为 Eisenstein 多项式得到。令 $\xi_q=\sqrt q$ 当 $q\equiv1\bmod4$，令 $\xi_q=i\sqrt q$ 当 $q\equiv3\bmod4$，并置 $w_q=(1+\xi_q)/2$。依次加入这些根式时，前一层在新素数 $q$ 不分歧。$1,w_q$ 的相对判别式为 $\pm q$，其理想平方自由，因此各局部指数均为一。归纳可知 $\mathcal O_L$ 的每个元素都唯一写成系数在 $R$ 中的各 $w_q$ 的多仿射多项式。

对非零的 $Y_j$，令 $s$ 是其非零项所含奇素因子数的最大值。按 $\xi_q$ 展开的多仿射多项式总次数为 $s$，换成各 $w_q$ 仍为 $s$，因为逐变量可逆仿射代换及其逆都不增加总次数。代回 $w_q=(1+\xi_q)/2$ 可知，对每个奇平方自由数 $f$，$2^s(C_{jf}+\sqrt2 C_{j,2f})$ 是整元，这里乘上的 $i$ 的幂可用其逆消去。由 $\mathcal O_{\mathbb Q(\sqrt2)}=\mathbb Z[\sqrt2]$，得 $2^s C_{je}\in\mathbb Z$。取达到 $s$ 的一项，由 (2) 得

$$
s!/4^s\le e C_{je}^2\le T(Y_j^2)\ll d .
$$

故 $s=O(\log d/\log\log d)$。用对所有行、所有表示均有效的整数上界 $s_*(d)$ 取 $Q=2^{s_*(d)}$，即得一致的分母界。

再看奇平方类。因 $W_j-Z_j=2\tau Y_j$，由 (6) 有

$$
\left(\sum_j Z_j\right)^2\equiv\sum_j Z_j^2
\equiv Z\cdot W=h\sqrt d\equiv1\pmod{2\mathcal O_L}.
$$

这里 $k$ 为奇数，$dr\equiv1\bmod4$，故 $(1+\sqrt{dr})/2$ 为整元，即使 $d,r$ 不互素也成立。由 $(1+i)^2=2i$，商 $(\sum_j Z_j-1)/(1+i)$ 的平方是整元，因而商本身属于 $\mathcal O_L$。

对每个符号向量 $\eta\in\{\pm1\}^{\mathcal P}$，把整基展开中的 $w_q$ 代为 $(1+\eta_q)/2$。这是从 $\mathcal O_L$ 到 $R$ 的 $R$ 线性映射。再取 $R=\mathbb Z[i]\oplus\zeta\mathbb Z[i]$ 的第一分量，是 $\mathbb Z[i]$ 线性映射。二者均保持模 $1+i$ 的同余。由于 $\sqrt2=(1-i)\zeta$，此复合映射将 $Z_j$ 送至高斯整数

$$
A_j(\eta)=\sum_{\substack{p\mid e\\ e\ {\rm odd}}}
 b_{je} i^{-\nu(e)}\prod_{q\mid e}\eta_q,\qquad
\nu(e)=\#\{q\mid e:q\equiv3\bmod4\}.
\tag{8}
$$

这只用到把已写成多仿射形式的坐标逐项代入，无需映射保持乘法。每个顶点上 $\sum_j A_j(\eta)\equiv1\bmod(1+i)$，故 $\sum_j |A_j(\eta)|^2\ge1$。对全部顶点平均，由不同奇平方类给出的符号单项式正交，得 (7)。取等时每个顶点的平方和均为一，引理得证。$\square$

## 4. 迹恒等式

定义

$$
\lambda=\frac{k\sqrt r}{\sqrt d}\in K,\qquad
E=T(Z\cdot Z)-d.
$$

这里 $\lambda$ 是根式，$\lambda^2=k^2r/d$ 为有理数。由 (2)、(3)、(7)，

$$
E=d\left(\sum_{\substack{p\mid e\\e\ {\rm odd}}}\|b_e\|^2-1\right)
 +\sum_{\substack{p\mid e\\e\ {\rm odd}}}(e-d)\|b_e\|^2
 +\sum_{\substack{p\mid e\\e\ {\rm even}}} e\|b_e\|^2\ \ge0.
\tag{9}
$$

三项分别非负。令 $U=W-\lambda Z$。先在域中完成平方，由 (6) 得

$$
\begin{aligned}
U\cdot U+(1-\lambda^2)Z\cdot Z
 &=W\cdot W+Z\cdot Z-2\lambda Z\cdot W\\
 &=4S+d+h^2-2k\sqrt r\,h\\
 &=4S+d-k^2r+4\epsilon^2.
\end{aligned}
$$

取归一化迹并消去 $d-k^2r$，得到

$$
\boxed{\quad T(U\cdot U)+(1-k^2r/d)E=4T(S)+4\epsilon^2.\quad}
\tag{10}
$$

这里用的是 $h-k\sqrt r=2\epsilon$。即使 $r=1$ 且 $\epsilon=1$，交叉项也在取迹之前消完。两项都非负，$U$ 不必为整向量。

记 $C_0=4+4\max_{S\in\mathcal S}T(S)$。若 $m-k\sqrt r\le1$，则已在 (5) 的右端范围内。以下只考虑 $m-k\sqrt r>1$，故

$$
1-\frac{k^2r}{d}
=\frac{(m-k\sqrt r)(m+k\sqrt r)}{d}>\frac1m,
\qquad
0\le E\le C_0m.
\tag{11}
$$

若 (9) 第一项非零，至少为 $d/Q^2$。若有含 $p$ 的偶平方类出现于 $Z$，则第三项至少为 $2d/(r_0Q^2)$。两者均超过 (11) 允许的大小，因为 $Q\le d^{o(1)}$。因此对充分大的 $d$，

$$
Z\text{ 只含奇平方类},\qquad
\sum_{p\mid e}\|b_e\|^2=1,\qquad |b_{je}|\le1 .
\tag{12}
$$

以上各步与 $k$ 以及行数无关。

## 5. 排除两个端点以外的干扰项

称 $b_{je}\ne0$ 且 $e\ne d$ 的位置为额外项。若无额外项，则 $Z=b_d\sqrt d$。此时由 (8) 在全正顶点的高斯整性得 $b_{jd}i^{-\nu(d)}\in\mathbb Z[i]$，故 $b_{jd}\in\mathbb Z$。由 (12)，调整行序和符号可设 $Z_1=\sqrt d$，其余分量全零。由 (6) 得 $W_1=h$，于是 $Y_1=(\sqrt d+h)/2=y$。删去这一行便得到旧目标 $S$ 的表示。反过来给任一旧表示添上 $y$ 即可。

现在假设有额外项。记

$$
a=\gcd(d,r),\quad g=d\oplus r=dr/a^2,\quad
v=\gcd(e,g),\quad e=tv,\quad g=uv,\quad f=e\oplus g=tu .
$$

这里 $t,u,v$ 两两互素，且 $p\mid v$，$p\nmid f$。因 $e>d$，有

$$
e-d=\frac{v}{r}(rt-a^2u)\ge\frac vr.
\tag{13}
$$

这是正整数分子的间隙，允许 $d$ 与 $r$ 有公因子。

在 $U$ 中，$W$ 的 $\sqrt f$ 项恰与 $\lambda Z$ 中由 $\sqrt e$ 产生的项配对。事实上 $e\mapsto e\oplus g$ 是从 $V$ 中含 $p$ 的指标到不含 $p$ 的指标的双射，且

$$
\lambda=\frac{kr}{a\sqrt g},\qquad
\lambda\sqrt e=\frac{kr}{au}\sqrt f .
$$

以 $b=b_{je}$、$c=c_{jf}$ 记这一行的系数。由 (2)、(10)，单项的迹贡献满足

$$
f\left(c-\frac{kr}{au}b\right)^2\le C_0 .
$$

于是置 $q=c/b$，由 $|b|\ge 1/Q$ 得

$$
\left|qu-\frac{kr}a\right|
\le\sqrt{C_0}\,Q\sqrt{\frac ut}
\le C_1 Q,\qquad C_1=\sqrt{C_0r}.
\tag{14}
$$

最后一步用 $rt>a^2u$。若 $k\le 2C_1Q$，就已在 (5) 的左端范围内。否则 $q>0$，由 $|c|\ge1/Q$ 和 $|b|\le1$ 得 $q\ge1/Q$。再由 (14) 及 $a\mid r$，

$$
u\le Q\left(\frac{kr}a+C_1 Q\right)\le 2rQk .
$$

所以 $v=dr/(a^2u)\ge d/(2r^2Qk)$。由 (9)、(13)，

$$
E\ge(e-d)b^2\ge\frac{d}{2r^3Q^3 k}.
$$

代回 (10) 便有

$$
d-k^2r\le2C_0r^3Q^3 k,\qquad
m-k\sqrt r\le\frac{2C_0r^3Q^3 k}{m+k\sqrt r}
\le2C_0r^3Q^3 .
$$

故可取 $C=\max(1,2C_1,2C_0r^3)$。若 $k$ 不在 (5) 的任一范围内，任何表示都无额外项，必须出现根 $\pm y$。这证明了平移定理。证明仅给出可能坏的参数所在范围，不主张端点附近一定有坏参数。

## 6. 同时递推与迹分离

从 $y_0^{(0)}=y_0^{(1)}=1$ 开始。在全实域里零的平方和表示只含零项。任何非零代数整根 $z$ 都有 $T(z^2)\ge1$，由全部共轭平方的算术几何平均及非零整元的绝对范数至少为一即得。因此 1 的表示恰有一个非零项，必为 $\pm1$。

已有前 $j$ 个指标 $0,\ldots,j-1$ 的两种根后，取两种选择下全部旧子集平方和的并集为 $\mathcal S$。要求 $N$ 还超过此前各 $d_i$ 的全部素因子。选充分大的候选 $d_j=d$，取离 $\sqrt d/(2\sqrt r)$ 最近的正奇数 $k_j$。此时 $k_j\sqrt r$ 位于 $[\sqrt d/3,2\sqrt d/3]$ 中，平移定理同时适用于两种选择。于是每个含新指标的子集平方和的任一表示必有指定的新根，删去它就回到旧目标。对最大指标归纳，得到全部有限子集的表示唯一性和精确长度。

每步还可同时要求

$$
T((y_j^{(\epsilon)})^2)
=\frac{d_j+T((k_j\sqrt r+2\epsilon)^2)}4
\ge \frac{d_j}4
>\max_{\epsilon'\in\{0,1\}}\sum_{i<j}T((y_i^{(\epsilon')})^2).
$$

第一式因为该步的 $\tau$ 翻转 $\sqrt{d_j}$ 而固定 $\sqrt r$。最末严格不等式在 $N$ 取得充分大时成立。每一种选择内，两个不同子集的归一化迹便由最后一个不同指标区分。

## 7. 两种定义域和精确长度

对每个 $j\ge1$，写 $a_j=\gcd(d_j,r)$。每个 $g_j=d_j\oplus r$ 含有一个未在 $r$ 或此前任何 $d_i$ 中出现的素因子。对任一有限非空组取最大指标，按该素因子比较，便知各 $g_j$ 的平方类独立。若 $r>1$，它们连同 $r$ 仍独立。这给出第 1 节的次数公式。

原始选择满足

$$
(y_j^{(0)})^2=\frac{d_j+k_j^2r}{4}
             +\frac{k_ja_j}{2}\sqrt{g_j}.
$$

各根式坐标互不抵消。由第 2 节的逐项固定论证，$\mathbb Q(S_I^{(0)})=E_J$。当 $J\ne\varnothing$ 时，给定根均在 $F_J=E_J(\sqrt r)$ 中，因为 $\sqrt{d_j}=a_j\sqrt{g_j}/\sqrt r$。若 $r>1$，$F_J/E_J$ 的非平凡自同构翻转 $\sqrt r$ 和每个 $\sqrt{d_j}$，故把 $j\in J$ 的根变为其相反数。这些根均不在 $E_J$，它们生成的域既包含 $S_I^{(0)}$ 又严格大于 $E_J$，必为 $F_J$。因此 $\mathcal O_{E_J}$ 中不可能有该目标的平方和表示，否则唯一性会迫使该表示中出现 $\pm y_j^{(0)}$。当 $r=1$ 时，根均在 $E_J$，当然生成该域。

加一的选择满足

$$
(y_j^{(1)})^2=(y_j^{(0)})^2+\sqrt{d_j}+k_j\sqrt r+1 .
$$

所有出现的根式系数都为正。若 $J\ne\varnothing$，和中仍出现所有 $\sqrt{g_j}$ 以及 $\sqrt r$（$r=1$ 时后者为常数）。因此 $\mathbb Q(S_I^{(1)})$ 包含 $F_J$，反向包含由各根在 $F_J$ 中得到。给定根本身也生成 $F_J$。

最后，对 $D=2^b\ge4$，若 $r=1$ 取 $|J|=b$，若 $r>1$ 取 $|J|=b-1$，再取 $I=\{0\}\cup J$。用 $S=S_I^{(1)}$ 即得 (1)。同样大小的不同 $J,J'$ 有更大的并集，且 $F_J F_{J'}=F_{J\cup J'}$，故这些 $F_J$ 两两不同。取前缀 $I=\{0,\ldots,b-1\}$ 时，前 $b$ 个根都在次数至多 $2^b$ 的一个子域中。这里的递推没有限制所选素数或见证共轭的大小，也不需任何随机矩阵存在性结论。$\square$

## 8. 排除左端的全部坏参数

现在证明更强的平移结论。在 (5) 的相同假设下，对充分大的 $d$，所有坏参数都满足

$$
m-k\sqrt r\le CQ^3 .
\tag{15}
$$

这包括任意预先固定的正奇数 $k$ 最终都有效。取 $k_j=1$ 便可同时得到第 1 节的所有结论。

由 (5) 及 $Q\le d^{o(1)}$，只需处理 $k\sqrt r\le m/2$。此时 (10) 给出 $E\le 4C_0/3$。沿用第 3 至 5 节的记号和 (12)。以下各常数都与此范围内的 $k$ 无关。

**第一步，$W$ 的根式仅涉及固定的有限素数集。** 对任一额外项，由 (9)、(13) 得

$$
\frac vr\le e-d\le E Q^2\ll Q^2,\qquad
u=\frac{dr}{a^2v}\gg d/Q^2,\qquad
t=e/v\gg d/Q^2 .
$$

因此与这个 $e$ 配对的 $f=e\oplus g$ 满足 $f=tu\gg d^2/Q^4$。另一方面，由 (6) 得

$$
T(W\cdot W)=4T(S)+T(h^2)-E\ll d .
$$

若 $c_f\ne0$，则 $f/Q^2\le T(W\cdot W)$，故 $f\ll dQ^2$。对于充分大的 $d$，这与 $f\gg d^2/Q^4$ 不相容。于是 $\lambda Z$ 和 $W$ 的根式支撑至多在 $f=d\oplus g=r$ 处重合。由 (10)，

$$
\sum_{f\ne r} f\|c_f\|^2\le T(U\cdot U)\le C_0 .
\tag{16}
$$

尽管抽去 $c_r\sqrt r$ 后未必保整，仍可直接对 $W$ 用整性。设某奇素数 $q\nmid r$ 出现在 $W$ 的根式支撑中，记 $\sigma_q$ 为只翻转 $\sqrt q$ 的自同构。取使 $W_j-\sigma_q W_j\ne0$ 的一行。在第 3 节的环境域 $L$ 中，按 $1,w_q$ 展开 $W_j$，其余素根及 $\zeta$ 都在底域中。因 $w_q-\sigma_q w_q=\xi_q$，所以 $(W_j-\sigma_qW_j)/\sqrt q$ 是非零整元。它属于实多二次域 $\Omega$，故全部共轭平方的平均至少为一。这给出

$$
q\le T((W_j-\sigma_q W_j)^2)
   =4\sum_{q\mid f} f c_{jf}^2\le4C_0.
$$

令 $\mathcal P_0$ 为 $\{2\}$、$r$ 的素因子以及不超过 $4C_0$ 的素数的并集。所有 $W_j$ 的支撑均只涉及 $\mathcal P_0$。该集合固定，可要求 $N$ 超过其中所有素数，所以 $p\notin\mathcal P_0$。

**第二步，含 $d$ 的这一组至多有一项。** 若 $b_e\ne0$ 且 $e\oplus d$ 的素因子全在 $\mathcal P_0$ 中，则必有 $e=d$。事实上，$e$ 为奇数且 $e\ge d$，而 $e/d$ 约分后的分母至多为 $P_0=\prod_{q\in\mathcal P_0}q$。若 $e\ne d$，则 $e/d-1\ge1/P_0$，与 $e-d\le E Q^2\ll Q^2$ 矛盾。

再由 $Z\cdot W=h\sqrt d$ 得 $b_d\ne0$。确实，右侧的 $\sqrt g$ 坐标非零，因为 $k>0$，即使 $r=1$ 两项合并也不抵消。左侧要贡献此坐标，必有 $b_e,c_f$ 非零且 $e\oplus f=g$。于是 $e\oplus d=f\oplus r$ 仅涉及 $\mathcal P_0$，只能有 $e=d$。

**第三步，由顶点上的行位置恢复。** 在第 3 节的环境域中扩大 $\mathcal P$，使它包含 $\mathcal P_0$ 的全部奇素数。由 (12)，(7) 取等。因此每个顶点 $\eta$ 上，(8) 的向量 $A(\eta)$ 恰有一个非零坐标，该坐标为高斯单位。对 $W$ 作与 (8) 相同的顶点代入及投影，记结果为 $A_W(\eta)$。由于 $W-Z=2\tau Y$，这两个向量逐坐标满足

$$
A(\eta)\equiv A_W(\eta)\pmod{2\mathbb Z[i]} .
$$

高斯单位模 2 非零。由第一步，$A_W(\eta)$ 只依赖于 $\mathcal P_0$ 内的符号。因此固定这些符号后，$A(\eta)$ 的唯一非零坐标所在的行也随之确定。这里只断言行位置固定，单位本身仍可以改变。

令 $\chi_d(\eta)=\prod_{q\mid d}\eta_q$。保持 $\mathcal P_0$ 内的奇素数符号固定，平均其余的符号。由 (8)，只有 $e\oplus d$ 的素因子全在 $\mathcal P_0$ 中的项能在 $\chi_d A$ 的平均中保留。第二步表明

$$
\mathbb E\bigl[\chi_d(\eta)A(\eta)\mid
(\eta_q)_{q\in\mathcal P_0,\ q\ {\rm odd}}\bigr]
       =i^{-\nu(d)}b_d\ne0 .
$$

左边只能支撑在刚才确定的那一行上，右边却与已固定的符号完全无关。因此所有顶点的非零坐标都在同一行，记为 $j_*$。由 (8) 的特征正交性以及 (12) 对偶平方类的排除，$Z$ 在其他行全为零。

最后 $Z_{j_*}W_{j_*}=h\sqrt d\ne0$。第一步说明

$$
Z_{j_*}=\sqrt d\,\frac{h}{W_{j_*}}
\in \sqrt d\,\mathbb Q(\sqrt q:q\in\mathcal P_0).
$$

其中出现的每个根式指标 $e$ 均满足 $e\oplus d$ 仅涉及 $\mathcal P_0$。再用第二步，得 $Z=b_d\sqrt d$。按第 5 节开头恢复根 $\pm y$，便证明了 (15)。将第 6 节的中段取法改为 $k_j=1$ 时，只需照旧把 $N$ 取得充分大。第 7 节的域与长度论证全部保留。$\square$
