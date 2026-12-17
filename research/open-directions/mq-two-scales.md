# 两种平移尺度与任意无限实多二次域中的唯一平方和

2026 年 12 月 16 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文给出[四次辅助域稿](mq-universal-log.md)的另一种构造。对同一个新根式只试两种平移尺度。若较小尺度出现干扰项，它就约束较大尺度的所有干扰项，从而在较大尺度精确恢复新增平方。证明不需要预设新旧素因子支撑互素。

## 1. 结论与两种次数

设 $K\subseteq\mathbb Q(\sqrt p:p\text{ 为素数})$，$[K:\mathbb Q]=\infty$。记 $\mathcal O_K$ 为其中的代数整数环，$\ell_K(S)$ 为 $S$ 在该环中的最短平方和长度。记 $T$ 为归一化绝对迹，即在包含所给元素的任一数域中取有理迹再除以次数。将正平方自由数与素因子集合等同，写 $\oplus$ 表示对称差，所有根号在指定实嵌入中取正值。

**定理。** 存在固定的奇平方自由数 $r\ge1$、一列奇平方自由数 $d_j$ 及正奇数 $k_j$，其中 $\sqrt r,\sqrt{d_j}\in K$，$d_j\equiv r\bmod4$。令

$$
y_0=1,\qquad y_j=\frac{\sqrt{d_j}+k_j\sqrt r}{2},\qquad
g_j=d_j\oplus r\quad(j\ge1).
$$

这些 $y_j$ 都是整元。对任意有限 $I\subseteq\{0,1,2,\ldots\}$，记 $S_I=\sum_{j\in I}y_j^2$，$J=I\setminus\{0\}$。可以同时做到下列各点。

1. 在整个 $\mathcal O_K$ 中，$S_I$ 的每一个有限项平方和表示都只与给定表示相差换序、逐项变号及增删零项。因此 $\ell_K(S_I)=|I|$。不同子集和的归一化迹互异。
2. 令 $E_J=\mathbb Q(\sqrt{g_j}:j\in J)$。则 $\mathbb Q(S_I)=E_J$ 且 $[E_J:\mathbb Q]=2^{|J|}$。
3. 当 $J$ 非空时，全部给定根生成的域为 $F_J=E_J(\sqrt r)$。若 $r=1$，则 $F_J=E_J$。若 $r>1$，则 $[F_J:E_J]=2$，并且 $S_I$ 在自身定义域 $E_J$ 的整数环中没有平方和表示。

特别地，取 $I=\{0\}\cup J$，$J$ 非空，则

$$
\ell_K(S_I)=\log_2[\mathbb Q(S_I):\mathbb Q]+1
\ \ge\ \log_2[F_J:\mathbb Q].
$$

从 $y_0$ 起的前 $b$ 个根都在次数至多 $2^b$ 的子域中。因此对每个二幂 $D\ge4$，$K$ 中有无穷多个不同的 $D$ 次子域 $F$，其中各有一个整平方和在整个 $\mathcal O_K$ 中长度至少为 $\log_2 D$，并且在 $\mathcal O_F$ 中具有同样的长度和唯一性。故 $P(\mathcal O_F)\ge\log_2 D$。这里用容纳全部根的域 $F_J$ 给出 Pythagoras 数下界。若 $r>1$，单凭 $S_I\in E_J$ 不能对 $\mathcal O_{E_J}$ 作同样推论。

## 2. 最轻奇平方类及两种平移

记

$$
V=\{e:e\text{ 是正平方自由数且 }\sqrt e\in K\}.
$$

任一元素在有限个素数平方根的合成域中展开为根式的有理线性组合。每个非零项的根式均属于该元素生成的域，因为固定该元素的自同构必须逐项固定这些根式。故 $V$ 是无穷维二元向量空间，其奇数部分是余维至多一的子空间，也有无穷维。

对每个正整数 $N$，取

$$
d=d(N)=\min\{e\in V:e\text{ 为奇数，且有素因子大于 }N\}.
$$

这个最小值存在，且 $d(N)>N$。沿一列趋向无穷的 $N$，可令 $d$ 模四的余数固定。若余一，取 $r=1$。若余三，取此列中某一项为固定的 $r$。后续只用 $N>r$ 的项。若 $V$ 中有偶数，再固定一个 $2r_0\in V$，并要求 $N>2r_0$。

给定有限批旧目标 $S$，均为 $\mathcal O_K$ 中的有限平方和。令 $N$ 超过它们的根式展开中用到的全部素数。取 $p\mid d$，$p>N$，令 $\tau$ 为只翻转 $\sqrt p$ 的自同构在 $K$ 上的限制。它固定各 $S$ 和 $\sqrt r$，翻转 $\sqrt d$。当 $e\in V$ 且 $p\mid e$ 时，

$$
e\ge d\quad(e\text{ 奇}),\qquad e\ge2d/r_0\quad(e\text{ 偶}).
\tag{1}
$$

第二式只在有偶数时使用，因 $(e/2)\oplus r_0$ 是含 $p$ 的奇数且不超过 $er_0/2$。

以下每次固定同一个 $d$ 和 $p$，写

$$
m=\sqrt d,\qquad a=\gcd(d,r),\qquad
g=d\oplus r=dr/a^2,\qquad L=\sqrt g .
$$

取两种指数

$$
\gamma_1=1/20,\qquad \gamma_2=1/10.
$$

对 $\gamma\in\{\gamma_1,\gamma_2\}$，令 $k$ 为距 $(m-d^\gamma)/\sqrt r$ 最近的正奇数之一，并置

$$
x=m-k\sqrt r=d^\gamma+O_r(1),\qquad y=\frac{\sqrt d+k\sqrt r}{2}.
\tag{2}
$$

对充分大的 $d$，$x>0$。$y$ 满足首一方程 $X^2-k\sqrt r X+(k^2r-d)/4=0$，故为整元。称 $\sqrt d$ 与 $\sqrt r$ 异号的嵌入为小支，亦即 $\sqrt g$ 取负值的嵌入。小支上 $|y|=x/2$，另一支上 $|y|=m-x/2$。$\tau$ 交换两支。

下文证明两种选择中至少一种同时对所有旧目标有效。这里的有效指 $S+y^2$ 的任一整平方和表示必含根 $\pm y$。所有估计都在固定 $K,r$、可能用到的 $r_0$ 及有限批旧目标后令 $d\to\infty$，与竞争表示的行数及其所用数域无关。

## 3. 表示的两项迹约束

任取表示

$$
\sum_{j=1}^n Y_j^2=S+y^2,\qquad
Y_j=\sum_{e\in V} C_{je}\sqrt e\in\mathcal O_K .
$$

记 $b_{je}=2C_{je}$（$p\mid e$），$c_{jf}=2C_{jf}$（$p\nmid f$），缺项均记零。用 $b_e,c_f$ 表示对应的实列向量。于是

$$
Z=Y-\tau Y=\sum_{p\mid e} b_e\sqrt e,\qquad
W=Y+\tau Y=\sum_{p\nmid f} c_f\sqrt f,\qquad
Z\cdot W=k\sqrt{dr}.
\tag{3}
$$

在每个实嵌入下，$\|Z\|\le m+O(1)$。这是因为 $\|Y\|\le |y|+\sqrt S$，而同一嵌入下 $|y|+|\tau y|=m$，旧目标的所有共轭有固定上界。由特征正交性，

$$
\sum_{j,e:\,p\mid e}\frac ed b_{je}^2
=\frac1d T\bigl(Z\cdot Z\bigr)\le1+O(d^{-1/2}).
\tag{4}
$$

### 3.1. 共同分母及奇根式下界

所有 $C_{je}$ 有共同二幂分母 $Q\le d^{o(1)}$，并且

$$
\sum_{j,e:\,p\mid e,\ e\text{ 奇}} b_{je}^2\ge1.
\tag{5}
$$

为完整起见，给出[奇根式下界](mq-universal-log.md)在这里的证明。在 $\mathbb Q(\zeta)$ 上工作，其中 $\zeta=\exp(2\pi i/8)$。它的整数环为 $R=\mathbb Z[i]\oplus\zeta\mathbb Z[i]$，例如可用 $X^4+1$ 的判别式及平移后在 2 处的 Eisenstein 性验证。对所用的每个奇素数 $q$，置 $\xi_q=\sqrt q$（$q\equiv1\bmod4$）或 $i\sqrt q$（$q\equiv3\bmod4$），$w_q=(1+\xi_q)/2$。依次加入这些根式时，前层在新素数 $q$ 不分歧，因为此前各生成域只在各自判别式的素因子处分歧。$1,w_q$ 的相对判别式为 $\pm q$，其理想平方自由，故局部指数均为一。于是环境整数环中的元素唯一表示为系数在 $R$ 中的各 $w_q$ 的多仿射多项式。

对非零 $Y_j$，令 $s$ 为其非零项所含奇素因子数的最大值。这也是相应多仿射多项式的总次数，因为从 $\xi_q$ 到 $w_q$ 只作逐变量可逆仿射换元。代回 $w_q=(1+\xi_q)/2$，可知每个奇平方自由数 $f$ 对应的 $2^s(C_{jf}+\sqrt2 C_{j,2f})$ 都是整元，故 $2^s C_{je}\in\mathbb Z$。取达到 $s$ 的一项，由

$$
s!/4^s\le T(Y_j^2)=\sum_e e C_{je}^2\le O(d)
$$

得 $s=O(\log d/\log\log d)$。所以各行取最大二幂分母即可。

由 (3) 及 $k$ 为奇数、$dr\equiv1\bmod4$，

$$
\left(\sum_j Z_j\right)^2\equiv\sum_j Z_j^2
\equiv Z\cdot W=k\sqrt{dr}\equiv1\pmod2 .
$$

故 $(\sum_j Z_j-1)/(1+i)$ 的平方为整元，商本身也为整元。对每个符号向量 $(\eta_q)_q$，$\eta_q=\pm1$，把整基展开中的 $w_q$ 代为 $(1+\eta_q)/2$。这是到 $R$ 的 $R$ 线性映射，保持模 $1+i$ 的同余。再投影到 $R=\mathbb Z[i]\oplus\zeta\mathbb Z[i]$ 的第一分量，仍保持同余。由于 $\sqrt2=(1-i)\zeta$，此复合映射将 $Z_j$ 送到高斯整数

$$
A_j(\eta)=\sum_{p\mid e,\ e\text{ 奇}} b_{je}i^{-\nu(e)}
\prod_{q\mid e}\eta_q,\qquad
\nu(e)=\#\{q\mid e:q\equiv3\bmod4\}.
$$

无需假定该映射保持乘法。每个顶点上 $\sum_j A_j(\eta)\equiv1\bmod(1+i)$，故 $\sum_j|A_j(\eta)|^2\ge1$。对顶点平均，得 (5)。

由 (1)、(4)、(5)，任何含 $p$ 的偶数项如果非零，就至少贡献 $(2/r_0)Q^{-2}$ 的额外代价，超过 $O(d^{-1/2})$。故 $Z$ 只有奇数项。再由 (4)、(5) 知 $\sum_{p\mid e}\|b_e\|^2$ 在 $1$ 与 $1+O(d^{-1/2})$ 之间，分母整除 $Q^2$，因此

$$
\sum_{p\mid e}\|b_e\|^2=1,\qquad
1\le e/d\le1+d^{-1/2+o(1)}
\quad\text{只要 }b_e\ne0 .
\tag{6}
$$

最后一个估计使用每个非零 $b_{je}$ 的绝对值至少为 $1/Q$。特别地，$|b_{je}|\le1$。

### 3.2. 小支上的配对

对每个 $p\mid e$ 的 $e\in V$ 令 $f=e\oplus g$。这是到 $p\nmid f$ 的全部指标的双射。在小支上，$\sqrt e$ 与 $\sqrt f$ 的符号相反。两个不同的含 $p$ 的指标不可能相差 $g$，所以在固定 $\sqrt g$ 的符号后，这些指标的符号函数仍两两正交。对小支上 $\|2Y\|^2$ 取平均，得到

$$
\sum_{p\mid e}\|b_e\sqrt e-c_{e\oplus g}\sqrt{e\oplus g}\|^2
=4T(S)+x^2.
\tag{7}
$$

此处 $S$ 的小支平均等于 $T(S)$，因为 $\tau$ 交换两支并固定 $S$。各项根号在公式中均取正值。所有条件平均可在包含当前数据的某个有限多二次层进行。

对 (3) 的内积提取 $\sqrt g$ 所在的根式分量，亦即对两边乘上 $\sqrt g$ 的符号函数后取平均，得

$$
\sum_{p\mid e}\langle b_e,c_{e\oplus g}\rangle
\sqrt{e(e\oplus g)}
=k\sqrt{dr}=m(m-x).
\tag{8}
$$

## 4. 一个小尺度项对另一个尺度的约束

称 $b_{je}\ne0$ 且 $e\ne d$ 的位置为额外项。若较小尺度 $\gamma_1$ 的所有旧目标的所有表示都没有额外项，直接进入第 5 节末尾的恢复步骤。否则，在该尺度固定任一旧目标的一种表示的一个额外项。以下把它与较大尺度 $\gamma_2$ 下任一旧目标的任一表示的任一额外项比较。

先对两种尺度的任一额外项分别估计。写

$$
f=e\oplus g,\qquad e=tv,\qquad f=tu,\qquad uv=g,\qquad
b=b_{je},\quad c=c_{jf}.
$$

这里 $v=\gcd(e,g)$，$t$ 与 $g$ 互素。特别地 $p\mid v$。由 (6) 及 $e\ne d$，

$$
0<\frac ed-1=\frac{rt-a^2u}{a^2u}\le d^{-1/2+o(1)}.
\tag{9}
$$

因为分子是正整数且 $a\mid r$ 固定有界，故 $u\ge d^{1/2-o(1)}$。同时 $t/u=(a^2/r)(e/d)$ 有固定的正上下界。由 (7)，

$$
|cu-bL|=\sqrt{\frac ut}\,|c\sqrt f-b\sqrt e|
\le O(d^\gamma).
$$

用 $1/Q\le |b|\le1$，得 $c\ne0$，$q=c/b>0$，且

$$
|qu-L|\le d^{\gamma+o(1)} .
\tag{10}
$$

再用 $|c|\ge1/Q$ 得 $u\le d^{1/2+o(1)}$。结合下界得 $u,v,t=d^{1/2+o(1)}$，$|c|\le d^{o(1)}$。由 $q=(Qc)/(Qb)$，约分后分子分母均至多 $d^{o(1)}$。此处 (4) 中的误差与 $x$ 无关，因而这些估计在两个尺度下同样适用。

对较小尺度固定的一项和较大尺度任意选的一项，分别加下标 $1,2$。考虑

$$
R_1=q_1u_1-q_2u_2,\qquad R_2=q_1q_2u_1-v_2.
$$

由 (10) 得 $|R_1|\le d^{1/10+o(1)}$。又

$$
R_2=\frac{(q_1u_1)(q_2u_2)-g}{u_2},
$$

所以 $|R_2|\le d^{1/10+o(1)}$。设 $B$ 是 $q_1,q_2$ 的分母之积，$B\le d^{o(1)}$。若 $R_1,R_2$ 均非零，则整数 $BR_1$ 被 $\gcd(u_1,u_2)$ 整除，整数 $BR_2$ 被 $\gcd(u_1,v_2)$ 整除。由于 $u_2v_2=g$ 平方自由且 $u_1\mid g$，

$$
d^{1/2-o(1)}\le u_1=\gcd(u_1,u_2)\gcd(u_1,v_2)
\le B^2|R_1R_2|\le d^{1/5+o(1)},
$$

矛盾。因此

$$
q_2u_2=q_1u_1\qquad\text{或}\qquad
q_2u_2=\frac g{q_1u_1}.
$$

第二种情形下 $|g/(q_1u_1)-L|=L|q_1u_1-L|/(q_1u_1)$，右端与原误差同阶。于是较大尺度每一个额外项均满足

$$
|qu-L|\le d^{1/20+o(1)}.
\tag{11}
$$

这个结论只约束带系数的乘积 $qu$，不要求两次出现的分割 $\{u,v\}$ 相同。推导也没有假设 $d$ 与 $r$ 互素，二者的交集在 (9) 中由 $a$ 记录。

## 5. 排除额外项与恢复

仍假设在较小尺度找到过一个额外项。现固定较大尺度的任一目标和任一表示，令

$$
\alpha=\|b_d\|^2,\qquad
\beta=\sum_{e\ne d,\,p\mid e}\|b_e\|^2=1-\alpha,\qquad
w=c_r\sqrt r .
$$

因 $d\oplus g=r$，(7) 给出

$$
\|w-mb_d\|^2\le x^2+4T(S).
\tag{12}
$$

对于任一额外项，由 $f=tu,e=tv,uv=g$ 知 $q\sqrt{f/e}=qu/L$。利用 (11)、$L\asymp_r m$ 及 $e\ge d$，

$$
\frac{bc\sqrt{ef}}{m}=b^2\frac em\frac{qu}{L}
\ge b^2\left(m-d^{1/20+o(1)}\right).
$$

这条逐项界的误差带有因子 $b^2$，故求和时无需控制项数。从 (8) 除以 $m$ 后得

$$
m-x\ge \langle b_d,w\rangle+\beta\left(m-d^{1/20+o(1)}\right).
$$

代入 $w=mb_d+(w-mb_d)$，再用 (12) 得

$$
x\le\sqrt{1-\beta}\sqrt{x^2+4T(S)}
     +\beta d^{1/20+o(1)}.
$$

现在 $x=d^{1/10}+O_r(1)$。用 $\sqrt{1-\beta}\le1-\beta/2$ 及 $\sqrt{x^2+4T(S)}\le x+2T(S)/x$，推出

$$
\beta\left(x/2-d^{1/20+o(1)}\right)\le2T(S)/x .
$$

故 $\beta=O(x^{-2})$。若 $\beta>0$ 则 $\beta\ge Q^{-2}=d^{-o(1)}$，矛盾。因此在这个尺度也没有额外项。

综上，对充分大的每个候选 $d$，有一个尺度使整批目标的所有表示都满足 $Z=b_d\sqrt d$。由第 3 节的顶点求值得 $b_{jd}i^{-\nu(d)}\in\mathbb Z[i]$，所以 $b_{jd}\in\mathbb Z$。由 (6) 知恰有一个分量为 $\pm1$，其余均为零。调整行序及符号后令 $Z_1=\sqrt d$。由 (3) 知 $W_1=k\sqrt r$，故 $Y_1=y$。删去这一项即得 $S$ 的表示。反过来给任一旧表示添上 $y$ 即可。选择尺度时使用了是否存在额外项的二分，结论是存在性断言。

## 6. 递推与域的识别

由 $y_0=1$ 开始。零的表示只有零项，而非零整根的共轭平方的平均至少为一，故 1 的表示只有单个非零根 $\pm1$。已有前若干个根后，以它们的全部子集平方和为旧目标，令 $N$ 还超过此前全部 $d_i$ 的素因子。按上面的论证取新根 $y_j$，并令

$$
T(y_j^2)=\frac{d_j+k_j^2r}{4}>\sum_{i<j}T(y_i^2).
$$

只要预先让 $N$ 足够大就能满足此式。于是不同有限子集和按最后一个不同的指标即可区分归一化迹。每一有限子集的任一表示按最大下标逐次剥离，便得全部表示唯一。

令 $a_j=\gcd(d_j,r)$。由

$$
y_j^2=\frac{d_j+k_j^2r}{4}+\frac{k_j a_j}{2}\sqrt{g_j}
$$

和第 2 节的逐项固定论证，知 $\mathbb Q(S_I)=E_J$。每个 $g_j$ 含一个此前以及 $r$ 中均未出现的素因子。对任一非空有限组考察最大指标，可知 $g_j$ 线性无关，且 $r>1$ 时连同 $r$ 仍线性无关。因此 $[E_J:\mathbb Q]=2^{|J|}$，$r>1$ 时 $[E_J(\sqrt r):E_J]=2$。

若 $J$ 非空，全部根都在 $F_J=E_J(\sqrt r)$ 中。若 $r>1$，$F_J/E_J$ 的非平凡自同构同时翻转 $\sqrt r$ 和各 $\sqrt{d_j}$，把 $j\in J$ 的每个 $y_j$ 变为 $-y_j$。所以每一个这样的根都在 $E_J$ 外，全部根生成的域正是 $F_J$。若 $S_I$ 在 $\mathcal O_{E_J}$ 中有平方和表示，这也是一个 $\mathcal O_K$ 表示，唯一性迫使上述根按符号出现，矛盾。若 $r=1$，各根已在 $E_J$ 中，生成的域因包含 $S_I$ 也等于 $E_J$。

最后，对任一 $D=2^b\ge4$，取 $|J|=b$（$r=1$）或 $b-1$（$r>1$），并令 $I=\{0\}\cup J$。每个 $F_J$ 都为 $D$ 次域，$J$ 变化给出无穷多个不同的域，因为 $F_JF_{J'}=F_{J\cup J'}$ 且不同等势指标集的并集严格更大。这证明第 1 节全部断言。

## 7. 使平方和本身生成容纳全部根的域

还有一种选择使每个子集的平方和都生成该子集全部根生成的域。若 $r=1$，直接用第 1 节的构造。若 $r>1$，从 $\widetilde y_0=1$ 重新递推，每一步对两种尺度都使用

$$
\widetilde y=1+\frac{\sqrt d+k\sqrt r}{2}.
$$

每轮的旧目标取此前这套新根的全部子集平方和，重新选择 $N$ 和尺度。下面核对恢复步骤，仍用 $Y$ 表示竞争表示的根向量。

此时 (3) 的内积改为

$$
Z\cdot W=(k\sqrt r+2)\sqrt d .
$$

模 2 的值不变，故 (5) 仍成立。由 $|\widetilde y|+|\tau\widetilde y|\le m+2$，(4) 及其推出的 (6) 也成立。在小支上，若 $\sqrt r$ 的符号为 $\eta$，则 $2\widetilde y$ 的值为 $2-\eta x$。由于 $r>1$ 且 $g$ 含 $r$ 中没有的素数 $p$，两个平方类 $r,g$ 独立。固定 $\sqrt g$ 为负值后 $\eta$ 的两号仍各占一半。于是 (7) 右边变为

$$
4T(S)+x^2+4.
$$

在 (8) 中提取的是 $\sqrt g$ 所在的分量。新出现的 $2\sqrt d$ 位于另一分量，因为 $d\oplus g=r\ne1$。所以 (8) 完全不变。第 4 节的估计均保持，(12) 的右边多出常数 4，第 5 节随后不等式中的 $T(S)$ 改为 $T(S)+1$，仍得 $\beta=0$。恢复时 $W_1=k\sqrt r+2$，故 $Y_1=\widetilde y$。这就给出同样的全部表示唯一性。取 $N$ 充分大，可照旧令新增平方的归一化迹超过此前各项之和。

为统一次数的表述，$r=1$ 时记 $\widetilde y_j=y_j$。在相应构造中仍用 $d_j,g_j,a_j,E_J,F_J$ 的记号，记 $\widetilde S_I=\sum_{j\in I}\widetilde y_j^2$。对任意两个有限指标集 $I,I'$，令 $J=(I\mathbin{\triangle}I')\setminus\{0\}$。若 $J$ 非空，则

$$
\mathbb Q(\widetilde S_I-\widetilde S_{I'})
=F_J,\qquad
[F_J:\mathbb Q]=
\begin{cases}
2^{|J|}, & r=1,\\
2^{|J|+1}, & r>1 .
\end{cases}
$$

在 $r=1$ 时这由第 6 节的展开直接得到。在 $r>1$ 时，

$$
\widetilde y_j^2
=1+\frac{d_j+k_j^2r}{4}
+k_j\sqrt r+\sqrt{d_j}+\frac{k_ja_j}{2}\sqrt{g_j}.
$$

由于各 $g_j$ 与 $r$ 合起来线性无关，所有 $d_j=g_j\oplus r$ 与 $g_j$ 的根式互异，也都不同于 $\sqrt r$。因此对每个 $j\in J$，差中仍有 $\sqrt{d_j}$ 和 $\sqrt{g_j}$ 的非零项。由逐项固定论证，差生成的域包含这两个根式，进而包含它们的乘积除以适当有理数所得的 $\sqrt r$。这就给出所述等式，即使差中的 $\sqrt r$ 单项消去也无妨。若 $J$ 为空，差只可能为 $0,\pm1$，定义次数为一。

取 $I'=\varnothing$，所得定义域恰为该子集所有根生成的域。特别地，对每个 $D=2^b\ge4$，第 6 节末尾选出的无穷多个 $D$ 次域在本构造中都由相应的平方和生成，且该平方和在整个 $\mathcal O_K$ 中的长度为 $b+1$（$r=1$）或 $b$（$r>1$）。
