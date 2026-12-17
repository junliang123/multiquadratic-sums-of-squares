# 任意无限实多二次域中按定义次数计的唯一平方和

2026 年 12 月 16 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文加强[一般无限域的唯一表示定理](mq-involution.md)，对前若干个根所在数域的次数给出上界。证明沿用[多数符号稿](mq-signed-descent.md)的整基展开及两支估计，改用一个固定的四次辅助域，并在奇平方自由数对应的根式上证明迹下界。下文给出全部论证。

## 1. 结论

设 $K\subseteq\mathbb Q(\sqrt p:p\text{ 为素数})$，$[K:\mathbb Q]=\infty$。记 $\mathcal O_K$ 为其整数环，$\ell_K(S)$ 为 $S$ 在此环中能表示成的最少平方项数。记 $T$ 为归一化绝对迹，即在包含所给元素的任一数域中取有理迹再除以次数。以下所有根号在指定的实嵌入中均取正值。

**定理。** 存在固定的双二次数域 $H\subset K$ 及一列正奇平方自由数 $d_1,d_2,\ldots$，使 $\sqrt{d_j}\in K$，且对任一有限指标集 $J\subseteq\{1,2,\ldots\}$，

$$
F_J=H(\sqrt{d_j}:j\in J),\qquad [F_J:\mathbb Q]=2^{2+|J|}.
$$

可以取 $y_0=1$ 和 $y_j\in\mathcal O_{F_{\{j\}}}$（$j\ge1$），使对任意有限指标集 $I,I'\subseteq\{0,1,2,\ldots\}$，记 $S_I=\sum_{j\in I}y_j^2$，有下列结论。

1. $S_I$ 在整个 $\mathcal O_K$ 中的任意有限项平方和表示，都只与给定表示相差换序、逐项变号及增删零项。特别地，$\ell_K(S_I)=|I|$。
2. 若 $I\ne I'$，则 $T(S_I)\ne T(S_{I'})$，故两个子集和不共轭。
3. 若 $J=(I\mathbin{\triangle}I')\setminus\{0\}$ 非空，则 $\mathbb Q(S_I-S_{I'})=F_J$。若 $J$ 为空，则差为有理整数。

特别地，从 $y_0$ 起的前 $b$ 个根及其平方和均在次数至多 $2^{b+1}$ 的子域中。取 $b\ge2$，这一个平方和的定义次数恰为 $2^{b+1}$。因此对每个二幂 $D\ge8$，$K$ 中有无穷多个不同的 $D$ 次子域，每个都由其中一个整平方和生成，该平方和在整个 $\mathcal O_K$ 中长度为 $\log_2 D-1$。确实，可取 $I=\{0\}\cup J$，让 $|J|=\log_2 D-2$ 固定而 $J$ 变化，由 $F_JF_{J'}=F_{J\cup J'}$ 及次数公式知这些域互异。在任给次数上限 $X\ge8$ 下可得长度 $\lfloor\log_2 X\rfloor-1$。

## 2. 选取新根及其四个符号

把正平方自由数与素因子集合等同，写 $\oplus$ 表示对称差。平方类空间

$$
V=\{e:\ e\text{ 为正平方自由数且 }\sqrt e\in K\}
$$

是无穷维的二元向量空间。事实上，任一元素在有限个素根的合成域中展开为根式的有理线性组合，非零项的根式都属于该元素生成的域。这是因为固定该元素的翻号必须逐项固定这些根式。由此也知 $K$ 由 $V$ 对应的根式生成。$V$ 中的奇数构成余维至多一的子空间，仍为无穷维。

选两个独立的奇字 $r_1,r_2\in V$。这里和下文的奇字指奇平方自由数。如果 $V$ 中有模四余三的奇字，则要求 $r_1\equiv3\bmod4$。置

$$
H=\mathbb Q(\sqrt{r_1},\sqrt{r_2}),\qquad
V_H=\{1,r_1,r_2,r_1\oplus r_2\}.
$$

记 $P$ 为 $r_1r_2$ 的素因子集。对 $\sigma\in G=\operatorname{Gal}(H/\mathbb Q)$，令 $\rho(\sigma)=-1$ 当且仅当两个生成根式均被翻号，其他三个位置均取 $+1$。对分别只翻一个生成根式的两个自同构 $\tau_1,\tau_2$，每个都使 $\rho(\sigma\tau_j)\ne\rho(\sigma)$ 的比例恰为 $1/2$。

给定有限批旧目标 $S$，均为 $\mathcal O_K$ 的有限平方和。取阈值 $N$ 超过 $P$ 中所有素数以及各 $S$ 的根式展开所用的素数。若 $V$ 中含偶数，再固定一个 $2r\in V$，要求 $N>2r$。令

$$
d=\min\{e\in V:e\text{ 为奇数，且有素因子大于 }N\}.
$$

该集合非空，且 $N\to\infty$ 时 $d\to\infty$。任取 $p\mid d$，$p>N$，令 $\tau$ 为只翻转 $\sqrt p$ 的自同构在 $K$ 上的限制。它固定 $H$ 和各 $S$，翻转 $\sqrt d$。特别地，$\sqrt d$ 的两种符号都能延拓 $H$ 的每个嵌入。对每个 $p\mid e$ 的 $e\in V$ 有

$$
e\ge d\quad(e\text{ 奇}),\qquad e\ge 2d/r\quad(e\text{ 偶}).
\tag{1}
$$

第二式只在存在偶字时使用。此时写 $e=2f$，则 $f\oplus r\in V$ 是含 $p$ 的奇字，所以 $d\le f\oplus r\le fr$。

若 $d\equiv1\bmod4$ 置 $\delta=1$，否则置 $\delta=\sqrt{r_1}$。取

$$
h\in\delta+2\sum_{a\in V_H}\mathbb Z\sqrt a,\qquad
|\sigma h-\rho(\sigma)\sqrt d|\le C_H\qquad(\sigma\in G),
\tag{2}
$$

并要求 $h$ 的四个根式坐标都非零。确实，基 $(\sqrt a)_{a\in V_H}$ 的实嵌入矩阵可逆，把指定的四个实数反解为四个实系数。每个系数取到指定奇偶类的最近非零整数，误差至多二，故 $C_H=2\sum_{a\in V_H}\sqrt a$ 即可。

规定新根为

$$
y=\frac{\sqrt d+h}{2}.
$$

它属于 $\mathcal O_{H(\sqrt d)}$，因为 $(\sqrt d+\delta)/2$ 满足首一方程 $X^2-\delta X+(\delta^2-d)/4=0$，再加 $(h-\delta)/2$ 仍为整元。对限制到 $H$ 为 $\sigma$ 的实嵌入，称 $\sqrt d$ 取符号 $-\rho(\sigma)$ 的一支为小支。小支上 $|y|\le C_H/2$，另一支上 $|y|\le\sqrt d+C_H/2$。

## 3. 整基展开与奇根式的迹下界

取包含所用全部奇素数的有限集 $\mathcal P$，在数域 $\mathbb Q(\zeta,\sqrt q:q\in\mathcal P)$ 中工作，其中 $\zeta=\exp(2\pi i/8)$。置 $R=\mathbb Z[\zeta]=\mathbb Z[i]\oplus\zeta\mathbb Z[i]$。这是 $\mathbb Q(\zeta)$ 的整数环。例如 $X^4+1$ 的判别式只有素因子 2，在 2 处平移 $X\mapsto X+1$ 后是 Eisenstein 多项式，幂基在此处也极大。对每个 $q\in\mathcal P$ 置

$$
\xi_q=\begin{cases}
\sqrt q,&q\equiv1\bmod4,\\
i\sqrt q,&q\equiv3\bmod4,
\end{cases}
\qquad w_q=(1+\xi_q)/2.
$$

每次加一个这样的根式，前层在 $q$ 不分歧，因为此前各生成域的判别式均不含 $q$。$1,w_q$ 的相对判别式为 $\pm q$，其理想平方自由，故这两个整元构成相对整基。这里用到整格的局部指数的平方整除其判别式。归纳可知，每个整元唯一写成系数属于 $R$ 的各 $w_q$ 的多仿射多项式。

对任一实多二次整元 $x=\sum_e c_e\sqrt e$，有

$$
T(x^2)=\sum_e e c_e^2
$$

因为不同根式对应不同特征。若 $T(x^2)\le Cd$，$C$ 固定，则所有 $c_e$ 有共同二幂分母 $Q\le d^{o(1)}$。具体地，对非零 $x$ 令 $k$ 是其非零项所含奇素因子数的最大值。从变量 $\xi_q$ 改写为 $w_q$ 不改变多仿射多项式的总次数 $k$。再代回 $w_q=(1+\xi_q)/2$，可知对每个奇平方自由数 $f$，$2^k(c_f+\sqrt2c_{2f})$ 是整元，缺项按零处理。由于 $\mathcal O_{\mathbb Q(\sqrt2)}=\mathbb Z[\sqrt2]$，所有 $2^kc_e$ 都是整数。取达到 $k$ 的一项得 $k!/4^k\le Cd$，故 $k=O_C(\log d/\log\log d)$。可对任意有限批满足同一迹界的整元取最大分母，仍有同一估计。

下面考虑任一旧目标及任一有限项表示

$$
\sum_{j=1}^m Y_j^2=S+y^2,\qquad Y_j\in\mathcal O_K.
\tag{3}
$$

写 $Y_j=\sum_e c_{je}\sqrt e$，则

$$
Z_j=Y_j-\tau Y_j=\sum_{p\mid e} b_{je}\sqrt e,\qquad b_{je}=2c_{je}.
$$

由两支上 $y$ 的界及 $S$ 的所有共轭有界，小支上 $\|Y\|\le C$，另一支上 $\|Y\|\le\sqrt d+C$，这里是各嵌入下的欧氏范数，$C$ 只依赖 $H$ 与固定的旧目标。于是上面的共同分母界适用于所有行，且

$$
\sum_{j,e:\,p\mid e}\frac ed b_{je}^2
=\frac1d T\left(\sum_jZ_j^2\right)
\le 1+O(d^{-1/2}).
\tag{4}
$$

**奇根式下界。** 无论表示的行数为多少，恒有

$$
\sum_{j,e:\,p\mid e,\ e\text{ 奇}} b_{je}^2\ \ge\ 1.
\tag{5}
$$

事实上，由 (3) 得

$$
\left(\sum_j Z_j\right)^2
\equiv \sum_j Z_j^2
\equiv \sum_j Z_j(Y_j+\tau Y_j)
=h\sqrt d\equiv1\pmod2 .
$$

最后一步使用 $h\equiv\delta\bmod2$ 以及 $\sqrt{\delta^2 d}\equiv1\bmod2$，后者成立是因为 $\delta^2d\equiv1\bmod4$。因此 $(\sum_j Z_j-1)/(1+i)$ 的平方为整元，商本身也是整元。

取任一符号向量 $\eta=(\eta_q)_q\in\{\pm1\}^{\mathcal P}$，将整基展开中的 $w_q$ 代为 $(1+\eta_q)/2$。这是从环境整数环到 $R$ 的 $R$ 线性映射，故保持刚得到的模 $1+i$ 的同余。再取 $R=\mathbb Z[i]\oplus\zeta\mathbb Z[i]$ 的第一分量，同样保持这一同余。由于 $\sqrt2=(1-i)\zeta$，这两步对 $Z_j$ 的所得值恰为高斯整数

$$
A_j(\eta)=\sum_{p\mid e,\ e\text{ 奇}}b_{je}i^{-\nu(e)}
\prod_{q\mid e}\eta_q,\qquad
\nu(e)=\#\{q\mid e:q\equiv3\bmod4\}.
$$

此处只对已经写成多仿射形式的根式展开求值，无需该映射保持乘法。每个顶点上 $\sum_j A_j(\eta)\equiv1\bmod(1+i)$，因而 $\sum_j|A_j(\eta)|^2\ge1$。对所有顶点平均，不同奇字的符号乘积正交，即得 (5)。

## 4. 最轻奇字与其他活动奇字的间隙

称 $c_{je}\ne0$ 的指标为该行的活动指标。以下证明，对任一活动奇字 $e$，若 $p\mid e$ 且 $e\ne d$，则

$$
\frac ed-1\ge d^{-1/4-o(1)}.
\tag{6}
$$

这里允许 $d$ 与固定的 $P$ 重叠。写 $d=d_0d'$，$d_0$ 只含 $P$ 中的素因子，$d'$ 不含这些素因子。对上述 $e$ 写

$$
e=a t v,\qquad d'=uv,
$$

其中 $a$ 只含 $P$ 中的素因子，$v=\gcd(e,d')$ 含 $p$，$t$ 与 $d$ 及 $P$ 均互素。置 $a_0=a\oplus d_0$。

固定该行，略去下标 $j$。把根式指标按模 $V_H+\langle d\rangle$ 的陪集分组。固定 $H$ 的嵌入及 $\sqrt d$ 的符号后，各组的值在余下的翻号下按互异特征变化。因为两个代表之差不在所固定的平方类空间时，存在一个固定该空间而将两个代表异号翻转的自同构。故在这些延拓上取平方平均恰得到各组值的平方和。特别地，每组在小支上的绝对值至多为 $C$，在两支上都至多为 $C'\sqrt d$。所有平均均可在包含给定实数域元素的有限多二次层中进行。

含 $e$ 的组的值为

$$
\sqrt{a_0tu}\left(A+\frac{\sqrt d}{u}B\right),\qquad
A=\sum_{b\in a_0\oplus V_H}c_{btu}\frac{\sqrt b}{\sqrt{a_0}},\qquad
B=\sum_{b\in a\oplus V_H}c_{btv}\frac{\sqrt b}{\sqrt{a_0}\sqrt{d_0}}.
$$

确实，$a_0tu=e\oplus d\in V$，其余指标由这两端各自加上 $V_H$ 得到。$A,B\in H$，且 $B\ne0$，因为其中 $b=a$ 对应的系数非零，而不同 $b$ 的根式线性无关。按第 3 节，$Q_0=Q a_0d_0\le d^{o(1)}$ 可使 $Q_0A,Q_0B$ 都是整元。$a_0,d_0$ 只来自固定的有限集。

对 $\sigma\in G$ 先用小支，再对两支取半和与半差，增大固定常数 $C$ 后有

$$
\begin{aligned}
\left|\sigma A-\rho(\sigma)\frac{\sqrt d}{u}\sigma B\right|
 &\le\frac{C}{\sqrt{tu}},\\
|\sigma A|&\le C\sqrt{\frac d{tu}},&
|\sigma B|&\le C\sqrt{\frac ut}.
\end{aligned}
\tag{7}
$$

若 $A=0$，第一式直接给 $|\sigma B|\le C\sqrt{u/(dt)}$，对非零整元 $Q_0B$ 取绝对范数即得 $dt/u\le C^2Q_0^2$。但 $dt/u=d_0tv=(d_0/a)e\gg_H d$，矛盾。

若 $A/B$ 是非零有理数，则至少四分之一的 $\sigma$ 满足 $\rho(\sigma)$ 与此数异号。在这些位置上，(7) 第一式左边为两项绝对值之和，故 $|\sigma A|\le C/\sqrt{tu}$，$|\sigma B|\le C\sqrt{u/(dt)}$。其余位置用 (7) 第二行。对 $Q_0 A,Q_0 B$ 分别取绝对范数后开四次方，由非零整元的绝对范数至少为一得

$$
tu\le C^2Q_0^2 d^{3/4},\qquad
dt/u\le C^2Q_0^2 d^{3/4}.
$$

相乘得 $t\le d^{1/4+o(1)}$。

若 $A/B$ 不在 $\mathbb Q$ 中，可取 $\lambda\in\{\tau_1,\tau_2\}$ 移动它，故 $W=A\lambda B-(\lambda A)B\ne0$。在 $\rho(\sigma)=\rho(\sigma\lambda)$ 的一半嵌入上，用 (7) 第一式同时估计 $\sigma A$ 和 $\sigma\lambda A$ 时主项抵消，得到

$$
|\sigma W|\le \frac{2C}{\sqrt{tu}}\,C\sqrt{\frac ut}=\frac{2C^2}{t}.
$$

另一半用 (7) 第二行，得 $|\sigma W|\le2C^2\sqrt d/t$。对非零整元 $Q_0^2W$ 取绝对范数后开四次方，得 $t\le 2C^2Q_0^2 d^{1/4}$。

由此各情形均给 $t\le d^{1/4+o(1)}$。因 (1) 给 $e/d=at/(d_0u)\ge1$，故 $u\le at/d_0$。当 $e\ne d$ 时整数 $at-d_0u$ 至少为一，遂有 $e/d-1\ge1/(d_0u)\ge d^{-1/4-o(1)}$。这就证明了 (6)，阈值与表示及其行数无关。

## 5. 恢复一整个平方

从 (4) 减去 (5) 得

$$
\sum_{j,e:\,p\mid e,\ e\text{ 奇}}
\left(\frac ed-1\right)b_{je}^2
+\sum_{j,e:\,p\mid e,\ e\text{ 偶}}\frac ed b_{je}^2
\le O(d^{-1/2}).
$$

由 (1) 每项非负。任一非零 $b_{je}$ 的绝对值至少为 $d^{-o(1)}$。若有偶字出现，其贡献至少为 $(2/r)d^{-o(1)}$。若有异于 $d$ 的奇字出现，其贡献由 (6) 至少为 $d^{-1/4-o(1)}$。两者均不可能。因此

$$
Z_j=b_{jd}\sqrt d\qquad(1\le j\le m).
$$

第 3 节顶点求值给出 $b_{jd}i^{-\nu(d)}\in\mathbb Z[i]$，故 $b_{jd}\in\mathbb Z$。由 (4)、(5) 得 $\sum_j b_{jd}^2=1$。调整行序和符号后可令 $Z_1=\sqrt d$，其他 $Z_j=0$。

再对 (3) 与其 $\tau$ 像作差，有

$$
\sqrt d\,(Y_1+\tau Y_1)=h\sqrt d .
$$

结合 $Y_1-\tau Y_1=\sqrt d$ 得 $Y_1=y$。删去这一行，余下的行恰给 $S$ 的一个表示。反过来给任一旧表示添上 $y$ 即可。以上各步对固定的有限批旧目标同时成立，只需先固定这些目标，再将 $N$ 取得充分大。

## 6. 递推及定义次数

先取 $y_0=1$。零的表示显然只有零项。对 1 的表示，每个非零整根 $x$ 均满足 $T(x^2)\ge1$，这是对全部共轭平方用算术几何平均并利用绝对范数至少为一的结果。因此只能有一个非零项，根为 $\pm1$。

已有 $y_0,\ldots,y_{j-1}$ 时，以它们的全部子集平方和为旧目标。取 $N$ 还超过此前所有 $d_i$ 使用的素数，按第 2 节选择 $d_j=d$ 及 $y_j=y$。由第 5 节，任何含新指标的子集平方和的每个表示都必须出现这一新平方。按最大下标逐次剥离，即得所有有限子集的全长度唯一性。同时

$$
T(y_j^2)=\frac{d_j+T(h^2)}4\ge d_j/4,
$$

因为 $\tau$ 固定 $h$ 而翻转 $\sqrt{d_j}$。可在选取 $N$ 时还要求 $d_j/4>\sum_{i<j}T(y_i^2)$，所以任意两个不同有限子集的平方和按最后一个差异指标即能区分其归一化迹。

每一步的 $p$ 均未在 $P$ 或此前的 $d_i$ 中出现。考察任一非空有限组中最后加入的指标，即知这些 $d_i$ 模 $V_H$ 线性无关，故 $[F_J:\mathbb Q]=2^{2+|J|}$。记第 $j$ 步的 $h$ 为 $h_j$。对非空 $J=(I\mathbin{\triangle}I')\setminus\{0\}$，

$$
S_I-S_{I'}=B+\frac12\sum_{j\in J}\epsilon_j h_j\sqrt{d_j},
\qquad B\in H,\quad \epsilon_j\in\{\pm1\}.
$$

各 $d_j\oplus V_H$ 两两不交，且与 $V_H$ 不交。每一个这样的陪集的四个根式坐标因 (2) 的选取均非零，重叠素因子至多引入非零有理倍数。由第 2 节开头的逐项固定论证，差所生成的域包含每一个出现的根式。取同一陪集内不同根式的比可得 $H$ 的全部生成元，再由 $a=1$ 项得到各 $\sqrt{d_j}$，故这个域正是 $F_J$。当 $J$ 为空，差只可能是 $0,\pm1$。定理得证。

该构造也使各 $y_j$ 在 $\mathbb Q$ 上线性无关，因为每个新根均含此前没有的平方类。它控制的是在给定无限域内可选的见证的定义次数，未给出各个同次数子域的一致长度下界，也未给出这些见证的高度上界。
