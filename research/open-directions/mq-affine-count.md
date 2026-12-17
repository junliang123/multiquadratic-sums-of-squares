# 按局部根式系数计数与平方倍数的精确长度

2026 年 12 月 16 日。本文为项目内 AI 辅助研究稿，尚未经过外部审稿或形式化验证。

对同一批整元分别加上平移量，再将它们的平方相加。若一个短表示的各行在某个补域以外的系数已经给定，能产生该表示的平移量就落在低维仿射空间中。下文估计所有这些系数的可能数目。所得充分条件适用于局部被开方数接近的高秩码，包括许多目标共用同一批素数的情形。

## 1. 局部支撑与结论

记 $\Omega$ 为所有实二次域的合成域，$K\subseteq\Omega$ 为实多二次域，允许无限次。将正平方自由整数与其素因子集合等同，集合相加取对称差。令

$$
V=\{e:\sqrt e\in K\},\qquad
\mathcal E=\Omega(i),\qquad
B=B_J=\mathbb Q(i,\sqrt p:p\text{ 为不在 }J\text{ 中的素数}),
$$

其中 $J$ 是任一有限奇素数集。记 $\pi_J(e)$ 为 $e$ 在 $J$ 内的部分，$h_a=\prod_{p\in a}p$。在 $\mathcal E$ 中用

$$
N(u)=T(u\bar u),\qquad \|u\|=\sqrt{N(u)}
$$

度量大小，$T$ 为任一包含所用元素的有限多二次层到 $\mathbb Q$ 的迹除以层次数。对实元，$N(u)=T(u^2)$。对 $S\in\mathcal O_K$ 的平方和，$\ell_K(S)$ 为在 $\mathcal O_K$ 中表示 $S$ 所需的最少平方项数。

取整数 $n\ge2$、$H\ge1$ 和实数 $X\ge1$，设有 $x_1,\ldots,x_n\in\mathcal O_K$ 满足

$$
N(x_i)\le X,\qquad 1,x_1,\ldots,x_n\ \text{在 } B\text{ 上线性无关}.
\tag{1}
$$

规定

$$
Z=4nHX,\qquad Y=\lfloor79 Z^2\rfloor,\qquad
\mathcal A=\{\pi_J(e):e\in V,\ e\le Y\}\setminus\{0\},\qquad
R=\sum_{a\in\mathcal A}\frac1{h_a}.
\tag{2}
$$

这里 $0$ 代表空支撑，$\mathcal A$ 中各字只计一次。也可取任一覆盖该集合的非零局部字集，只要求每个字满足 $h_a\le Y$。无需假定这个集合对加法封闭。记

$$
P=ZR,\qquad b=\dim_{\mathbb F_2}\langle\mathcal A\rangle .
$$

**定理 1。** 固定 $n,H$。若沿一列数据有 $X\to\infty$ 且 $XR$ 有界，则对充分靠后的每组数据，可选普通整数 $0\le M_i\le\sqrt X$，使

$$
S=\sum_{i=1}^n(x_i+M_i)^2,\qquad
\ell_K(MS)\ge n\quad(1\le M\le H,\ M\in\mathbb Z).
\tag{3}
$$

特别地，同一目标满足 $\ell_K(L^2S)=n$，其中 $L$ 遍历所有 $1\le L\le\sqrt H$ 的整数。任取非空指标子集 $I$ 也有 $\ell_K(L^2\sum_{i\in I}(x_i+M_i)^2)=|I|$，否则补回其余各项就得到全和的更短表示。条件 $XR$ 有界还可放宽成 $XR=o(\sqrt{\log\log X})$。

**定理 2（定量形式）。** 允许 $n,H$ 随数据变化。令 $\mathcal D$ 为 $\mathcal O_K\cap B$ 中任意非空有限集合，对所有 $d\in\mathcal D$ 均有 $N(d)\le X$。定义

$$
J_0=\left\{p\in J:4Z\sum_{\substack{a\in\mathcal A\\p\in a}}1/h_a\ge1\right\},\qquad t=|J_0|.
$$

则 $\sum_{p\in J_0}\log p\le4P\log Y$。取 $C_0=136000$，只要

$$
\log|\mathcal D|>\log H+C_0P\big(1+\log n+\min(b,t)\big),
\tag{4}
$$

就能从 $\mathcal D^n$ 中选出平移量使 (3) 成立。各对数均为自然对数。

## 2. 整基、迹与局部求值

对每个奇素数取 $\xi_p=\sqrt p$ 或 $i\sqrt p$，分别对应 $p\equiv1$ 或 $3\bmod4$。写

$$
w_p=(1+\xi_p)/2,\qquad s_a=\prod_{p\in a}\xi_p .
$$

在有限层 $\mathbb Q(\zeta_8,\xi_p:p\in I)$ 中，$I$ 为有限奇素数集，一组整基是

$$
\zeta_8^j\prod_{p\in a}w_p,\qquad 0\le j\le3,\quad a\subseteq I .
\tag{5}
$$

事实上，$\mathbb Q(\xi_p)$ 的二次整基为 $1,w_p$，判别式为 $\xi_p^2$。$\zeta_8$ 的幂基判别式为 $2^8$，且 $(X+1)^4+1$ 在 2 处 Eisenstein，故幂基在 2 处也极大。这些域的次数相乘，由 $-1,2$ 和各 $\xi_p^2$ 的平方类独立性可知。对其中两块线性无交且判别式互素的域，将合成域整元按第二块的整基展开，用相对迹配对解系数，乘第二块的判别式后系数均在第一块的整数环中。交换两块再用 Bézout 等式，得到乘积整基。乘积基的判别式只含两块原有的素因子，故可逐块迭代。

在 $\mathcal E$ 中，任一 $y$ 有唯一展开

$$
y=\sum_{a\subseteq J}c_a s_a,\quad c_a\in B,\qquad
N(y)=\sum_{a\subseteq J} h_a N(c_a).
\tag{6}
$$

最后一式来自在固定补域嵌入时对 $J$ 内各素根的符号独立取平均。若 $y$ 整，则由 (5) 可将它写成 $w_p$（$p\in J$）的多仿射多项式，系数在 $\mathcal O_B$ 中。把每个 $w_p$ 代成 0 或 1，等价于把 $\xi_p$ 代成 $-1$ 或 $1$。因此对所有 $\epsilon\in\{\pm1\}^J$，

$$
b_\epsilon=\sum_a\epsilon_a c_a\in\mathcal O_B,\qquad
\epsilon_a=\prod_{p\in a}\epsilon_p .
\tag{7}
$$

此处只对多项式求值，不要求该代入为域同态。所有展开与求值均可在含 $J$ 及所用外部素根的一个有限层完成。

我们还要用到两个统一界。第一个界控制支撑。若 $y\in\mathcal O_K$，则它在正根式基上出现的每个 $\sqrt e$ 满足 $e\in V$，因为固定 $K$ 的翻号必须固定每个非零项。对该项中每个 $p\ge5$ 施加 $1-\sigma_p$，其中 $\sigma_p$ 仅翻转 $\sqrt p$。结果 $v$ 非零，且可整除以这些素数对应的 $\xi_p$ 的乘积。事实上在 (5) 中每个差分都删去不含 $w_p$ 的项，并将 $w_p$ 替换成 $\xi_p$。非零整元的 $N$ 至少为 1，由各嵌入绝对值平方的算术平均与几何平均比较可得。各次差分使范数至多加倍，故

$$
W(e)=\prod_{\substack{p\mid e\\p\ge5}}(p/4)\le N(y),\qquad
\frac{e}{W(e)^2}\le 6\prod_{p=5,7,11,13}\frac{16}{p}<79 .
\tag{8}
$$

特别地，$N(y)\le Z$ 时，(6) 中所有非零局部支撑均在 $\mathcal A$ 中。这与[素数支撑判据第 2 节](mq-coset-rank.md)的差分截断一致。(1) 与 (8) 也保证 $R>0$。

第二个界控制整元数目。存在绝对常数 $C_1$，对任意 $D\ge1$ 有

$$
\#\{u\in\mathcal O_{\mathcal E}:N(u)\le D\}\le \exp(C_1D).
\tag{9}
$$

为证明它，把 $u$ 按 (5) 写成整数系数 $n_{j,a}$，再展开为 $s_a$ 与 $\zeta_8^j$ 的乘积。$\zeta_8^j$ 在归一化厄米迹下正交归一，故

$$
N(u)=\sum_{j,a}\frac{h_a}{4^{|a|}}(n_{j,a}+\theta_{j,a})^2,\qquad
\theta_{j,a}=\sum_{d\supsetneq a}2^{|a|-|d|}n_{j,d}.
$$

把 $n_{j,a}$ 编成整数 $k_{j,a}=n_{j,a}+\operatorname{round}(\theta_{j,a})$，固定半整数的取整规则。按集合大小递减可唯一解码，且 $|k_{j,a}|\le2|n_{j,a}+\theta_{j,a}|$。扩大有限层只补零，故编码对全部有限层的并仍单射。记 $v_a=h_a/4^{|a|}$。如 (8) 所示，$h_a/v_a^2\le\prod_{p=3,5,7,11,13}(16/p)<79$。所以对所有有限奇素数子集 $a$，有 $\sum_a e^{-v_a}<\infty$，因为 $h_a$ 互异且 $v_a\ge\sqrt{h_a/79}$。于是

$$
\prod_{j,a}\left(\sum_{k\in\mathbb Z}e^{-v_a k^2}\right)<\infty .
$$

具体地，乘积的对数至多为

$$
8\sum_{k\ge1}\sum_{h\ge1}e^{-k^2\sqrt{h/79}}
\le8\sum_{k\ge1}\int_0^\infty e^{-k^2\sqrt{x/79}}\,dx
=8\cdot158\sum_{k\ge1}k^{-4}\le8\cdot158\cdot4/3 .
$$

每个编码满足 $\sum_{j,a}v_a k_{j,a}^2\le4D$，其在乘积展开中的权重至少为 $e^{-4D}$，这就证明了 (9)，可取 $C_1=1690$。若球心任意，半径为 $\sqrt D$，取球中一个整元作差便将整个计数归结到半径 $2\sqrt D$ 的原点球。

## 3. 记录一个短表示的非平凡系数

令 $r=n-1$。任何违反 (3) 的表示可补零为 $r$ 行，写成 $\sum_{\nu=1}^r y_\nu^2=MS$。由三角不等式，

$$
\sum_\nu N(y_\nu)=MT(S)\le4nHX=Z.
\tag{10}
$$

先统一删去不可能出现的素数。若某行的某个非零系数 $c_a$ 满足 $p\in a$，则存在两个仅在 $p$ 处相反的符号向量，使 (7) 的差非零。否则由符号特征的正交性，所有含 $p$ 的系数都为零。非零整差的范数至少为 1，由 (6) 与 Cauchy 不等式，

$$
1\le4Z\sum_{\substack{a\in\mathcal A\\p\in a}}1/h_a .
$$

故全部表示的各行在 $J$ 内只用 $J_0$ 中的素数。将定义 $J_0$ 的不等式乘 $\log p$ 求和，即得

$$
\sum_{p\in J_0}\log p\le4Z\sum_{a\in\mathcal A}\frac{\log h_a}{h_a}
\le4P\log Y .
\tag{11}
$$

令 $\mathcal A_0=\{a\in\mathcal A:a\subseteq J_0\}$。对一行的非平凡系数向量 $c=(c_a)_{a\in\mathcal A_0}$，置

$$
F_\epsilon(c)=b_\epsilon-b_{\boldsymbol 1}
=\sum_{a\in\mathcal A_0}(\epsilon_a-1)c_a .
$$

这些整元的全体取值唯一确定 $c$，因为对每个非零 $a$，将 $F_\epsilon(c)$ 乘 $\epsilon_a$ 后对所有符号平均就得到 $c_a$。这里至多有 $2^{\min(b,t)}$ 个不同的映射，按符号在 $\langle\mathcal A_0\rangle$ 上的限制即可编号。

取含该表示所有系数的有限层 $B'\subset B$，在 $B'\otimes_{\mathbb Q}\mathbb R$ 上用实内积 $T((u\bar v+\bar u v)/2)$，系数向量的范数平方取 $\sum_a h_aN(c_a)$。对 $d_a=\epsilon_a-1$，置 $\lambda=\sum_a d_a^2/h_a\le4R$。每一行从预测向量 $\widehat c=0$ 开始。只要有某个映射的误差

$$
e=F_\epsilon(c)-F_\epsilon(\widehat c)
$$

满足 $N(e)\ge1/4$，就记录行号、映射编号和真实整值 $F_\epsilon(c)$，再作修正

$$
\widehat c_a\ \longleftarrow\ \widehat c_a+\frac{d_a}{h_a\lambda}e .
$$

此时 $\lambda>0$。展开平方可知，与真实向量的距离平方恰好下降 $N(e)/\lambda$。由 (6)、(10) 对所有行合计有

$$
\sum_{\text{步}}N(e)\le4RZ=4P,\qquad
\#\{\text{步}\}\le16P .
\tag{12}
$$

停止时所有误差范数小于 $1/2$。不同整元间距离至少为 1，故同一记录只能对应一组真实的 $F_\epsilon(c)$ 值，进而确定各行的全部非平凡系数。全过程无需记录各行的常数项。

为估计记录数，再逐步记下正整数 $k=\lceil N(e)\rceil$。由 (12)，它们的总和不超过 $20P$，这样的有序整数列连同空列至多有 $2^{\lfloor20P\rfloor}$ 种。给定前面的记录和本步行号、映射编号、$k$ 后，真实整值在预测值的半径 $\sqrt k$ 球中，由 (9) 至多有 $\exp(4C_1 k)$ 种。每步行号与映射编号合计至多有 $n2^{\min(b,t)}$ 种。因此全部记录数至多为

$$
\exp\!\big(C_0P(1+\log n+\min(b,t))\big)
\tag{13}
$$

这里对数上界可取 $P(20\log 2+80C_1+16\log n+16\min(b,t)\log 2)$，从而 $C_0=136000$ 足够。由于用总误差估计各步代价，即使行数增长也只需一次总迹预算。

## 4. 固定记录后平移量的维数

固定倍数 $M$ 和一份记录。若它能用于两组平移量 $u,v\in\mathcal D^n$，对应的两组根逐行相差 $\delta_\nu\in B$。令 $[x]$ 表示 $x$ 在 $B$ 向量空间 $\mathcal E/B$ 中的类。记第一组根为 $y_\nu$，第二组为 $y_\nu+\delta_\nu$。相减、除以 2 并取类，得到

$$
M\sum_i(v_i-u_i)[x_i]=\sum_\nu\delta_\nu[y_\nu].
\tag{14}
$$

右侧属于由记录确定的至多 $r$ 维子空间，左侧关于平移差的线性映射由 (1) 单射。固定一组可行平移量作原点，全部可行平移量便落在维数至多 $r$ 的仿射空间内。选取若干坐标使该空间投影后仍单射，知其在 $\mathcal D^n$ 中至多含 $|\mathcal D|^r$ 个点。

将此数乘以 (13) 及 $H$，由 (4) 严格小于 $|\mathcal D|^n$。于是存在一组平移量同时满足 (3)，证明了定理 2。若 $M=L^2$，显然的表示 $\sum_i(L(x_i+M_i))^2$ 给出反向上界。

为证定理 1，取 $\mathcal D=\{0,\ldots,\lfloor\sqrt X\rfloor\}$。固定 $n,H$ 时 $\log Y=O(\log X)$。由于 $\log(t!)\le\sum_{p\in J_0}\log p$，(11) 给出

$$
t\ll (1+P)\log X/\log\log X .
$$

例如 $t\le\sqrt{\log X}$ 时此式直接成立，否则用 $\log(t!)\gg t\log t$。若 $P=o(\sqrt{\log\log X})$，则 (4) 右侧为 $o(\log X)$，左侧至少为 $\tfrac12\log X$。这证明了两种假设下的结论。

## 5. 高秩近等重局部码

现固定无限实多二次域 $K$，让有限奇素数集 $J$ 变化。记

$$
C=\pi_J(V),\qquad U=\{a\in V:a\subseteq J\},\qquad
U^+=\{a\in U:h_a\equiv1\bmod4\},\qquad m=|C|,\quad s=|U^+|.
$$

设沿一列数据 $m\to\infty$，且有固定常数 $c,\kappa\ge1$ 满足

$$
[C:U]\le\kappa,\qquad D\le h_a\le cD\quad(0\ne a\in C).
\tag{15}
$$

第二个条件约束全部局部投影，包含由带有外部素数的全局支撑得到的字。若只有 $U$ 上的界，短表示可能用到 $C\setminus U$ 的小字，以下对 $R$ 的估计便缺少依据。

**推论。** 给定任意固定 $H\ge1$，在充分靠后的每组中，对任意 $2\le n\le s-1$，可以取 $n$ 个不同的实整周期并各加一个 $\mathcal O_K\cap B$ 中的平移量，使所得平方和满足 (3)。平移量可全取自一个固定有限子域的整数环。若 $n\le\delta m$，其中 $\delta>0$ 只依赖 $H,c,\kappa$ 且足够小，则可以全取普通非负整数。特别地，$s\ge m/(2\kappa)$，对每个固定正整数 $L$，$\ell_K(L^2S)$ 在 $K$ 的整数环平方和上无界。

**实周期。** 模四签名在对称差下相乘，故 $[U:U^+]\le2$。对每个线性泛函 $g:U^+\to\mathbb F_2$，令

$$
z_g=\frac1s\sum_{a\in U^+}(-1)^{g(a)}s_a.
$$

各 $s_a$ 均为 $\pm\sqrt{h_a}\in K$，其中符号由 $a$ 内模四余三素数的个数决定。将 $\prod_{p\in J}w_p$ 从 $\mathbb Q(\xi_p:p\in J)$ 取相对迹至 $\mathbb Q(s_a:a\in U^+)$，各非码字项消失，其余项的迹因子为 $2^{|J|}/s$，得到 $z_0$。将 $g$ 延拓到全部局部支撑便得到共轭 $z_g$，所以各周期均整。由 (6) 及符号矩阵可逆，全部 $s$ 个周期在 $B$ 上线性无关，且它们的和为 1。因此任选 $n\le s-1$ 个与 1 合在一起仍线性无关。取

$$
X=cD/s,\qquad N(z_g)=\frac{1+\sum_{0\ne a\in U^+}h_a}{s^2}\le X .
$$

这里 $D$ 趋于无穷，因为 $m-1$ 个不同的正整数至多为 $cD$。由 (15)，$X\asymp D/m$，而 (2) 给出

$$
R\le(m-1)/D,\qquad P\le8c\kappa Hn,\qquad b\le\log_2 m.
\tag{16}
$$

**规模估计。** 对每个非零 $\lambda\in C^*$，用 $w_\lambda$ 表示将 $a$ 映到其 $p$ 坐标的泛函恰为 $\lambda$ 的所有 $p\in J$ 的 $\log p$ 之和。由 $\log h_a=\sum_{\lambda(a)=1}w_\lambda$ 与特征正交性，

$$
w_\lambda=-\frac2m\sum_{a\in C}(-1)^{\lambda(a)}\log h_a
=\frac{2\log D}{m}+E_\lambda,\qquad |E_\lambda|\le2\log c .
$$

若某个非零泛函没有对应素数，则全部 $w_\lambda\le4\log c$，所有非零坐标只用到 $p\le c^4$ 的素数，$m$ 将有固定上界。因此充分靠后时每个非零泛函均出现，至少用到 $m-1$ 个不同素数，其中最大的至少为 $m$。它对应的 $w_\lambda\ge\log m$，从而

$$
\log D\ge\tfrac m2(\log m-2\log c),\qquad
\log X\gg m\log m .
\tag{17}
$$

**平移量。** 由 (16)，(4) 右侧至多为 $C_2 n\log m$，这里 $C_2$ 只依赖 $H,c,\kappa$。由 (17)，充分靠后时 $\tfrac12\log X\ge m\log m/8$，故当 $n\le\delta m$ 且 $\delta<1/(8C_2)$ 时取普通整数网格即够。若要一直取到 $n=s-1$，由 (17) 知右侧至多为 $C_3\log X$，$C_3$ 同样与组及 $n$ 无关。选 $K$ 中一个次数 $d>2C_3$ 的固定有限子域 $F$，这由 $K$ 无限次可行。$F$ 由有限多个正根式生成。其固定被开方数的局部部分若非空，便至少为 $D$，故对充分靠后的组只能为空。于是此时 $F\subseteq B$。取

$$
\mathcal D=\{u\in\mathcal O_F:N(u)\le X\}.
$$

固定一组整基，把各整数坐标的绝对值限制为不超过 $c_F\sqrt X$，取充分小的固定 $c_F>0$，由三角不等式有 $|\mathcal D|\gg_F X^{d/2}$。这使 (4) 成立，推论得证。

例如，若 $J$ 上的全部投影均为 $a\mapsto(a\cdot v)_{0\ne v\in\mathbb F_2^k}$ 所给的单纯形码字，且这些字都在 $V$ 中直接出现，则 $m=2^k$，$U=C$。每个非零字含 $m/2$ 个位置。组内素数都在 $[A,(1+1/m)A]$ 时，最大与最小的非平凡被开方数之比至多为 $(1+1/m)^{m/2}\le e^{1/2}$。即便模四余数混合，仍有 $s\ge m/2$，可用上述实周期。

定理 1、2 要求小迹且相对线性无关的整元，并对可能进入短表示的局部字的倒数和作了限制。推论验证的是满足 (15) 的域族。一般无限实多二次域中，[未缩放时的无界性](mq-involution.md)已有独立论证，上述计数没有消除任意域中固定平方倍数的困难。
