# 全实有限次扩张中固定倍数的平方长度

2026 年 12 月 16 日。本文是[多二次域中固定倍数的证明](mq-scaled-unbounded.md)的相对次数推广。论证允许上层不正规，也不要求下层的翻号能够延拓为上层的自同构。本文为项目内 AI 辅助研究稿，尚未经过外部审稿或形式化验证。

## 1. 结论

设 $E$ 为全实代数域，$K\subseteq E$ 为实多二次域，$[E:K]=s<\infty$。两域对 $\mathbb Q$ 的次数均可无限。写

$$
V=\{d:\ d\text{ 是正平方自由整数且 }\sqrt d\in K\},\qquad
b=\dim_{\mathbb F_2}V .
$$

平方类的加法为素因子集合的对称差，空集对应 1。记 $\ell_E$ 为在 $\mathcal O_E$ 中表示一个整平方和所需的最少平方项数。

**定理。** 若正整数 $M,r$ 满足

$$
\ell_E(MS)\le r \qquad
\left(S\in\sum\mathcal O_E^2\right),
\tag{1}
$$

则有绝对常数 $C$ 使

$$
\boxed{\quad b\le C\big((rs)^2+r\log M\big).\quad}
\tag{2}
$$

特别地，$[K:\mathbb Q]=\infty$ 时，对任一固定正整数 $M$，这些长度无界。若 $K$ 为数域，取 $M=1$ 得 $P(\mathcal O_E)\gg s^{-1}\sqrt{\log[K:\mathbb Q]}$。即使对一般 $M$，每个 $MS$ 也都是整平方和。假设 (1) 中 $S$ 遍历上层的全部整平方和。以下极化需要这一范围。后半段构造的目标可以在 $K$ 中取。

所有对数均为自然对数。除显式标注依赖关系外，隐常数和各处的 $C$ 均为绝对常数，数值可随处改变。

## 2. 迹球与极化

对全实代数域 $F$，记 $T_F$ 为归一化绝对迹，$T_{1,F}(x)$ 为所有实像绝对值的平均，令

$$
\mathcal B_F(t)=\{x\in\mathcal O_F:T_F(x^2)\le e^t\},\qquad
f_F(t)=\log|\mathcal B_F(t)| .
$$

这些平均可在任一包含相关元素的有限数域中计算。下文 $\operatorname{Tr}$ 表示未归一化的相对迹 $\operatorname{Tr}_{E/K}$。特别地，

$$
T_K(\operatorname{Tr}x)=sT_E(x),\qquad
T_{1,K}(\operatorname{Tr}(xy))
\le s\sqrt{T_E(x^2)T_E(y^2)} .
\tag{3}
$$

确实，取 $E/K$ 的一个本原元，选取 $K$ 中的一个数域包含其极小多项式系数和所用元素在幂基下的坐标。该多项式在此数域上仍不可约，有限层的相对迹与这里的一致。(3) 遂由取平均及 Cauchy 不等式得到。

先说明有

$$
f_K(t)\ll e^{2t/3},\qquad f_E(t)\ll_{E,K} e^{2t/3}\qquad(t\ge0).
\tag{4}
$$

由[整基与迹球计数，第 2 节](mq-affine-count.md)，$\mathcal B_K(t)$ 中的元素可单射编码为有限支撑的整数列 $k_{j,a}$，其中 $0\le j\le3$，$a$ 遍历奇素数的有限子集，$h_a=\prod_{p\in a}p$，且

$$
\sum_{j,a}\sqrt{h_a/79}\ k_{j,a}^2\le4e^t .
$$

对 $\beta>0$，按左边的负 $\beta$ 倍取指数并对全部整数列求和，利用 $h_a$ 互异，得到

$$
f_K(t)\le 4\beta e^t+
8\sum_{k\ge1}\int_0^\infty e^{-\beta k^2\sqrt{x/79}}\,dx
=4\beta e^t+1264\beta^{-2}\sum_{k\ge1}k^{-4}.
$$

取 $\beta=e^{-t/3}$。再取由整元组成的固定 $K$ 基 $v_1,\ldots,v_s$ 张成 $E$。映射 $y\mapsto(\operatorname{Tr}(v_i y))_i$ 单射，整元映到整元。设所有 $v_i$ 的各实像绝对值都不超过 $D\ge1$，逐嵌入用 Cauchy 不等式有 $T_K((\operatorname{Tr}(v_i y))^2)\le s^2 D^2T_E(y^2)$。这证明了 (4)。此处 $D$ 只用于首次得到增长指数。

置 $n=16r$，$a=1-1/(2n)$，$t_0=10n\log(10nM)$。在 (1) 下有统一估计

$$
f_E(t)\le2 f_E(at)\qquad (t\ge t_0).
\tag{5}
$$

为说明阈值的统一性，重述两次极化。暂以任意整数 $l\ge2$ 代替 $n$，写 $\alpha=1-1/(2l)$，$X=e^t$，$t\ge10l\log(10lM)$。若 $f_E(t)>2f_E(\alpha t)$，在 $\mathcal B_E(t)$ 中按距离 $\sqrt{T_E((u-v)^2)}$ 贪心取两两距离大于 $X^{\alpha/2}$ 的极大集合 $U$。每点排除的元素数至多为 $|\mathcal B_E(\alpha t)|$，所以 $\log|U|\ge f_E(t)/2$。

取 $B=\lceil4X^{1/(4l)}\rceil$。则 $B^{2(l-1)}\le X$。映射 $(u_i)_{i=0}^{l-1}\mapsto\sum_i B^iu_i$ 在 $U^l$ 上单射。若最大差异指标为 $j$，其项范数超过 $B^j X^{\alpha/2}$，低指标项合计至多 $2\sqrt X(B^j-1)/(B-1)$，严格较小。由此，两目标

$$
M\sum_i(B^i+u_i)^2,\qquad M\sum_i(B^i-u_i)^2
$$

共同确定该元组。各目标归一化迹至多为 $4MlX$。由 (1) 各可用至多 $r$ 行表示，因此

$$
f_E(t+\log(4Ml))\ge \frac{l}{4r} f_E(t).
\tag{6}
$$

若 $l/(4r)>2$，上述失败条件在 $t+\log(4Ml)$ 继续成立，因为 $\alpha(t+\log(4Ml))\le t$。第一次选 $l$ 充分大，使 $l/(4r)>(4Ml)^{2/3}$ 且大于 2。沿等差数列迭代 (6) 将违背 (4)，所以这一 $l$ 的倍增估计成立。沿 $t,\alpha t,\alpha^2t,\ldots$ 迭代到固定阈值以下，得 $f_E(t)$ 至多按 $t$ 的某个幂增长。第二次取 $l=n$，(6) 的因子为 4，同样的等差数列迭代违背刚得到的多项式增长。这证明了 (5)，其阈值已经与 (4) 的域依赖常数无关。

## 3. 用下层平方类控制上层迹球

写

$$
N(t)=\#\{d\in V:\log d\le t\},\qquad
H_t=\langle d\in V:\log d\le t\rangle,\qquad
h(t)=\dim_{\mathbb F_2}H_t .
$$

先给出下层整元的一阶均值截断。将 $z\in\mathcal O_K$ 写成 $\sum_d c_d\sqrt d$，其中 $c_d\in\mathbb Q$。若 $T_{1,K}(z)\le D$，则每个非零项都满足

$$
|c_d|\sqrt d\le D,\qquad d\le79D^4 .
\tag{7}
$$

第一式由带符号平均得到。对 $d$ 中每个 $p\ge5$ 施加只翻转 $\sqrt p$ 的一次差分，在包含这些根式的有限多二次层上计算。按[整基证明中的式 (8)](mq-affine-count.md)，所得非零整元可整除以这些 $\sqrt p$ 的乘积。商的各像绝对值平均至少为 1，而各次差分使原一阶均值至多加倍。因此 $W(d)=\prod_{p\ge5,\ p\mid d}(p/4)\le D^2$。由 $d\le79W(d)^2$ 得 (7)。

若支撑数为 $m\ge1$，则 $2^{\lceil\log_2 m\rceil}c_d\in\mathbb Z$。为此，把奇素数部分相同的项合并，按[局部求值式 (7)](mq-affine-count.md)在所有出现的奇素数上求值。得到取整值的符号多项式，系数在 $\mathbb Q(\zeta_8)$。固定目标字，随机独立均匀选 $\lceil\log_2 m\rceil$ 个翻号，每个其他字与目标字在全部所选翻号下的符号相同的概率至多为 $1/m$。由并集界能同时分离目标与所有其他字。对所选翻号的所有子集乘积作带目标符号的求和，便得到目标系数的 $2^{\lceil\log_2 m\rceil}$ 倍为整元。除去单位相位后此系数为 $c_{h_a}+\sqrt2c_{2h_a}$，未出现的项取零。$\mathbb Q(\sqrt2)$ 的整基 $1,\sqrt2$ 给出结论。因此当全部支撑满足 $\log d\le u$，可统一取分母 $2^{\lceil\log_2 N(u)\rceil}\le 2N(u)$。

令 $t_*=100(n\log(10nM)+\log(2s))$。对 $t\ge t_*$ 有

$$
f_E(4t)\ge\tfrac12 t N(t),\qquad f_E(t/5)\le 3stN(t).
\tag{8}
$$

第一式用全部 $d\le e^t$ 的根式取 $[0,e^{t/2}]$ 中的整数系数，利用正交性和 $N(t)\le e^t$。第二式在 $\mathcal B_E(t/5)$ 内选一组 $K$ 线性无关的元素 $w_i$ 张成该球。由全实性，迹配对在其张成空间上正定，故 $y\mapsto(\operatorname{Tr}(w_i y))_i$ 在球上单射。每坐标是 $K$ 中一阶均值至多 $s e^{t/5}$ 的整元，由 (7) 及 $\log(79s^4)\le t/5$，支撑均有 $\log d\le t$。各有理系数的绝对值至多为 $s e^{t/5}$，统一分母至多为 $2N(t)$，故每个系数有至多 $1+4N(t)s e^{t/5}\le e^{3t}$ 种选择。坐标数至多 $s$，得到第二式。这里重新在球中选基使估计不再依赖固定扩张的基高。

对 $u\ge1$，沿 (5) 从 $4ut$ 迭代至 $t/5$ 以下，至多用 $\lceil2n\log(20u)\rceil$ 步，最后一次应用时的参数仍大于 $t/5\ge t_0$。(8) 遂给出

$$
N(ut)\le 12s(20u)^{2n}N(t)\le s(40u)^{2n}N(t)\qquad(t\ge t_*).
\tag{9}
$$

从 $t_*$ 起用 $N(t_*)\le e^{t_*}$ 得 $\log N(t)\ll t_*+n\log t$。若 $h=h(t)>0$，由至多 $h$ 个生成元相乘有 $2^h\le N(ht)$，所以

$$
h(t)\ll t_*+n\log t .
\tag{10}
$$

确实，代入先得到右侧另有 $O(n\log h)$，用 $\log h\le\log(Cn)+h/(Cn)$，取足够大的绝对常数 $C$ 并用 $t_*\ge n\log n$ 即可吸收。同理，对 $\Delta=h(ut)-h(t)$，取 $\Delta$ 个满足 $\log d\le ut$ 且模 $H_t$ 独立的字。它们的所有子集和分别平移满足 $\log d\le t$ 的字，得到互不相交的集合。于是 $2^\Delta N(t)\le N((1+u\Delta)t)$。由 (9) 得 $\Delta\log2\le\log s+2n\log(40(1+u\Delta))$，同样吸收 $\log(1+\Delta)$ 项后得到

$$
h(ut)-h(t)\ll\log(2s)+n\log(2nu).
\tag{11}
$$

## 4. 选取连续方向和一个低迹基

按 $\log d$ 递增扫描 $V$，每遇到不在已有张成空间中的字就保留，记为 $d_i$，置 $t_i=\log d_i$。这些数严格递增，且 $h(t_i)=i$。对每个 $i$ 取 $K$ 的翻号 $\tau_i$，使它翻转 $\sqrt{d_i}$，固定全部较早的基根式。这可在整组平方类基上指定符号。特别地，任何被它移动的 $\sqrt d$ 都有 $d\ge d_i$。

取

$$
q=rs+1,\qquad \epsilon=e^{-A ns},\qquad
T=e^{Bns}(1+t_*)^2 ,
$$

其中 $A,B$ 为充分大的绝对常数，先选 $A$，再选 $B$，令 $T\ge4t_*$。反设 $b>C'((ns)^2+n\log M)$，其中 $C'$ 是在 $A,B$ 选定后按下述需要固定的绝对常数。取一个长度 $b'>C'((ns)^2+n\log M)$ 的有限基前段。我们将选出连续 $q$ 项，首末对数权重记为 $t',t''$，满足

$$
t'>T,\qquad N(t'')\le e^{4q}N(t'),\qquad
\operatorname{span}_K\mathcal B_E(\epsilon t')
=\operatorname{span}_K\mathcal B_E(2t'').
\tag{12}
$$

事实上，$\operatorname{span}_K\mathcal B_E(v)$ 的维数单调，上升的取值点至多 $s$ 个。迹球有限保证每次增长都发生在某个非零整元的对数平方迹处。对每个增长点 $v$，排除 $t_i\in[v/2,v/\epsilon]$ 的基字。在 (11) 中取起点 $\max(T,v/2)$ 及比例至多 $2/\epsilon$，再计一个可能的端点，可知这在 $T$ 以上排除的字数至多为

$$
O\big(\log(2s)+n\log(4n/\epsilon)\big)=O(n^2s).
$$

要求连续段避开此区间，需一并排除跨过它的起点。因为该区间内的基字连续，所损起点数至多为区间内字数再加 $2q$，即使区间内无基字也成立。因此全部增长点合计损失 $O(n^2s^2)$ 个起点。另由 (10) 及 $n\log(1+t_*)\ll n\log(2n)+t_*$，

$$
h(T)\ll t_*+n^2s+n\log(1+t_*)\ll n^2s+n\log M .
$$

故 $C'$ 充分大时，至少有 $b'/2$ 个合法起点，已满足 (12) 的第一、三项。

最后，对所有起点的对数增长求和，

$$
\sum_{i=1}^{b'-q+1}
(\log N(t_{i+q-1})-\log N(t_i))
\le (q-1)\log N(t_{b'})\le(q-1)b'\log2 .
$$

末式用到对数权重不超过 $t_{b'}$ 的所有字均在前 $b'$ 个字的张成空间中。所有增量非负，所以有一个合法起点也满足 (12) 的第二项。

以下将所选的 $q$ 个字依次重编号为 $d_1,\ldots,d_q$，相应翻号仍记为 $\tau_j$，对数权重为 $t_1=t',\ldots,t_q=t''$。在 $\mathcal B_E(\epsilon t')$ 内取一组 $K$ 基 $w_1,\ldots,w_l$ 张成 (12) 中的公共空间 $W$，其中 $1\le l\le s$。令

$$
G=(\operatorname{Tr}(w_iw_j))_{i,j},\quad
\psi(y)=(\operatorname{Tr}(w_i y))_{i=1}^l,\quad
Q_0(x)=s^{-1}x^{\mathsf T}G^{-1}x .
$$

$G$ 在每个实嵌入下正定，在 $W$ 上有 $Q_0(\psi(y))=s^{-1}\operatorname{Tr}(y^2)$。由 (3)、(7)，$G$ 各项的根式支撑满足 $d\le79s^4 e^{4\epsilon t'}<e^{t'}$。所以全部 $\tau_j$ 都固定 $G$ 和 $Q_0$ 的系数。用 $r$ 个 $Q_0$ 作正交直和得到 $K^{rl}$ 上的型 $Q$，其双线性配对记为 $\langle\, ,\,\rangle$。取 $\Psi=\psi^{\oplus r}$。我们只在这一个 $K$ 向量空间上使用翻号。

## 5. 平移网格和反投影的个数

取网格

$$
\mathcal D=\left\{\sum_{d\in V,\ \log d\le t'/4} a_d\sqrt d:
                 a_d\in\mathbb Z,\ 0\le a_d\le e^{t'/8}\right\}.
$$

它被所有 $\tau_j$ 逐点固定。由 (9)、(10) 前的对数估计及 $t'>T$，

$$
\max_{\sigma,\ k\in\mathcal D}|\sigma k|
\le N(t'/4)e^{t'/4}\le e^{t'/3},\qquad
\log|\mathcal D|\ge(t'/8)N(t'/4)\ge \frac{t'N(t')}{8s\,160^{2n}} .
\tag{13}
$$

这里 $t'/4\ge t_*$，且 $\log N(t'/4)\ll t_*+n\log t'$，故增大 $B$ 可使 $\log N(t'/4)\le t'/12$。令 $S_0=0$，对 $1\le j\le q$ 定义

$$
z_j(k)=\lfloor\sqrt{d_j}\rfloor+k+\sqrt{d_j},\qquad
S_j(k_1,\ldots,k_j)=\sum_{i=1}^j z_i(k_i)^2 .
$$

各实像满足 $0\le S_j\le9q e^{t_j}$，若 $\sqrt{d_j}$ 取负，则 $|z_j(k_j)|\le1+e^{t'/3}$。由 (1)，对每个 $\mathcal D^q$ 中的元组任选 $r$ 行整表示 $Y$，使 $\sum_\nu Y_\nu^2=MS_q$。每行的平方迹至多为 $9qM e^{t''}\le e^{2t''}$，所以 $Y\in W^r$，而 $X=\Psi(Y)$ 满足 $Q(X)=MS_q$。

对每一层 $j$ 考虑所有满足

$$
y\in\mathcal O_E^r,\qquad
\sum_\nu T_E(y_\nu^2)\le 60qM e^{t_j}
\tag{14}
$$

的向量。记 $J$ 为各层可能的 $(1-\tau_j)\Psi(y)/2$ 的数目上界。由 (3)，$\Psi(y)$ 的每个坐标是一阶均值至多 $D_j=s\sqrt{60qM}\,e^{(t_j+\epsilon t')/2}$ 的下层整元。由 (7)，支撑满足

$$
d\le79D_j^4\le e^{3t_j}.
$$

这里 $\log(79s^4(60qM)^2)\ll t_*$，增大 $A,B$ 可使 $2\epsilon\le1/2$ 且前一对数不超过 $t'/2$。反投影只保留 $d\ge e^{t_j}$ 的项，故其有理系数有统一分母至多 $2N(3t_j)$，绝对值至多 $s\sqrt{60qM}\,e^{\epsilon t'/2}$。一共有 $rl\le rs$ 个坐标，逐坐标计数可取

$$
\log J\le C rs N(3t'')
\big(1+\log(sqM)+\epsilon t'+\log N(3t'')\big).
\tag{15}
$$

如需整数上界，可将右侧的指数向上取整并略增 $C$。由 (9)、(12)，

$$
N(3t'')\le s\,120^{2n}e^{4q}N(t'),\qquad
\log N(3t'')\ll ns+t_*+n\log t'.
$$

因而不必对相邻对数权重的比值设上界。由 (13)、(15)，将 $s$、$n$ 的固定次幂并入指数，得到

$$
\frac{q\log J}{\log|\mathcal D|}
\le e^{Cns}\left(\epsilon+\frac{ns+t_*+n\log t'}{t'}\right)<1 .
\tag{16}
$$

第一个不等式的常数只来自 (9)、(12) 的数目界及网格和坐标计数，与 $A,B$ 无关。先取 $A$ 使第一项的贡献小于 $1/3$，再取 $B$ 使其余贡献小于 $1/3$。确实，$t'\ge e^{Bns}(1+t_*)^2$，而 $\log t'\le\sqrt{t'}$。这与第 4 节的选择次序相容。

## 6. 在下层的迹型中逐次降维

从 $j=q$ 开始，初始点为上述 $X\in K^{rl}$。各层都跟踪存活点两两之差张成的 $K$ 向量空间。第 $j$ 层的点用互不相同的 $\mathcal D^j$ 中的元组作指标，即使向量重合也分别计数。保留下列性质。

* 每条差向量仍是两个初始点之差，因而形如 $\Psi(y)$，其中 $y\in W^r\cap\mathcal O_E^r$。
* 有共用的 $R_j\in K$，使 $Q(X)=MS_j+R_j$，所有实像均满足 $R_j\le(q-j)M(1+e^{t'/3})^2$。初始取 $R_q=0$。
* 存活点数至少为 $|\mathcal D|^j/J^{q-j}$。

由第二条，逐嵌入有 $Q(X)\le 13qM e^{t_j}$。因 $Q(X-X')\le2Q(X)+2Q(X')$，第一条中的整差 $y$ 满足 (14)，这里用到 $T_K(Q(\Psi(y)))=\sum_\nu T_E(y_\nu^2)$。任选基点，按点与基点之差的反投影分组，至多有 $J$ 组。由 (16)，最大组的点数至少为 $|\mathcal D|^j/J^{q-j+1}>|\mathcal D|^{j-1}$，故其中末坐标 $k_j$ 有至少两个取值。

该组内向量 $V_j=(X-\tau_j X)/(2\sqrt{d_j})$ 公共，任两点的差 $U=X-X'$ 被 $\tau_j$ 固定。对两点的型值之差作用 $1-\tau_j$，公共的 $R_j$ 先已消去。因 $\tau_j$ 固定配对系数及较早的根式，得到

$$
4\sqrt{d_j}\langle V_j,U\rangle
=4M\sqrt{d_j}(k_j-k'_j).
$$

因此该线性泛函在原差空间上非零。保留该组中出现最多的一个末坐标值，删去这个坐标。点数仍满足下一层的下界，保留点的差空间 $D$ 落在该泛函的核内，维数至少下降一。

将保留点正交投影到 $D$，记投影为 $\Pi$。所有差向量不变，所有点的正交余量相同。因 $D$ 有逐个被 $\tau_j$ 固定的差向量基，$\Pi$ 与 $\tau_j$ 交换。又 $V_j$ 与 $D$ 正交，所以 $\tau_j\Pi X=\Pi X$。投影后的型值为 $MS_{j-1}+R_{j-1}$，其中

$$
R_{j-1}=R_j+M z_j(k_j)^2-Q(X-\Pi X)
$$

与保留点无关。由于 $S_{j-1}$ 也被 $\tau_j$ 固定，$R_{j-1}$ 被它固定。对每个实嵌入，可在它与其复合 $\tau_j$ 的两个嵌入中选取 $\sqrt{d_j}$ 为负的一个来估计该值。用 $Q(X-\Pi X)\ge0$ 即得所需上界。这一步不要求投影后的点本身为整元。

这样可降维 $q=rs+1$ 次，而初始维数 $rl\le rs$，矛盾。第 4 节中的长基前段不能存在，代入 $n=16r$ 就得到 (2)。

相对次数 $s$ 的影响已在 (2) 中显式给出。若只假定下层目标在上层有短表示，第 2 节对上层迹球的极化尚缺依据。
