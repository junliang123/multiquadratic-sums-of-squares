# 均匀行宽随机符号矩阵的整数 Gram 长度上界

2026 年 12 月 17 日。用户提供的侧对话材料第 2 至 4 节提出了候选定理 A 的均匀行宽加强版、分块整数向量表和随机二进制编码。本文为项目内 AI 辅助推导，给出一套独立的参数选择、条件化和误差估计。结果尚待外部审读及形式化验证，未作完整文献查新。[分项审查](../../audits/mq-dual-height/uniform.md) · [有限核验](../../verification/mq-dual-height/uniform.py) · [记录](../../verification/mq-dual-height/uniform.json)

## 1. 结论与范围

对有整数 Gram 表示的 $m$ 阶矩阵 $G$，记

$$
\ell_{\mathbb Z}(G)=\min\{r:\ G=B^{\mathsf T}B,\ B\in\mathbb Z^{r\times m}\}.
$$

表示矩阵允许任意整数条目和行宽。令 $L=\log m$，取自然对数。矩阵 $A$ 有 $N$ 行、$m$ 列，每行独立均匀选取 $[m]$ 中的一个 $k$ 元支撑，各非零位置独立等概率取 $1,-1$。记 $G=A^{\mathsf T}A$。

**定理。** 固定 $0<\varepsilon\le1/4$。对任意 $1\le k\le m$ 和整数 $N$ 满足

$$
N\ge C_\varepsilon\,\frac{m^2}{L^2},
\qquad C_\varepsilon=(128/\varepsilon)^2 ,
\tag{1}
$$

以概率 $1-o(1)$ 有

$$
\boxed{\quad
\ell_{\mathbb Z}(G),\ \ell_{\mathbb Z}(I_m+G)
   \ll_\varepsilon m^{3/2+\varepsilon}.
\quad}
\tag{2}
$$

概率误差对 $k,N$ 一致，即先对满足 (1) 的各参数取失败概率的上确界，再令 $m\to\infty$，所得极限为零。不设 $N$ 的上界。取 $\varepsilon=1/4$ 可用 $C_{1/4}=262144$，得到侧对话所问的 $O(m^{7/4})$。常数只为方便估计，未作优化。这里允许 $N$ 极大，长度只计行数，不计整数条目的位数。

本文还证明如下确定支撑版本。写

$$
\rho=N/m^2,\qquad \lambda=\rho k,\qquad \mu=m\lambda=Nk/m .
$$

以 $S_r$ 表示第 $r$ 行的支撑，$d_j=\#\{r:j\in S_r\}$，$c_{ij}=\#\{r:i,j\in S_r\}$。若预先固定的支撑满足

$$
 |S_r|\le k,\qquad \mu/2\le d_j\le2\mu,\qquad
 c_{ij}\le100(\rho k^2+L)\quad(i\ne j),
\tag{3}
$$

则只对符号随机化也有 (2)。这组支撑条件是充分条件。任意支撑的上界另见[任意支撑稿](gram-sign-upper.md)。对完全确定的整数表示能否压缩还须考虑符号相关性，参见[稀疏行稿](gram-sparse-obstruction.md)。

### 1.1. 均匀行宽模型为何满足 (3)

均匀支撑时 $d_j$ 是均值 $\mu$ 的二项变量，$c_{ij}$ 是均值

$$
N\frac{k(k-1)}{m(m-1)}\le \rho k^2
$$

的二项变量。对均值 $\nu$ 的二项变量 $X$ 有 $\mathbb E e^{tX}\le \exp(\nu(e^t-1))$，由独立乘开即得。用 $t=\pm\log2$ 给出 $\Pr(d_j\notin[\mu/2,2\mu])\le2e^{-\mu/10}$。用 $t=1$ 给出 $\Pr(c_{ij}>100(\rho k^2+L))\le m^{-100}$。因 $\mu\ge C_\varepsilon m/L^2$，对所有列和列对并合可得 (3) 以概率 $1-o(1)$ 成立。从此处起固定任意满足 (3) 的支撑。

## 2. 按列块构造整数表示

记 $h_{ij}=G_{ij}$，有 $h_{jj}=d_j$。取

$$
s=\lfloor\sqrt m/L^{21}\rfloor .
\tag{4}
$$

以下只论充分大的 $m$。按固定次序把列分成至多 $2m/s$ 个块，每块至多 $s$ 列。对每个无序块对各做一次编码，编号较早的块 $U$ 为来源，较晚的块 $V$ 为目标。每对用一组独立的行位置，所有行在 $U\cup V$ 外填零。目标是使这组行在 $U\times V$ 上给出全部 $h_{ij}$，在 $U\times U$ 上只产生对角项。不同来源块对同一个 $V$ 的编码可能在 $V\times V$ 上额外产生非对角项。

全部这些行叠成矩阵 $B_0$。记 $D_j=(B_0^{\mathsf T}B_0)_{jj}$，对同块的 $j\ne l$ 记 $F_{jl}=(B_0^{\mathsf T}B_0)_{jl}$。只需证明，以高概率同时有

$$
 D_j\le d_j/2,\qquad
 \sum_{\substack{l\ne j\\l\text{ 与 }j\text{ 同块}}}
       (|h_{jl}|+|F_{jl}|)=o(\mu)
 \quad\text{对每个 }j .
\tag{5}
$$

事实上，$G-B_0^{\mathsf T}B_0$ 在不同块间为零。在每块中，其第 $j$ 个对角元至少为 $d_j/2\ge\mu/4$，故由 (5) 最终至少为该行其余条目绝对值之和。若残余非对角项为 $z\ne0$，由四平方定理取 $\sum_{\nu=1}^4 b_\nu^2=|z|$，用至多四行

$$
 b_\nu(e_j+\operatorname{sgn}(z)e_l)
$$

给出它，并恰好在两个对角元处各用去 $|z|$。逐无序对处理后，剩余对角元均为非负整数，再各用至多四行单坐标平方补足。故补齐只需 $O(ms)$ 行。这个步骤精确得到 $G$，再添 $m$ 行单位矩阵即可得到 $I_m+G$。

以下按 $\lambda\le L^2$ 和 $\lambda>L^2$ 分别证明 (5) 和行数上界。两个部分不需要同时叠加。

## 3. 较小的列频数，用向量表同时编码多列

假设 $\lambda\le L^2$。由 (1)、(3)，

$$
 k\le L^4,\quad d_j\le2mL^2,\quad
 c_{ij}\le100(\lambda k+L)=O(L^6)\quad(i\ne j).
\tag{6}
$$

置

$$
 p=\lceil16/\lambda\rceil,\qquad b=16k,\qquad
 c_*=\max(1,\max_{i\ne j}c_{ij}),\qquad R=p c_* .
$$

于是 $p=O(L^2)$，$R=O(L^8)$。在每个来源块 $U$ 内将列按固定顺序分成组 $P$，每组至多 $p$ 列。末组可短。

### 3.1. 整数表和奇编码

对 $p'=|P|$ 取表

$$
\mathcal D_{p',b}=\{v\in\mathbb Z^{p'}:0<\|v\|_1\le b\}.
$$

支撑大小为 $r$ 时绝对值的正整数组合数为 $\binom br$，故

$$
|\mathcal D_{p',b}|=\sum_{r=1}^{\min(p',b)}2^r\binom{p'}r\binom br
 \le\sum_{r\ge0}\frac{(2pb)^r}{(r!)^2}\le e^{2\sqrt{2pb}}.
\tag{7}
$$

最后一步取 $\exp(\sqrt{2pb})^2$ 的级数乘积中的对角项。若 $p\ge2$，则 $p\le32/\lambda$，所以 $pb\le512/\rho$，(7) 至多为 $\exp(64/\sqrt\rho)\le m^{\varepsilon/2}$。若 $p=1$，直接用 $|\mathcal D_{1,b}|=2b\le32L^4$。下文统一用

$$
|\mathcal D_{p',b}|=O(m^{\varepsilon/2}).
\tag{8}
$$

把表的所有行顺序排列并复制 $R$ 份，记所得矩阵为 $T_P$。各坐标独立变号及坐标置换保持整张表，所以 $T_P^{\mathsf T}T_P$ 是非负整数乘单位阵。每个对角元至多 $R|\mathcal D_{p',b}|b^2$。

对目标块中的列 $j$，取 $h=(h_{ij})_{i\in P}$。有 $\|h\|_1\le pc_*=R$。构造整数列 $f_P(h)$ 使

$$
T_P^{\mathsf T} f_P(h)=h,\qquad
f_P(-h)=-f_P(h),\qquad
\|f_P(h)\|_2^2=\left\lceil\frac{\|h\|_1}{b}\right\rceil\le R.
\tag{9}
$$

令 $f_P(0)=0$。从每对 $\pm h$ 中选首个非零坐标为正的代表，将带号单位向量按坐标次序排成 $\|h\|_1$ 项，拆为每段 $b$ 项，末段可短。同一坐标的符号始终一致，各段和非零且属于表。第 $u$ 段在第 $u$ 份复制表的相应行置 1，其余位置置零。对相反的 $h$ 直接将整个编码取负。这保证了奇性，也处理了多次出现相同段的情形。

在块对 $(U,V)$ 中，对每组 $P$ 使用 $T_P$ 的各列作来源，$f_P(h)$ 作每个目标列，$U\setminus P$ 置零。**每组只需一张有 $R$ 份复制的表，全部目标列共用。** 式 (9) 给出交叉项，来源内非对角项为零。

### 3.2. 行数和对角消耗

每个目标块的来源组总数至多 $m/p+2m/s$，并且不超过 $m$。由 (8)，总行数至多

$$
 O\left(\frac{m^2}{s}R m^{\varepsilon/2}\right)
 =O\left(m^{3/2+\varepsilon/2}L^{29}\right)
 =O_\varepsilon(m^{3/2+\varepsilon}).
\tag{10}
$$

每列作为来源时只在至多 $2m/s$ 个目标块各出现于一组，故消耗至多

$$
 O\left(\frac m s Rm^{\varepsilon/2}b^2\right)
 =O\left(m^{1/2+\varepsilon/2} L^{37}\right)=o(\mu).
$$

目标列 $j$ 的消耗由 (9) 控制。由于每个含 $j$ 的原行至多还有 $k-1$ 个非零位置，

$$
\begin{aligned}
 \sum_P \|f_P(h_{P,j})\|_2^2
 &\le\frac1b\sum_{i\ne j}|h_{ij}|+m/p+2m/s\\
 &\le d_j/16+\mu/16+2m/s
 \le 3d_j/16+o(\mu).
\end{aligned}
$$

两项相加最终小于 $d_j/2$，而且不依赖于随机符号。

### 3.3. 目标列之间的额外项

固定同块不同列 $j,l$。写

$$
 F_{jl}=\sum_P
 \langle f_P(h_{P,j}),f_P(h_{P,l})\rangle .
$$

把原矩阵第 $j$ 列的符号全部反转，第一份编码取负，第二份不变，故 $\mathbb E F_{jl}=0$。这里 $P$ 只取较早的块中的列，绝不含 $j,l$。各组求和项无需独立。

单个内积绝对值至多 $R$。改变 $j,l$ 中一个非零位置的符号至多影响 $k$ 个组，变化至多 $2kR$，此类独立符号共 $d_j+d_l$ 个。较早块中的一个符号只会影响其自身所在的组，变化至多 $2R$。只有在原行还含 $j$ 或 $l$ 时才会有影响，此类符号至多 $k(d_j+d_l)$ 个。其余符号不影响 $F_{jl}$。所以所有逐符号变化界的平方和至多

$$
4R^2(k^2+k)(d_j+d_l)=O(mL^{26}).
\tag{11}
$$

为说明所用的有界差分估计，依次揭示各独立等概率符号。条件期望每一步相对前值的变化是两个互为相反数的等概率值，绝对值至多该符号变化界的一半。由 $\cosh t\le e^{t^2/2}$ 逐步取指数矩，若平方和界为 $V>0$，得到双侧尾界 $2\exp(-2t^2/V)$。$V=0$ 时结果为常数。取 $t=\sqrt m\,L^{14}$，(11) 使失败概率至多 $2\exp(-\Omega(L^2))$。并合所有同块对，得到 (5) 的第二式，因为

$$
 s\left(\sqrt m\,L^{14}+O(L^6)\right)=o(m/L^2)=o(\mu).
$$

这完成了较小列频数的情况。

## 4. 较大的列频数，用带符号的二进制舍入

假设 $\lambda>L^2$。记

$$
 \tau=\min(1,\rho),\qquad v=\rho/\tau=\max(1,\rho).
$$

于是 $\tau k=\min(k,\lambda)\ge1$，$c_{ij}\le200\rho k^2$。取 $a=2^t$ 为满足 $a^2\le\tau k s/128$ 的最大二幂。因 $s\to\infty$，对充分大的 $m$ 有

$$
 \tau ks/512<a^2\le\tau ks/128,\qquad t=O(L).
\tag{12}
$$

这里使用 $\tau$ 而非直接使用 $\rho$。当 $N$ 任意大时，整数编码的最后一个系数可以很大，但编码长度仍为 $O(L)$。

### 4.1. 编码和对角消耗

每个块对 $(U,V)$ 对每个 $i\in U$ 另用 $t+1$ 行。来源列 $i$ 在这里取

$$
 T=(2^u)_{0\le u\le t},
$$

其中各项指连续二幂。$U$ 内其他列在这些行都为零。目标列 $j\in V$ 取 $f(h_{ij})$，其定义如下。对于任意整数 $h$，从 $z_0=h$ 开始。在 $0\le b<t$ 时，若 $z_b$ 为偶数，取 $e_b=0$，否则独立等概率取 $e_b=\pm1$。置 $z_{b+1}=(z_b-e_b)/2$，最后取 $e_t=z_t$。各次编码使用相互独立且与原符号独立的辅助随机数。令 $f(h)=(e_0,\ldots,e_t)^{\mathsf T}$。递推式保证

$$
 T^{\mathsf T}f(h)=h,\qquad
 \mathbb E_{\rm aux} f(h)=(0,\ldots,0,h/a)^{\mathsf T},\qquad
 \|f(h)\|_2^2\le t+2+2h^2/a^2 .
\tag{13}
$$

事实上每个低位在已经确定先前数字后仍为零均值，而 $|z_t-h/a|\le(1+\cdots+2^{t-1})/a<1$。末位直接保留整数，不作舍入。两个独立编码在给定输入 $h,h'$ 后的平均内积为 $hh'/a^2$。

总行数为 $O(m^2 L/s)=O(m^{3/2}L^{22})$。来源各列的总消耗至多

$$
 \frac{2m}s\|T\|_2^2\le\frac{2m}s\frac43a^2\le \mu/48 .
\tag{14}
$$

对任意 $i\ne j$，$h_{ij}$ 是 $c_{ij}$ 个独立对称符号之和。用 $\cosh$ 的指数矩估计，$c_{ij}>0$ 时有 $\Pr(|h_{ij}|\ge u)\le2e^{-u^2/(2c_{ij})}$，$c_{ij}=0$ 时恒为零。对所有列对并合，以概率 $1-o(1)$ 同时有

$$
 |h_{ij}|\ll k\sqrt{\rho L}.
\tag{15}
$$

在此事件上，每个目标列的总消耗由 (12)、(13) 至多为

$$
 O\left(mL+\frac{m v k L}{s}\right)=o(\mu).
$$

这里除以 $\mu=m\rho k$ 后两项分别为 $O(L/\lambda)$ 和 $O(L/(\tau s))$，由 $\lambda>L^2$ 及 $1/\tau=O(L^2)$ 可知它们一致趋零。结合 (14) 得 (5) 第一式。

### 4.2. 先条件化，再估计额外项

以下另行估计额外项，**不在事件 (15) 上作条件化**。固定同一目标块内不同列 $j,l$，设 $I$ 为它之前所有来源坐标的集合。写

$$
 X_i=\langle f(h_{ij}),f(h_{il})\rangle,\qquad F_{jl}=\sum_{i\in I}X_i .
$$

令 $\mathcal F$ 记录原矩阵第 $j,l$ 两列的符号。给定 $\mathcal F$ 后，不同 $i$ 使用的原符号分别只来自各自的来源列，还使用彼此独立的辅助随机数，故 $X_i$ 条件独立。同一 $i$ 的 $h_{ij},h_{il}$ 通常相关。先用 (13) 对两份辅助随机数取期望，再对第 $i$ 列符号取期望，得到

$$
 \mathbb E[X_i\mid\mathcal F]
 =\frac1{a^2}\sum_{r:i,j,l\in S_r} A_{rj}A_{rl}.
\tag{16}
$$

跨不同行的项因来源符号独立而消失。同一行的来源符号平方为一。

置 $n_r=|I\cap S_r|$。由 (16)，

$$
 \mathbb E[F_{jl}\mid\mathcal F]
 =\sum_{r:j,l\in S_r} \frac{n_r}{a^2} A_{rj}A_{rl}.
$$

把这个条件均值看作两列原符号的函数，右侧各行的符号积相互独立且等概率取正负号。由 $n_r\le k$、(12) 和 $c_{jl}\le200\rho k^2$，再次用 $\cosh$ 估计，并合全部列对，以概率 $1-o(1)$ 有

$$
 |\mathbb E[F_{jl}\mid\mathcal F]|
 \ll \frac{k\sqrt{\rho L}}{\tau s}.
\tag{17}
$$

这里必须估计条件均值。若省略这一步，来源列的条件独立性本身还不足以得到目标估计。

### 4.3. 条件波动的标量估计

令 $K_0=L+v k/s$。下面证明存在绝对常数 $C_0$，对所有 $i\in I$、整数 $h\ge2$ 和每个固定的 $\mathcal F$ 取值均有

$$
 \mathbb E\left[|X_i-\mathbb E(X_i\mid\mathcal F)|^h\mid\mathcal F\right]
 \le h!(C_0K_0)^h .
\tag{18}
$$

给定 $\mathcal F$，单独的 $h_{ij}$ 仍是 $c_{ij}$ 个独立等概率符号之和，$h_{il}$ 同理。对 $Z=h_{ij}$，由尾界积分

$$
 \mathbb E[|Z|^{2h}\mid\mathcal F]
 \le 2\,(h!)\,(2c_{ij})^h .
$$

由 (13) 和内积不等式，

$$
 |X_i|\le t+2+(h_{ij}^2+h_{il}^2)/a^2 .
$$

用 $(x+y+z)^h\le3^{h-1}(x^h+y^h+z^h)$ 对非负项分别处理，注意 $c_{ij}/a^2,c_{il}/a^2\ll vk/s$。最后以 Jensen 不等式作中心化，至多增加因子 $2^h$，得到 (18)。此证法允许 $N$ 任意大，无需截断依赖 $N$ 的最坏值。

为写明所需的集中结论，令 $K_1=C_0K_0$，$Y_i=X_i-\mathbb E(X_i\mid\mathcal F)$。对 $|\theta|K_1\le1/2$，幂级数绝对可积，由 (18) 消掉一次项后有

$$
 \mathbb E[e^{\theta Y_i}\mid\mathcal F]
 \le1+\sum_{h\ge2}(|\theta|K_1)^h
 \le \exp(2\theta^2 K_1^2).
$$

乘开至多 $m$ 个条件独立的因子，取 $\theta=\sqrt L/(\sqrt m K_1)$ 及其相反数，得到

$$
 \Pr\left(\left|\sum_{i\in I}Y_i\right|>
              30K_1\sqrt{mL}\ \middle|\ \mathcal F\right)\le2e^{-28L}
$$

对充分大的 $m$ 一致成立。去掉条件再并合所有同块列对，结合 (17) 得

$$
 |F_{jl}|\ll \sqrt{mL}\left(L+\frac{vk}{s}\right)
              +\frac{k\sqrt{\rho L}}{\tau s}
\tag{19}
$$

以概率 $1-o(1)$ 同时成立。合并事件时只使用并合界，没有假设 (15)、(17)、(19) 之间相互独立。

### 4.4. 补齐与去掉辅助随机性

由 (15)、(19)，

$$
\begin{aligned}
\frac{s(|h_{jl}|+|F_{jl}|)}{\mu}
 &\ll \frac{s\sqrt L}{m\sqrt\rho}
       +\frac{s L^{3/2}}{\sqrt m\,\lambda}
       +\frac{\sqrt L}{\tau\sqrt m}
       +\frac{\sqrt L}{\tau m\sqrt\rho}\\
 &=o(1).
\end{aligned}
$$

最后一行使用 (1)、(4)、$\lambda>L^2$。由于每块至多 $s$ 列，(5) 第二式成立。按第 2 节补齐即可。上述成功概率是在原符号和辅助随机数的联合空间上得到的。若一个原矩阵根本没有所称长度的整数表示，则对它的所有辅助随机数构造都必失败，所以这类原矩阵的概率至多为联合失败概率。由此 (2) 在只抽取 $A$ 的原始概率空间上成立。$\square$

## 5. 现有下界和这里的上界

若保留 (7) 中的指数而不代入 (8)，则表的大小至多为 $O(L^4\exp(64/\sqrt\rho))$，其中 $L^4$ 兼顾 $p=1$。用 $\varepsilon=1/4$ 的假设确保所有对角估计，(10) 及第 4 节合给两种长度的上界

$$
 O\big(m^{3/2} L^{33}\exp(64/\sqrt\rho)\big).
$$

因此只要 $NL^2/m^2\to\infty$，无论 $k$ 怎样变化，两种长度以概率 $1-o(1)$ 均至多为 $m^{3/2+o(1)}$。

[固定行宽下界稿](mq-near-quadratic.md)使用 $k=64\lceil2\log m\rceil$、$N=\lfloor2^{-24}m^2/k^2\rfloor$，因此 $NL^2/m^2\to2^{-38}$。这里取 $\varepsilon=1/4$ 时要求 $NL^2/m^2\ge2^{18}$。两组参数不相交。[全行数唯一表示稿](mq-exact-length.md)还使用不同的随机行宽分布和更小的行数系数。本定理的证明独立于这两份下界稿。

本定理给出均匀支撑模型中一段参数范围的压缩。它没有定位新旧常数之间是否存在突变，也没有证明 $g_{\mathbb Z}(m)$ 的一般上界。因构造的竞争表示使用普通整数，任何包含 $\mathbb Z$ 的全实代数整数环也允许该表示，但不能从这个事实反推出一般整数矩阵的短表示。矩阵长度的结论也不直接给出某个多二次域中标量平方和的长度上界。

## 6. 有限核验范围

[脚本](../../verification/mq-dual-height/uniform.py)用整数运算检查 16 张向量表和 11,200 次表编码，并在 $0\le t\le4$、$-8\le h,h'\le8$ 上枚举 98,549 对独立二进制编码。对 $h=h'=1$、$a=2$，两份编码独立时平均内积为 $1/4$，共用舍入符号则为 $3/2$。这说明 (13) 之后的内积公式需要独立的辅助随机性。

另有四行的给定支撑，穷举 64 种目标符号与每种条件下 32 种来源符号，直接检查 (16) 及两个来源项的条件混合矩。最后对同一份八列矩阵用两套手定的小参数分别构造 $G$ 和 $I_m+G$，包括跨块项、同块非对角残差及最终对角元。输入特意加了单坐标行以保证有足够的对角元。这些小例核对代数步骤，未检验渐近概率、最小长度或所给常数是否最优。
