# 无限实多二次域整数环中的平方长度

设 $K$ 是无限多个实二次域的合成域或其无限子域。对整数环 $\mathcal O_K$ 中可表示为平方和的元素 $S$，记 $\ell_K(S)$ 为表示它所需的最少平方项数。Daans、Gajović、Man 和 Yatsyna 提出，每个这样的 $K$ 是否都有 $\sup_S\ell_K(S)=\infty$？本方向研究素数 2 的分歧如何影响这个问题。[原论文，第 4 节](https://doi.org/10.1007/s13163-026-00562-y)

## 2026 年 12 月 17 日 · 一座塔的所有无限子域

任意预给正整数序列 $t_i$，每层选 $t_i$ 枚大小接近的素数，积为 $b_i$。可以使 $K=\mathbb Q(\sqrt{b_i}:i\ge1)$ 的所有无限子域都有无穷多个可选的 $D=2^d\ge2$ 次域，其中 $3D/2$ 个非零整元的平方在任意子集求和后，即使允许在最大实多二次域内表示，仍有唯一性和精确长度。充分大的次数结合独立矩阵输入另有 $\gg D^2/\log^2D$ 项。若 $t_i\to\infty$，则整座塔中所有 $\sqrt w\in K$ 的正平方自由数 $w\to\infty$ 均满足最大素因子 $J(w)=w^{o(1)}$。

先只对新素根翻号，再把同一个旧恢复点用于两份整列。新旧位置满足一个同余和一个间隔条件时，拼接不降低输入界，因而可同时处理所有有限子积。另给出过小间隔的反例及判别式估计。结论针对所构造的塔，任给无限域的同阶选域问题仍开放。

[英文 PDF](papers/mq-hereditary/mq-hereditary.pdf) · [LaTeX](papers/mq-hereditary/main.tex) · [中文证明](research/open-directions/mq-hereditary.md) · [拼接与反例](audits/mq-hereditary/glue.md) · [相对密度](audits/mq-hereditary/relative.md) · [子域与高度](audits/mq-hereditary/subfields.md) · [复核与四套计算](audits/mq-hereditary/review.md)。项目内 AI 辅助推导与有限复算，待外部同行评审和形式化验证。

## 2026 年 12 月 17 日 · 一般根式的相对密度与有限指数子域

固定 $t\ge2$ 和 $a>0$，考察所有 $w\le x$、模四余一且恰有 $t$ 个素因子的平方自由数。对输入界 $Q=\max(2,\lfloor(\log w)^a\rfloor)$，在充分大的对数幂窗口中找不到连续 $Q$ 个统一可用平移的比例为 $\asymp\log\log\log x/\log\log x$。其中最小素因子至多 $Q$ 的直接障碍占比趋于一。这里统计的是两列恢复性质的失败。

在同一固定倍数区间内，可将几乎全部模四余一的素数分成合格组，组内最大与最小素因子的比值趋于一，组长允许缓慢增长。另可构造一座无限塔，在它的任意有限指数子域中，对每个二幂次数 $D\ge2$ 保持 $3D/2$ 行的所有子集在最大实多二次域内都有唯一平方表示。结合原有全实矩阵定理，对充分大的二幂次数另有 $\gg D^2/\log^2D$ 行。未证明任意预先给定的无限实多二次域都有同阶选域性质。

[英文 PDF](papers/mq-density-blocks/mq-density-blocks.pdf) · [LaTeX](papers/mq-density-blocks/main.tex) · [中文证明](research/open-directions/mq-density-blocks.md) · [局部方程](audits/mq-density-blocks/lattice.md) · [几何计数](audits/mq-density-blocks/count.md) · [素数计数](audits/mq-density-blocks/primes.md) · [复核与五套计算](audits/mq-density-blocks/review.md)。项目内 AI 辅助推导与有限核验，待外审和形式化验证。

## 2026 年 12 月 17 日 · 有限例外因数表与选域的判别式

对奇平方自由数 $w=m^2+C\le W$，固定正整数 $4\mid C$ 和素因子数上限。给定输入界 $Q\ge2$，可预列至多 $Q^s(1+\log W)$ 个禁用因数。若 $m\ge Q^{3s}$ 且 $w$ 避开表项，则 $[0,Q^s]$ 中有连续 $Q$ 个可用偏移。这里 $s$ 只依赖固定参数，未给出实用数值。

由十二个二次因子的恒等式及初等筛，对任意固定 $\varepsilon>0$，可构造两两互素的无穷族，最大素因子满足 $J(w)\ll w^{23/288+\varepsilon}$。每个二幂 $D\ge2$ 都能用指定的整块根式选到无穷多个 $D$ 次域，实现至 $3D/2$ 的全部长度和最大实多二次域中的表示唯一性。结合原有矩阵输入，对充分大的二幂次数另有 $\gg D^2/\log^2 D$ 下界。两种行数都能至少选到一个域，使对数判别式和见证的最大绝对共轭的对数有关于 $D$ 的多项式上界。未达到素因子指数的端点，未涵盖任意给定无限域。

[英文 PDF](papers/mq-quadratic-factors/mq-quadratic-factors.pdf) · [LaTeX](papers/mq-quadratic-factors/main.tex) · [中文证明](research/open-directions/mq-quadratic-factors.md) · [互补因子](audits/mq-quadratic-factors/forms.md) · [恒等式](audits/mq-quadratic-factors/identity.md) · [初等筛](audits/mq-quadratic-factors/sieve.md) · [复核与四套计算](audits/mq-quadratic-factors/review.md)。项目内 AI 辅助推导与有限核验，待外部同行评审和形式化验证。

## 2026 年 12 月 17 日 · 例外直线与最大素因子较小的根式

对给定的不交奇素数对 $p<q,\ pq\equiv1\bmod4$，若每对固定正整数 $u,v$ 都有 $|u^2p-v^2q|\to\infty$，便能仅从指定的 $\sqrt{pq}$ 中选域。对每个二幂 $D\ge2$，无穷多个可选的 $D$ 次域同时实现到 $3D/2$ 的全部精确长度，各子集在最大实多二次域内仍有唯一平方表示。结合先前的渐近矩阵输入，充分大的二幂次数另有 $\gg D^2/\log^2D$ 下界。

对本稿的两列合并公式，避开每条固定直线 $u^2p-v^2q=\Delta$ 是在有界偏移内统一恢复所有有界输入的充要条件。固定直线上的本原单行给出反例。另用独立的多组翻号证明和初等筛，构造两两互素的奇平方自由数 $w$，其素因子个数在 4 到 622 之间，最大素因子 $J$ 满足 $J^2/w\ll w^{-1/32}$。同一序列在所有二幂次数上得到上述选域结论。一般窗口的有效界和任意无限实多二次域上的同阶选域仍开放。

[英文 PDF](papers/mq-close-primes/mq-close-primes.pdf) · [LaTeX](papers/mq-close-primes/main.tex) · [双素数](research/open-directions/mq-close-primes.md) · [多素数](research/open-directions/mq-small-largest.md) · [三行例的全部整数偏移](audits/mq-close-primes/example.md) · [间距四的长度判定](audits/mq-close-primes/unit.md) · [初等筛](audits/mq-close-primes/sieve.md) · [复核与八套计算](audits/mq-close-primes/review.md)。项目内 AI 辅助推导和有限核验，待外部同行评审或形式化验证。

## 2026 年 12 月 17 日 · 两次整数剪切与指定整块根式

取无穷多个两两不交的奇素数块，每块素数个数有固定上限。令 $w=aJ\equiv1\bmod4$，$J$ 是块内一枚素数。只要 $J/a\to\infty$，对每个二幂 $D\ge2$，就可仅从给定的 $\sqrt w$ 选出无穷多个不同的 $D$ 次域。各域可实现从一到 $3D/2$ 的全部精确长度，所有子集平方和的规定表示在最大实多二次域中仍唯一。结合已有的渐近矩阵输入，充分大的二幂次数另有 $\gg D^2/\log^2D$ 下界。

合并式改为 $X+(n+\sqrt w/2)(Z+tX)$。第二次选点使短方向的斜率集中，按实际余项大小控制误差。四素数块不再需要 $J\gg aB$。证明允许主比值任意慢地发散，尚未覆盖该比值有界的一般情形。一般域版要求剩余翻号秩有界。八素数算例展示固定 $n$ 时，$t=0,1$ 有额外表示，而 $111\le t\le524288$ 的全部子集表示唯一。

[英文 PDF](papers/mq-double-shear/mq-double-shear.pdf) · [LaTeX](papers/mq-double-shear/main.tex) · [中文证明](research/open-directions/mq-double-shear.md) · [内审与四项复算](audits/mq-double-shear/review.md) · [算例证明](audits/mq-double-shear/example.md) · [精确记录](verification/mq-double-shear/example.json)。项目内 AI 辅助证明与有限核验，待外部同行评审或形式化验证。

## 2026 年 12 月 17 日 · 四素数块与七个二元格

取不交的奇素数四元组，写 $A<B<C$，$a=ABC$，$w=aJ\equiv1\bmod4$，$A\to\infty$。只需 $J\ge caB$，其中 $c>0$ 固定。统一充分幂为 $3/2$，三个小素数同量级时可用 $4/3$。对每个二幂 $D\ge2$，仅使用指定的 $\sqrt w$ 选域，能在无穷多个 $D$ 次域内实现到 $3D/2$ 的全部精确长度，子集平方表示在最大实多二次域中仍唯一。结合此前的渐近矩阵输入，充分大的二幂次数另有 $\gg D^2/\log^2D$ 的下界。

证明从七个格中分离出对右下角有贡献的项，用四边形的相邻关系和两条直线上的矩阵等式排除过长的连续可行段。此后通过增加第二个整数参数，已将选域条件进一步放宽至 $J/a\to\infty$。

[英文 PDF](papers/mq-four-primes/mq-four-primes.pdf) · [LaTeX](papers/mq-four-primes/main.tex) · [中文证明](research/open-directions/mq-four-primes.md) · [复核](audits/mq-four-primes/review.md) · [组合记录](verification/mq-four-primes/graph.json) · [系数记录](verification/mq-four-primes/scale.json)。项目内 AI 审读和有限核验，待外部同行评审或形式化验证。

## 2026 年 12 月 17 日 · 三个二元格的共同平移

在两两不交的奇素数块 $w=aJ\equiv1\bmod4$ 中，设 $J$ 为指定素数，$a>1$ 的最小素因子和 $J/a$ 均趋于无穷。每块至多三个素数时，即使两个较小素数的比值趋于一，也能只从给定整块根式中选域。一般的有界块长再要求 $J\ge c a^{5/3}$ 即可，主稿还给出更细的因子判据。

对每个二幂 $D\ge2$，选到的无穷多个 $D$ 次域中均可实现到 $3D/2$ 的全部长度，子集表示在最大实多二次域中仍唯一。结合此前的渐近矩阵输入，充分大的二幂次数另可取得 $\gg D^2/\log^2D$ 的下界。新证明控制三个格连续可行位置的个数。补充稿在额外的长度条件下定量估计任意固定格数的可行点比例。一般无限实多二次域的同阶选域仍待研究。

[英文 PDF](papers/mq-three-lattices/mq-three-lattices.pdf) · [LaTeX](papers/mq-three-lattices/main.tex) · [中文主稿](research/open-directions/mq-three-lattices.md) · [计数补充](research/open-directions/mq-compact-count.md) · [轨道](audits/mq-three-lattices/orbit.md) · [刚性](audits/mq-three-lattices/rigidity.md) · [审读和四项核验](audits/mq-three-lattices/review.md)。项目内 AI 复核，待外部同行评审和形式化验证。

## 2026 年 12 月 17 日 · 四点比较与三个翻号类

在两两不交的奇素数三元组中取 $w=bLJ\equiv1\bmod4$，只用这些整块根式选域，允许竞争者使用全部正整数的平方根。假设 $b,L/b,J/(bL)$ 都趋于无穷。三素数情形此前需要 $J/(b^2L)\to\infty$。对每个充分大的二幂 $D$，结合此前的唯一 Gram 矩阵输入，有无穷多个可选 $D$ 次域保持 $\gg D^2/\log^2D$ 的长度下界。另有初等矩阵，对每个二幂 $D\ge2$ 给出从零到 $3D/2$ 的所有精确长度和全域表示唯一性。

四点比较使用竞争表示的二维格分解，允许各位置有不同的全实见证域。显式三素数例有 16,385 个连续位置能直接证明子集表示唯一，而前稿的格检验会丢弃整段。合数标签需保留同一翻号。任意长素数块和任意无限实多二次域的推广仍待研究。

[英文 PDF](papers/mq-three-labels/mq-three-labels.pdf) · [LaTeX](papers/mq-three-labels/main.tex) · [中文主稿](research/open-directions/mq-three-labels.md) · [行列式](audits/mq-three-labels/identity.md) · [显式三素数例](audits/mq-three-labels/example.md) · [证书](verification/mq-three-labels/example.json) · [审读及三项计算](audits/mq-three-labels/review.md)。项目内 AI 复核，尚待外部同行评审和形式化验证。

## 2026 年 12 月 17 日 · 双同余与短区间的格估计

令 $w_i$ 是不交奇素数块的乘积且模四余一。每块的首素数趋于无穷，后面每枚素数均大于此前块内素积的固定 $\alpha>\sqrt2$ 次幂。在前稿的唯一 Gram 矩阵输入下，对每个充分大的二幂 $D$，可只用指定的 $\sqrt{w_i}$ 选出无穷多个不同的 $D$ 次域，保持 $\gg D^2/\log^2 D$ 的长度下界。所有子集的整平方表示在最大实多二次域中仍唯一。主稿另给两个比值条件及不调用渐近矩阵输入的显式三项例。

第二个同余来自剩余分母的半步赋值和翻号求和。短区间证明按格直线与格平面分两层覆盖，使用 [Kleinbock 与 Margulis 的定量非发散方法](https://arxiv.org/pdf/math/9810036)。端点例说明仅排除全部小同余见证会遇到障碍，未确定域论最优指数。一般无限实多二次域的同阶下界仍开放。

[英文 PDF](papers/mq-cubic-screen/mq-cubic-screen.pdf) · [LaTeX](papers/mq-cubic-screen/main.tex) · [中文主稿](research/open-directions/mq-cubic-screen.md) · [密度与全覆盖](research/open-directions/mq-cubic-density.md) · [合数根数](research/open-directions/mq-cubic-composite.md) · [整数化与凸约束](audits/mq-cubic-screen/lattice.md) · [三行证书](verification/mq-cubic-screen/transfer.json) · [审读和四项计算](audits/mq-cubic-screen/review.md)。项目内 AI 复核，尚待独立同行评审和形式化验证。

## 2026 年 12 月 17 日 · 已知 Gram 矩阵与二次同余筛选

先从正负两个共轭恢复两列内积，再逐组消去分母。对难以直接消去的组，坏位置满足二次同余。即使各位置的见证来自不同全实域，仍能用行列式和共轭乘积限制其个数。沿用前稿的唯一 Gram 输入，在相应条件下每个充分大的二幂 $D$ 可选无穷多个 $D$ 次域，获得 $\gg D^2/\log^2D$ 的整数环长度下界，保留所有子集的全塔唯一性、迹区分及非空差积完全正规。

一例把块内第 $j$ 枚素数取为大于此前乘积的固定 $\alpha>9/2$ 次幂，所选子域只用整块根式，结论在最大实多二次域内仍成立。另一例对任何固定偏移范围最终都出现二项和八项两种表示，在更远的区间又能恢复唯一性。没有证明任意无限实多二次域上的同阶结论。

[英文 PDF](papers/mq-gram-descent/mq-gram-descent.pdf) · [LaTeX](papers/mq-gram-descent/main.tex) · [中文证明](research/open-directions/mq-gram-descent.md) · [普通步骤最优次序](research/open-directions/mq-gram-order.md) · [无界项数例](research/open-directions/mq-gram-bent.md) · [有界偏移反例](audits/mq-gram-descent/local.md) · [交叉审读及四项计算](audits/mq-gram-descent/review.md)。研究稿尚待外部同行评审与形式化核验。

## 2026 年 12 月 17 日 · 筛选平移量与保留全部输入列

指定一个含素数 $p$ 的平方类 $w$，只要求它与含 $p$ 的最小投影同尺度。若含 $p$ 且大小至多 $xw$ 的投影个数在各块上一致为 $o(x)$，就能预先限制竞争项，完全无需秩假设。另一判据使用短投影差空间上的秩。用到的行空间维数有上界，因此可在有限多个区间里选出一个对全部竞争行数有效的区间。再用行列式消去非主项。线性计数反例说明仅控制高度时，实际项数可以无界。

结合[唯一 Gram 输入](research/open-directions/mq-exact-length.md)，当无穷多个规定方向模四余一且根式落在指定子域时，用 $m=D$。需要固定补偿时用 $m=D/2$。在所选的 $D$ 次域得到 $\gg D^2/\log^2D$ 个整元，全部子集保持精确长度和全塔唯一性，迹互异且非空差积完全正规。尚未得到任意无限实多二次域的同阶下界。

[十一页英文稿](papers/mq-negative-shift/mq-negative-shift.pdf) · [TeX](papers/mq-negative-shift/main.tex) · [中文证明](research/open-directions/mq-negative-shift.md) · [线性间隙](research/open-directions/mq-linear-gap.md) · [局部高度](research/open-directions/mq-pivot-height.md) · [固定补偿](research/open-directions/mq-shift-correction.md) · [正负平移反例](audits/mq-negative-shift/sign.md) · [复核与五项计算](audits/mq-negative-shift/review.md)。证明尚待外部同行评审及形式化验证。

## 2026 年 12 月 17 日 · 两层检验与 Walsh 高度界

在模四余一的奇平方类空间上，取两个字共有的模四余三素因子个数的奇偶性，得到交替型。若它的秩有界，变化分母下的一致降层等价于检验单根式代价。单个元素的高度损失只需 $2^{r/2}$，其中 $r$ 是实际支撑差空间上的秩。文中还给出按层或按局部块处理无界秩的充分条件。

只为合并平方和时，检验可以限制到相应翻号的不动域。单层及两层的一致降层，经抽取即可用于任意有限层数。结合[既有矩阵输入](research/open-directions/mq-exact-length.md)，所选 $D$ 次子域里有 $\gg D^2/\log^2D$ 个整元，所有子集平方和都在全塔保精确长度和表示唯一性。这没有覆盖任意无限实多二次域。无界秩的反例针对高度降层。

[九页英文稿](papers/mq-walsh-descent/mq-walsh-descent.pdf) · [TeX](papers/mq-walsh-descent/main.tex) · [中文主稿](research/open-directions/mq-walsh-descent.md) · [最优常数与反例](research/open-directions/mq-walsh-obstruction.md) · [割空间与任意展示](research/open-directions/mq-walsh-examples.md) · [局部复核及三元例](audits/mq-walsh-descent/local.md) · [审读和四项复算](audits/mq-walsh-descent/review.md)。本组均为研究稿，尚未经过独立同行评审或形式化认证。

## 2026 年 12 月 17 日 · 私有素数和累计复用比值

给定生成元 $\sqrt{w_i}$，将平方自由数 $w_i=J_iA_i$ 分为私有和共享两部分。$J_i$ 包含只在这个字中出现的素数，$A_i$ 包含在别的字中也出现的素数。记 $C_i$ 为前 $i$ 个字涉及的所有共享素数之积，$C_0=1$。下面任一条件足够。

$$
 \frac{J_i}{A_i}\longrightarrow\infty
 \qquad\text{或}\qquad
 \Phi_i=\frac{J_i}{C_{i-1}}\longrightarrow\infty .
$$

第一条来自[全局降层证明](research/open-directions/mq-private-descent.md)，先让所有允许分母的有界元素落入同一前缀，再恢复竞争列的平方范数。第二条来自[累计复用极限证明](research/open-directions/mq-reuse-limit.md)，无需单调性，去掉上一版的三条附加条件。

对任意给定的有限指数子域和充分大的二幂 $D$，结论给出其中无穷多个可选的 $D$ 次域 $F$，满足 $P(\mathcal O_F)\gg D^2/\log^2D$，并有全塔及指定不分歧全实基扩张上的全子集唯一表示、精确长度、迹互异与非空差积完全正规性。通常取矩阵宽度 $D/2$。第一条下若后面的字已满足指定子域及同余要求，每个素数只出现有限次，可用 $D$ 列。

- [英文论文稿](papers/mq-private-descent/mq-private-descent.pdf) · [TeX](papers/mq-private-descent/main.tex) · [审读与六组有限计算](audits/mq-private-descent/review.md)
- [生成字次序与分离例](research/open-directions/mq-private-examples.md)给出满足第一条、任何展示均有 $\liminf\Phi_i=0$ 的域。另有[允许例外随列变化的补遗](research/open-directions/mq-moving-exceptions.md)。
- 近二次数量依赖[唯一 Gram 矩阵稿](research/open-directions/mq-exact-length.md)。本轮分别复核了[支撑解码和普通整数多重集](audits/mq-private-descent/decode.md)与[全实非有理竞争表示](audits/mq-private-descent/galois.md)。证明仍需独立外审，未作形式化验证，尚未得到任意无限实多二次域的统一定量结论。

## 2026 年 12 月 17 日 · 线性增长与无正幂增长展示的域

记 $P_i$ 为第 $i$ 层首次出现的素数之积，$Q_i=P_1\cdots P_i$。只要存在固定 $\kappa>0$，使充分晚的各层满足

$$
                       P_i\ge\kappa Q_{i-1},
$$

则在任意给定的有限指数子域内，对每个充分大二幂 $D$，可取无穷多个互异的 $D$ 次域 $F$，其中各有 $\gg D^2/\log^2 D$ 个整元。它们的任意子集平方和在全塔整数环中仍有唯一表示，忽略换序、变号和零项。故最短长度等于子集大小，$P(\mathcal O_F)\gg D^2/\log^2D$。另有不分歧基扩张、迹区分及差积的完全正规性。

[六页英文稿](papers/mq-balanced-gaps/mq-balanced-gaps.pdf) · [TeX](papers/mq-balanced-gaps/main.tex) · [中文主稿](research/open-directions/mq-balanced-gaps.md) · [伙伴层分配](research/open-directions/mq-partner-split.md)。配对消去任意长的前缀，每个间隔只需分配两种分母。主稿所用输入宽度从 $D/8$ 增至 $D/2$。

- [复用素数判据](research/open-directions/mq-reused-primes.md)与[分半、配对补稿](research/open-directions/mq-reuse-split.md)按旧素数的实际复用控制间隔。若 $C_i$ 是截至第 $i$ 层新增且在各自首次出现以后还会用到的素数积，$P_i/C_i$ 最终单调趋于无穷就足够。还给出若干非单调版本。
- [七素数块和零指数域](research/open-directions/mq-reuse-examples.md)包括原稿全部 $0<\alpha\le2$ 临界例，以及对任意展示都不能满足任何固定正幂增长的例子。
- [最小非平凡投影](research/open-directions/mq-minimum-packets.md)允许每块含多个相近大小的独立方向。另有两个旧投影条件，完全正规性只对单个非零差证明。[分项审读](audits/mq-balanced-gaps/packets.md)
- [联合降层](research/open-directions/mq-coupled-descent.md)给出单列最优常数二、秩一补充和相邻两层的互补分母检验。

[证明复核和六组精确有限运算](audits/mq-balanced-gaps/review.md)。数量依赖[唯一 Gram 表示稿](research/open-directions/mq-exact-length.md)第 1 节。尚待外审与形式化验证，未证明任意无限实多二次域都有同阶的可选子域，亦未证明任意指定的 $D$ 次域都满足该界。

## 2026 年 12 月 17 日 · 双高度降层及矩阵压缩

设 $P_i$ 为该层新增素数之积，$Q_i=P_1\cdots P_i$。若充分晚的各层满足

$$
 P_i\ge\kappa Q_{i-1}^{(\sqrt{13}-1)/2},\qquad \kappa>0\ \text{固定},
$$

则对每个充分大的二幂 $D$，任一指定的有限指数子域都含无穷多个可选的 $D$ 次域 $F$，满足 $P(\mathcal O_F)\gg D^2/(\log D)^2$。所有子集平方和在全塔仍有精确长度和唯一表示。几何平均高度用于排除更高层，逐嵌入最大值用于恢复两列和混合内积。[临界域](research/open-directions/mq-critical-examples.md)表明即使允许更换生成元也增加了适用范围。定量输入依赖项目的唯一 Gram 稿，尚待独立审查。

- [英文稿](papers/mq-dual-height/mq-dual-height.pdf) · [TeX](papers/mq-dual-height/main.tex) · [双高度与 4/3](research/open-directions/mq-dual-height.md) · [中文端点证明](research/open-directions/mq-under-four-thirds.md)。英文稿全段统一平移，中文稿单独处理末层。
- [任意预定支撑](research/open-directions/gram-sign-upper.md)上独立赋号时，高概率整数长度为 $O(m^2/\log^2m)$，允许任意有限行数。[整列有限阶独立](research/open-directions/gram-limited-independence.md)也可得同阶上界。[均匀行宽](research/open-directions/gram-uniform-upper.md)在密度常数足够大时可降至 $O_\varepsilon(m^{3/2+\varepsilon})$。
- [确定性稀疏压缩](research/open-directions/gram-sparse-obstruction.md)分别给出严格压缩门槛和多轮长度界。[阿代尔比较、四标签与多列](research/open-directions/mq-adelic-bridge.md) · [模能量与四阶提升](research/open-directions/gram-modular-energy.md) · [审读和八组核验](audits/mq-dual-height/review.md)。

尚无一般整数矩阵的匹配上界，也没有证明塔增长指数最优或任意指定的无限实多二次域中有同阶定量结论。

## 2026 年 12 月 17 日 · 将充分指数降至 $100/69$

记 $P_i$ 为第 $i$ 层新增素数之积，$Q_i=P_1\cdots P_i$。在任一给定的有限指数子域内，对每个充分大的二幂 $D$，都有无穷多个可选的 $D$ 次域 $F$ 满足

$$
P(\mathcal O_F)\gg D^2/(\log D)^2,
$$

只需最终 $P_i\ge\kappa Q_{i-1}^{100/69}$，其中 $\kappa>0$ 固定。上一版的全塔唯一表示、子集精确长度和非空差积完全正规性均保留。证明在四个分母中始终保留一个较小的选择，最后一步再分别估计两列。[临界域例子](research/open-directions/mq-critical-examples.md)取 $\alpha=100/69$ 可排除换基后达到 $3/2$ 条件。

- [六页英文补遗](papers/mq-below-three-halves/mq-below-three-halves.pdf) · [TeX](papers/mq-below-three-halves/main.tex) · [中文主稿](research/open-directions/mq-below-three-halves.md)
- [首跳分类](research/open-directions/mq-first-below.md) · [末层平移](research/open-directions/mq-terminal-translation.md) · [证明审查及四项复算](audits/mq-below-three-halves/review.md)

两份分步补遗先处理 $29/20$，主稿再核对 $100/69$ 处的等号与固定倍数。定量输入依赖项目内的唯一 Gram 矩阵定理，尚待独立审查。一般无限实多二次域内能否实现同阶下界仍未解决。

## 2026 年 12 月 17 日 · 3/2 次幂增长下的唯一平方和

记 $P_i$ 为第 $i$ 层新增素数之积，$Q_i=P_1\cdots P_i$。若存在固定 $\kappa>0$ 使 $P_i\ge\kappa Q_{i-1}^{3/2}$ 最终成立，则对每个充分大的二幂 $D$，任一给定有限指数子域内都有无穷多个可选的 $D$ 次域 $F$，满足

$$
P(\mathcal O_F)\gg D^2/(\log D)^2.
$$

在每个这样的 $F$ 内都能选择上述数量的整元。任意子集的平方和即使到了全塔也仍有唯一表示，允许置换、变号和增删零项。因此子集大小就是最短长度。定量结论使用项目的唯一 Gram 矩阵定理，常数很小，整体尚待独立外审。

- [十页英文稿](papers/mq-square-boundary/mq-square-boundary.pdf) · [TeX](papers/mq-square-boundary/main.tex) · [中文主证明](research/open-directions/mq-three-halves.md)
- [较短的二次幂证明](research/open-directions/mq-square-boundary.md) · [短平移及互素条件](research/open-directions/mq-short-shift.md) · [四种分母支撑的配对](research/open-directions/mq-four-masks.md) · [首跳估计](research/open-directions/mq-first-jump.md)
- [不能靠换基提高增长指数的域](research/open-directions/mq-critical-examples.md) · [证明审查与六项核验](audits/mq-square-boundary/review.md)

新条件扩大了下节第一条判据的适用范围。下节的区间判据仍有独立用途。一般无限实多二次域内能否达到相同的近二次长度，仍待研究。

## 2026 年 12 月 17 日 · 两条扩大适用范围的判据

设 $K$ 是无限实多二次域，$P_i$ 是第 $i$ 个生成根式首次引入的素数之积，$Q_i=P_1\cdots P_i$。本轮给出两个可分别使用的充分条件。

1. 存在固定 $\epsilon>0$，使 $P_i\ge Q_{i-1}^{2+\epsilon}$ 最终成立。允许任意反复取用旧素数。
2. 对每个充分大的 $s$，任意晚处都有 $s$ 层连续区间，其内 $P_i\ge Q_{i-1}^{128}$，其后各层 $P_t>4Q_{\rm end}^3$。另有用有限平方类投影检验替代全局排序的推论。

若任一条件成立，在任意指定有限指数子域内，对每个充分大的二幂 $D$，都能选出无穷多个不同的 $D$ 次子域 $F$。每个 $F$ 中有 $n\gg D^2/(\log D)^2$ 个整元，每个子集的平方和在整个 $\mathcal O_K$ 上的最短长度等于子集大小，且表示在置换、符号与零项之外唯一。每个非空子集和生成 $F$。定量部分依赖[前期矩阵稿](research/open-directions/mq-exact-length.md)。尚未独立评审，未得任意给定无限域中的同阶结论。

- [十页英文稿](papers/mq-local-selection/mq-local-selection.pdf) · [LaTeX](papers/mq-local-selection/main.tex) · [审读和八组有限核验](audits/mq-local-selection/review.md)
- [固定的超二次幂](research/open-directions/mq-above-square.md) · [五次及三次幂推导](research/open-directions/mq-fifth-power.md) · [分母的选择](research/open-directions/mq-background.md)
- [逐素数换列](research/open-directions/mq-balanced-columns.md) · [叶列的整性](research/open-directions/mq-leaf-coding.md) · [有限候选筛选](research/open-directions/mq-finite-pool.md)
- [三个分离例](research/open-directions/mq-window-examples.md) · [相对迹与块内秩无界的例子](research/open-directions/mq-local-trace.md)

## 2026 年 12 月 16 日 · 旧素数反复出现时的近二次长度

设 $K$ 由一列奇平方自由数的平方根生成，$P_i>1$ 是第 $i$ 层首次出现的素数之积，$Q_i=P_1\cdots P_i$。若

$$
\sum_{i\ge2}\frac{\log Q_{i-1}}{\log P_i}<\infty,
$$

则对任意指定的有限指数子域 $K_*\subseteq K$ 及每个充分大的二幂 $D$，在 $K_*$ 中可选无穷多个不同的 $D$ 次子域 $F$，各由一个平方和 $S$ 生成。研究稿得到

$$
P(\mathcal O_F)\ge\ell_F(S)=\ell_K(S)\gg D^2/(\log D)^2.
$$

旧素数可按任意方式复用。还可扩大允许表示的域，精确假设见定理 4。矩阵输入沿用项目先前的概率证明，结论尚未经过外部评审或形式化验证。对任意无限实多二次域的同阶增长仍待证明。

- [英文 PDF](papers/mq-overlap-descent/mq-overlap-descent.pdf) · [LaTeX](papers/mq-overlap-descent/main.tex) · [证明边界和四套核验](audits/mq-overlap-descent/review.md)
- [共同前缀的筛选](research/open-directions/mq-random-marking.md) · [有限树完整推导](research/open-directions/mq-finite-masks.md) · [每个投影都满的例子](research/open-directions/mq-full-projections.md)
- [链式例子](research/open-directions/mq-chain.md) · [两类分式理想](research/open-directions/mq-two-ideals.md) · [中国剩余定理的独立判据](research/open-directions/mq-crt.md)

## 2026 年 12 月 16 日 · 任意无限域内的次数控制

**任意给定的无限实多二次域 $K$。** 对每个 $D=2^b\ge4$，在 $K$ 内有无穷多个不同的 $D$ 次子域 $F$，各由一个可在 $\mathcal O_F$ 中写出的平方和 $S$ 生成，并满足

$$
P(\mathcal O_F)\ \ge\ \ell_F(S)=\ell_K(S)\ \ge\ b.
$$

任意有限项的表示都只相差换序、变号和增删零项。由此还能得到一列根，任意有限子集的平方和在整个 $\mathcal O_K$ 中表示唯一。[迹恒等式短证明](research/open-directions/mq-trace-gap.md) · [另一种平移证明](research/open-directions/mq-two-scales.md) · [四次辅助域方法](research/open-directions/mq-universal-log.md)

另一构造给出 $[\mathbb Q(S):\mathbb Q]=2^b$ 且 $\ell_K(S)=b+1$。此时容纳平方根的域有时还要再扩大两倍。只有确实在 $\mathcal O_F$ 中写出全部平方根时，才由这个见证推断 $P(\mathcal O_F)$。

**近二次估计。** 若无穷多个平方类满足[分割条件](research/open-directions/mq-signed-descent.md)，可将可选子域的下界加强至 $\gg D^2/(\log D)^2$，其中常数依赖分割参数。例如，若由无限多个素数支撑互不相交的有限多二次域合成，块内支撑允许任意重叠。[成对合并与大小估计](research/open-directions/mq-paired-height.md)还说明，当 $K$ 在全体实二次域的合成域中指数有限，可选出指数多个两两不共轭且初段幂迹相同的完全正规平方和。近二次估计仍依赖[前稿的矩阵定理](research/open-directions/mq-exact-length.md)。任意无限域的同阶估计、任意同次数域的统一估计是不同的开放目标。

[英文 PDF](papers/mq-signed-descent/mq-signed-descent.pdf) · [LaTeX](papers/mq-signed-descent/main.tex) · [证明审读和适用范围](audits/mq-signed-descent/review.md) · [精确核验目录](verification/mq-signed-descent/)

本版属于 AI 辅助研究稿，尚待独立评审和形式化验证。有限核验使用 Python 3.10 或更新版本的标准库，在本目录运行。

~~~sh
python -B verification/mq-signed-descent/vertices.py
python -B verification/mq-signed-descent/scales.py
python -B verification/mq-signed-descent/signs.py
python -B verification/mq-signed-descent/height.py
tectonic --outdir papers/mq-signed-descent papers/mq-signed-descent/main.tex
~~~

## 2026 年 12 月 16 日 · 偶数个根式的乘积与完全正规性

令 $\Omega$ 为所有实二次域的合成域。若 $K\subseteq\Omega$ 含有某个无穷素数集的所有 $\sqrt{p_i p_j}$，则对每个充分大的二幂 $D$，补遗在 $K$ 中给出无穷多个合适的 $D$ 次子域 $F$。这包括同时翻转所有素数平方根的不动域，它不含任何单独的素数平方根。

- 在同一个 $F$ 中有 $n\gg D^2/(\log D)^2$ 个整元。任意子集的平方和在整个 $\mathcal O_\Omega$ 中仍等价唯一，长度等于子集大小。
- 所有非零的子集平方和之差的非空有限乘积，在每个中间域上均由相应共轭生成一组基。允许重复因子和空子集。
- 当 $[\Omega:K]$ 有限，对每个充分大的二幂次数还可选出一个有明确共轭大小上界的例子。这个估计允许常数依赖 $K$。尚未证明任意无限子域都满足同阶下界。

[四页英文 PDF](papers/mq-even-products/mq-even-products.pdf) · [LaTeX](papers/mq-even-products/main.tex) · [中文证明](research/open-directions/mq-even-products.md) · [审读](audits/mq-even-products/review.md) · [四组精确例子](verification/mq-even-products/results.json)

这是依赖前稿定理 2 的 AI 辅助研究稿，仍待独立外审。有限例子用 Python 3.10 以上标准库复算。

~~~sh
python -B verification/mq-even-products/check.py
tectonic --outdir papers/mq-even-products papers/mq-even-products/main.tex
~~~

## 2026 年 12 月 16 日 · 唯一表示与正规元

设 $K$ 是含无穷多个素数平方根的实多二次域。对每个充分大的二幂 $D$，研究稿给出无穷多个 $D$ 次子域 $F\subset K$，每个 $F$ 中可选取一组整元 $u_1,\ldots,u_n$，其中

$$
n\gg \frac{D^2}{(\log D)^2}.
$$

- 对每个非空子集 $I$，平方和 $S_I=\sum_{i\in I}u_i^2$ 在整个 $\mathcal O_K$ 中只有这一种表示，允许变号、换序和增删零项。因此最短长度恰为 $|I|$。
- 每个 $S_I$ 的共轭都构成 $F$ 在 $\mathbb Q$ 上的一组基。不同子集的迹互异，还可使所有不同子集的平方和之差均为正规元。
- 证明先在任意全实整数环上构造具有唯一表示的整二次型，再用同一平移参数对全部子集同时专化。估计是渐近的，没有给出小次数的有效下界或生成元的高度上界。

[十页英文 PDF](papers/mq-exact-length/mq-exact-length.pdf) · [LaTeX](papers/mq-exact-length/main.tex) · [中文证明](research/open-directions/mq-exact-length.md) · [核查与示例](audits/mq-exact-length/review.md) · [组合核验](verification/mq-exact-length/results.json) · [专化核验](verification/mq-exact-length/normal.json)

本稿经 AI 辅助交叉审读，仍待独立同行评审和形式化验证。下列命令在本目录运行，有限核验使用 Python 3.10 或更新版本的标准库。

~~~sh
python -B verification/mq-exact-length/check.py
python -B verification/mq-exact-length/normal.py
tectonic --outdir papers/mq-exact-length papers/mq-exact-length/main.tex
~~~

## 2026 年 12 月 16 日 · 见证次数与近二次增长

固定一个含无穷多个素数平方根的实多二次域 $K$。限定整平方和 $S$ 的次数 $[\mathbb Q(S):\mathbb Q]\le D$，允许在整个 $\mathcal O_K$ 中寻找最短表示，令这些最短长度的上确界为 $P_K(D)$。新稿给出

$$
P_K(D)\gg \frac{D^2}{(\log D)^2}.
$$

同一构造还给出每个充分大的二幂次数 $m$ 上无穷多个满足 $P(\mathcal O_F)\gg m^2/(\log m)^2$ 的全实多二次域。对应的多变量二次型在任意全实整数环中都保留近乎全部长度。另一个独立的 $m^{5/4}$ 构造还保证表示唯一，允许换序、变号及增删零项。适用于每个同次数多二次域的统一下界见下一节。

- [六页英文 PDF](papers/mq-degree-growth/mq-degree-growth.pdf) · [LaTeX](papers/mq-degree-growth/main.tex)
- [近二次下界及域论推论](research/open-directions/mq-near-quadratic.md) · [唯一表示的独立证明](research/open-directions/mq-degree-growth.md)
- [审读与适用范围](audits/mq-degree-growth/review.md) · [有限检验](verification/mq-degree-growth/results.json)

两份研究稿均经 AI 辅助审读，尚待独立同行评审与形式化验证。下列命令在本目录复算有限例子并编译论文。

~~~sh
python -B verification/mq-degree-growth/check.py
tectonic --outdir papers/mq-degree-growth papers/mq-degree-growth/main.tex
~~~

## 2026 年 12 月 16 日 · 统一次数下界与固定倍数无界性

设 $K$ 是平方类秩为 $b$ 的实多二次域，$E/K$ 是相对次数 $s$ 有限的全实扩张。令 $P_M(E)$ 为 $S$ 遍历上层整平方和时 $\ell_E(MS)$ 的上确界，其中 $M$ 是任意正整数。本稿通过迹球计数、极化和逐层正交投影证明

$$
P_M(E)\le r\quad\Longrightarrow\quad b\ll(sr)^2+r\log M.
$$

特别地，每个次数 $2^b$ 的实多二次域都满足 $P(\mathcal O_K)\gg\sqrt b$。若 $K$ 无限次，同一输入可以让任意预定有限多个正整数倍同时需要任意多项。二进惯性阶为四时，可以只取不动域中的整平方和作为输入，允许所有整根输出，四倍后的长度依旧无界。任意全实数域的次数下界仍待研究。

- [十页英文 PDF](papers/mq-scaled-unbounded/mq-scaled-unbounded.pdf) · [LaTeX](papers/mq-scaled-unbounded/main.tex)
- [中文主证明与四倍问题](research/open-directions/mq-scaled-unbounded.md) · [相对次数推广](research/open-directions/mq-scaled-extension.md)
- [数学审读和适用范围](audits/mq-scaled-unbounded/review.md) · [有限核验](verification/mq-scaled-unbounded/results.json)

以上为 AI 辅助研究稿，尚无外部同行评审或形式化验证。有限计算可在本目录复跑。

~~~sh
python -B verification/mq-scaled-unbounded/check.py
tectonic --outdir papers/mq-scaled-unbounded papers/mq-scaled-unbounded/main.tex
~~~

## 2026 年 12 月 16 日 · 达到次数上界与超线性增长

对每个 $m=2^k$、$k\ge1$，稿中构造无穷多个次数为 $m$ 的全实多二次域 $F$，满足 $P(\mathcal O_F)=g_{\mathbb Z}(m)$。这里 $g_{\mathbb Z}(m)$ 衡量可表示的 $m$ 元整数二次型最多需要多少个整线性型的平方。另有组合构造给出 $g_{\mathbb Z}(m)\ge m^{6/5}/512$（$m\ge512$），其 Gram 表示在任意全实扩张中仍唯一，忽略换序、变号和零行。

固定含无穷多个素数平方根的实多二次域 $K$，可在次数至多 $2m$ 的子域中写出见证，使其在整个 $\mathcal O_K$ 中仍需至少 $m^{6/5}/512$ 项。对任意预先指定的有限多个平方倍数，另可构造同时保长的见证。后续稿给出了多二次域的统一下界与四倍问题的论证。各稿属于 AI 辅助研究，尚无外部同行评审或形式化证明。

- [英文论文 PDF](papers/mq-affine-shifts/mq-affine-shifts.pdf) · [LaTeX](papers/mq-affine-shifts/main.tex) · [审读记录与复算范围](audits/mq-affine-shifts/review.md)
- [多列专化和八次域十三平方例子](research/open-directions/mq-affine-shifts.md) · [超线性下界证明](research/open-directions/mq-mask-gram.md) · [参数与结果](verification/mq-affine-shifts/gram.json)
- [另一个八次域的十二平方例子](research/open-directions/mq-affine-octic.md) · [精确证书](verification/mq-affine-shifts/results.json)
- [高秩近等重码的仿射计数与缩放](research/open-directions/mq-affine-count.md)

在本目录使用 Python 3.10 以上版本与 Tectonic 复算。

~~~sh
python -B verification/mq-affine-shifts/gram.py
python -B verification/mq-affine-shifts/check.py
tectonic --outdir papers/mq-affine-shifts papers/mq-affine-shifts/main.tex
~~~

## 2026 年 12 月 16 日 · 缩放后的线性长度下界

设 $D$ 是构造所用的最大被开方数。对文中满足权重条件的域族，可取同一个 $n$ 项平方和 $S$，使每个正整数 $M\le D^a$ 的乘积 $MS$ 在全部实二次域的合成域中仍至少需要常数倍的 $n$ 项，其中 $a$ 固定。两个实例分别使用完全图的顶点和环状排列的二元组、三元组。后者每个素数都由多个根式共用。一般域的四倍缩放见上方的最新研究稿。

英文稿第 7 节还处理指定奇素处分歧受控的全实阿贝尔扩张，包含一个有无限迹球的例子。全称结论依赖数学证明，研究稿尚待独立同行评审。

[英文 PDF](papers/mq-coset-rank/mq-coset-rank.pdf) · [LaTeX](papers/mq-coset-rank/main.tex) · [中文证明](research/open-directions/mq-coset-rank.md) · [审读及复算范围](audits/mq-scaled-shifts/review.md) · [精确计算](verification/mq-coset-rank/results.json)

从本目录运行以下命令。脚本使用 Python 3.10 或更高版本及标准库。

~~~sh
python verification/mq-coset-rank/check.py
tectonic --outdir papers/mq-coset-rank papers/mq-coset-rank/main.tex
~~~

## 2026 年 12 月 16 日 · 任意无限实多二次域的无界性

对每个无限实多二次域，稿中构造了一列整元，使任意有限子集的平方和都只有一种表示，忽略次序、符号和零项。因此 $P(\mathcal O_K)=\infty$。证明允许素因子任意重叠，覆盖二进惯性阶为四的情形。推广定理适用于迹球有限的无限全实阿贝尔扩张。证明经项目内 AI 交叉审读，尚无独立同行评审或形式化核验。

[英文 PDF](papers/mq-involution/mq-involution.pdf) · [LaTeX](papers/mq-involution/main.tex) · [中文完整证明](research/open-directions/mq-involution.md) · [审读与正反例](audits/mq-involution/review.md) · [计算结果](verification/mq-involution/results.json)

在本目录运行以下命令可复算有限例子和编译英文稿。编译会在当前目录写出 main.pdf。全文证明不依赖这些计算。

~~~sh
python verification/mq-involution/check.py
tectonic --outdir . papers/mq-involution/main.tex
~~~

## 早期分情形证明与更强的缩放问题

以下是 12 月 2 日的历史材料。早期稿件中关于一般阶四情形尚未解决的表述反映当时进度。指定子域和乘四后的长度仍需另行研究。

| 域或见证的条件 | 项目内推导的结论 |
|---|---|
| 素数 2 的惯性群阶为 1 或 2 | 对每个这样的无限实多二次域，整数平方长度无界。二进不分歧的证明还适用于具有 Northcott 性质的无限全实域。[证明概要](research/open-directions/current-proofs.md) · [完整推导](research/open-directions/multiquadratic-shifts.md) |
| 阶四扩域在指定奇素数处满足给出的分歧条件，或嵌在一个固定有限多二次扩张和不分歧基域的合成域中 | 可从无限基域传递无界性。具体适用假设与可用的长度常数随扩域而定。[共同分歧判据](research/open-directions/mq-order-four-overlap.md) · [固定有限分歧扩张](research/open-directions/mq-fixed-ramified-block.md) |
| 用互异素数标记两侧均可数无限的完全二部图的每条边，且 $K$ 含有每个四边形四条边标号之积的平方根 | 对每个固定正整数 $L$ 和任意 $r$，可取 $K$ 的二进不分歧子域内的整平方和 $S$，使 $L^2S$ 在所有实二次域的合成域中仍需超过 $r$ 个整平方。完全图的三角形标号也给出例子。[图判据及证明](research/open-directions/mq-labelled-cliques.md) |

**缩放会改变平方长度。** 在某些阶四域中，同一个域内既能找到四倍后仍需任意多项的见证，又能找到另一列原长度恰为 $n$、四倍后至多需七项的见证。该七项上界逐次使用固定有限全实域上的秩五二次格表示定理。[缩放后的两种见证](research/open-directions/mq-fourfold-collapse.md) · [Kala、Man、Visser 和 Yatsyna，定理 1.1](https://arxiv.org/abs/2611.21117)

## 证明与审读

- 两个不同素数乘积的平方根生成的域有显式的任意长度见证。共同平方类判据将结果推广到其他域。进一步的构造给出其每个无限子域均满足无界性的一列合成域。[素数对](research/open-directions/pair-prime-field.md) · [共同平方类](research/open-directions/common-square-class.md) · [全部无限子域的构造](research/open-directions/multiquadratic-next.md)
- 图上的支撑、奇素数处的惯性作用及符号改变下的多项式次数给出缩放后的长度下界。[三角形支撑与迹](research/open-directions/multiquadratic-frontier.md) · [路径与近极小迹](research/open-directions/graph-general.md) · [惯性与正交向量](research/open-directions/mq-fourfold-rank.md) · [次数与秩](research/open-directions/mq-boolean-rank.md) · [定量下界](research/open-directions/mq-boolean-derivative.md)
- 归档版本取自 2026 年 12 月 2 日。研究稿已接受项目内 AI 审读，所列计算使用精确整数或有理数运算；无限族结论依赖研究稿中的证明。两次验收均保留了仍需附加假设的部分。[第一轮审读](audits/open-directions/mq-order-four-overlap.md) · [第二轮逐项审读](audits/open-directions/mq-fourfold-rank.md) · [验收摘录](audits/open-directions/three-chat-round-two.md)

## 早期复算

从本目录使用 Python 3 运行以下命令。四个脚本均使用标准库，各自在同目录重新生成 `results.json`。

```sh
python verification/multiquadratic-length/check.py
python verification/triangle-frontier/check.py
python verification/mq-order-four-overlap/check.py
python verification/mq-fourfold-rank/check.py
```

最后一项核验包括一个有 4,096 个三角形的有限实例。其 8,192 个素数标号给出的平方长度下界为 26。[计算输出](verification/mq-fourfold-rank/results.json)
