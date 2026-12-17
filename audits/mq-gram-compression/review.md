# 第三篇的一般上界与稀疏压缩复核

2026 年 12 月 17 日。核对[双对数初稿](../../research/open-directions/gram-polynomial-upper.md)、[单对数主稿](../../research/open-directions/gram-adaptive-upper.md)、[英文稿](../../papers/mq-gram-compression/main.tex)和[稀疏补稿](../../research/open-directions/gram-coded-sparse.md)。本次为同一模型家族的 AI 辅助研究和审读，存在相关错误风险。证明尚待独立同行审读和形式化验证。

## 1. 主稿与初稿

[单对数主稿](../../research/open-directions/gram-adaptive-upper.md)与英文稿是本次最终版本。记 $L=\lceil\log_2(2m)\rceil$，$D_0=65536mL$。定理 A+ 对应英文定理 1，在最小值至少 $m^2D_0$ 时可用 $24nL$ 行表示，不预设已有表示。定理 B+ 对应英文定理 2，给出所有已可表示 $n$ 阶整矩阵的 $nD_0$ 行上界，$1\le n\le m$。若[第二篇下界](../../research/open-directions/mq-near-quadratic.md)也成立，则

$$
 \frac{m^2}{\log^2(2m)}\ll g_{\mathbb Z}(m)\ll m^2\log(2m),\qquad
 g_{\mathbb Z}(m)=m^{2+o(1)}.
$$

相差至多三个对数因子。第二篇不参与上界推导。增强版用对偶投影长度的前缀最大值分段，在每段上对整个子格使用一次体积估计。进位映射以算子范数控制，取整每完成一行就更新支配实际误差的矩阵。三项风险分别是长度逆序、校正次序及支配关系只在主元完成后使用。逐式检查见[复审第 8 节](independent.md)。

[双对数初稿](../../research/open-directions/gram-polynomial-upper.md)保留独立的逐主元加权方案和以下较弱版本。

记 $s=8\lceil\log_2(2m)\rceil^2$、$T=4096(s+4)m^3$、$\tau=m^2/T$，固定 $1\le n\le m$。初稿的定理 A 与定理 B 均沿用以下参数。

| 版本 | 大最小值充分门槛 | 已可表示的 $n$ 阶矩阵的统一上界 |
| --- | --- | --- |
| 用逆迹势和原表示的投影计数 | $T$ | $n/\tau$ |
| 省去逆迹势 | $mT$ | $mn/\tau$ |
| 省去投影计数 | $T$ | $nT$ |
| 两者都省去 | $mT$ | $mnT$ |

四项共用对偶基、整主元进位和固定坐标的 Schur 误差公式。后三项用于定位证明对某一步的依赖。本文的上界没有用第二篇的概率构造。若第二篇的近二次下界也成立，整数情形两者之比至多为常数乘 $\log^4(2m)$。两篇合起来仍未确定对数幂次。

## 2. 初稿及两版共用步骤的逐项检查

1. **定义。** 只考虑条目全整的对称矩阵。奇异时先取给定行的整数张成格的基，不能把半整矩阵或任意未给表示的小最小值正定矩阵带入定理 B。
2. **对偶与原格的次序。** $h_i=1/a_{n+1-i}$。若 $i<j$，代入比值的是 $a_{n+1-j}/a_{n+1-i}$，分子位于对偶序列的前面。逐投影最短只提供一个存在性选择。大最小值到 $a_i^2\le\tau$ 的推论只用于定理 A。
3. **误差的单位。** 第 $i$ 轮误差在补齐前 $i$ 个零列之后统一右乘原来的 $R^{-1}$。主元列的整数交叉项完全吻合，故误差支撑在后续列，消元与扣除新误差可交换。真实余阵的后续正定性由推进一次势后取得。无须用尚未证正定的后续余阵选取本轮权。
4. **逐位条件。** 最高位修正的分母是当前最高幂 $p$，后续校正相邻位比为 $B$。每次条件平均只给局部二阶矩，不得对取整目标假定相互独立。所有误差在最终坐标中的系数均预先固定。迹上界中用 $W_{jj}$，来自线性项相消后留下的单坐标平方。
5. **非交换增量。** $C$ 与 $H$ 无须交换。把 $H$ 共轭为 $J$ 后对 $J$ 的谱作界，最后由迹循环移项得 $\operatorname{tr}(C^{-2}H)$。只有 $\Delta$ 的估计用到 $C$ 与 $F$ 可同时对角化。
6. **降维计费。** 设投影秩为 $q$。原表示中投影非零的行数至多 $q/\tau$，保留它们的全部整数坐标。其余行秩至多 $n-q$，可用维数归纳。若 $a_i^2=\tau$，归入小投影长度分支。原行的整数格可以不饱和。

更详细的反向核对和例子见[内部复审](independent.md)、[实际消元](examples.md)及[分组补稿核对](codes.md)。从第二篇和旧稀疏结论出发均无须修改原证明。

## 3. 可复算材料及边界

在仓库根目录可运行以下命令，去掉参数时重新生成对应的 JSON。

~~~sh
python verification/mq-gram-compression/adaptive.py --check
python verification/mq-gram-compression/potential.py --check
python verification/mq-gram-compression/elimination.py --check
python verification/mq-gram-compression/projection.py --check
python verification/mq-gram-compression/codes.py --check
~~~

* [逐行自适应权重](adaptive.md)单独检验最终版。对三组 4 维稠密例完成 281 次更新，238 次非零，4 次选择非最近整数，输出去零后分别有 45、71、58 行。第一组正是英文稿第 7 节的例子。计算包括进位映射的算子界、支配矩阵、势与原 Gram 的逐项恢复。
* [取整与逆迹势](../../verification/mq-gram-compression/potential.json)含 50 组单步测试、245 次选择非最近整数和 4 个势增量，包括不交换的秩一和秩二增量。另以 3 维和 4 维两个指定上三角基作完整的自适应权重消元，分别得到 51 和 73 行，逐步验证实际 Schur 补、加权误差上界及势，再逐项还原原矩阵。输入本身已知可表示。这些较长输出只测试构造等式。
* [最近整消元](../../verification/mq-gram-compression/elimination.json)采用另一套实现，14 个大最小值样本及 4 个降维样本均复原。两个边界例用于检查无条件使用固定主元向量的错误。
* [投影](../../verification/mq-gram-compression/projection.json)用带重数的整数行测试 33 个例子，含后续投影首次超过门槛、非饱和行格及额外降秩。阈值分支上的有限例不建立一般定理。
* [稀疏分组](../../verification/mq-gram-compression/codes.json)检验差码、桶分组、树形相消和高低重数拆分。高重数部分使用定理 A，无需定理 B 的投影计数。

## 4. 文献对照

本次按 quadratic Waring、integral linear forms、minimum、upper bound、polynomial、reduction 等关键词查询一般搜索及 arXiv，并核对下列文本。范围有限，尚无全球优先权结论。

* [Beli、Chan、Icaza、Liu](https://arxiv.org/abs/1702.08854) 的定理 1.1 给出整数情形 $\exp(O(\sqrt m))$ 上界，命题 5.3 至 5.4 提供大最小值与归纳的参照。本文保留该问题划分，并给出另一条整数主元构造与自适应权重论证。
* [Hermite reduction and a Waring's problem for integral quadratic forms over number fields](https://arxiv.org/abs/2007.06454) 讨论数域上的约化与上界。本稿的一般上界只在 $\mathbb Z$ 上证明。构造出的整数行可在扩环后继续使用，不能据此把任意扩环输入直接代入。
* [Batson、Spielman、Srivastava](https://arxiv.org/abs/0808.0163) 是逆迹势方法的背景。这里所需的任意秩增量不等式已在主稿逐步证明。

## 5. 仍需审查

优先外审原坐标误差的叠加和对偶投影计费。主稿已消去逐列最坏比值带来的一次对数开销。还需审查是否必须为全部交叉项同时保留对数级别的进位数。[单主元例](obstruction.md)和[多主元补注](../../research/open-directions/gram-block-obstruction.md)给出固定原坐标下的误差下界。二者都不能推出表示长度的同阶下界。还没有得到 $O(m^2)$ 或一般次二次界。本稿未向期刊投稿，也不声称已把求最短表示变成多项式时间问题。
