[项目首页](../../README.md) · [全部材料与复算文件](files.md)

# 03　整数 Gram 长度上界与稀疏压缩

**Integral Gram length, random signs and sparse compression**

The current draft gives an argument for $g_{\mathbb Z}(m)=O(m^2\log(2m))$ for all representable integral Gram matrices. It uses dual lattice projections and a rounding construction with a variable number of digits. The sharper result for random signs assumes independent signs on prescribed supports. These claims await independent review.

## 固定中心和精确半径

[中文定理与证明](../../research/open-directions/gram-fixed-template.md) · [English proof](../../research/open-directions/gram-fixed-template-en.md) · [平衡版本](../../research/open-directions/gram-balanced-lift.md) · [审读与有限复算](../../audits/mq-gram-geometry/template.md)

The new reduction concentrates the quadratic length question near one prescribed singular matrix in each dimension. The center has a linear-length representation. For the chosen even base $b$, center and recovery map, the universal entrywise radius $b^2/2$ is exact in the stated range. The argument relies on earlier upper-bound estimates. The general quadratic length bound remains open.

固定 $\delta>0$，令 $b=2\lceil n^{\delta/3}/2\rceil$。只需考察一个固定奇异矩阵附近的可表示正定整数矩阵。中心由重复的三对角块组成，长度为 $(d-1)n$，扩维倍数 $d$ 依赖于 $\delta$。条目偏差至多 $b^2/2$，当 $0<\delta<3$ 时给定还原方式确实需要这个半径。取等的输入本身只需 $n$ 行。此处证明了归约的半径下界，一般二次长度上界仍然开放。

| 允许更换表示后的问题 | 结论及适用范围 |
| --- | --- |
| [可原样保留多少行](../../research/open-directions/gram-row-retention.md) | 对均匀取自整数区间 $[-m,m]$ 的 $m^2$ 行、$m$ 列随机输入，允许扩到 $4m$ 列和二次高度，最优保留量以高概率为 $\Theta(m^{4/3})$。 |
| [两行正交变换需要多少层](../../research/open-directions/gram-mixing-obstruction.md) | 同一随机模型下，允许任意配对、排列与变号，最少层数以高概率为 $\Theta(m)$。 |
| [投影保留的代价](../../research/open-directions/gram-projection-density.md) | 构造一族有 $\Theta(m^2\log m)$ 行的表示，每个非零投影都要保留正比例原行，同一个 Gram 仍有线性行数的表示。 |

## 一般确定性上界

[五页英文稿](../../papers/mq-gram-compression/mq-gram-compression.pdf) · [TeX](../../papers/mq-gram-compression/main.tex) · [中文证明](../../research/open-directions/gram-adaptive-upper.md) · [审读与五套复算](../../audits/mq-gram-compression/review.md)

给定任意有限行、$m$ 列的整数矩阵 $A$，能用多少行整数矩阵 $B$ 实现 $B^{\mathsf T}B=A^{\mathsf T}A$？英文稿定理 2 给出的候选界为

$$
 g_{\mathbb Z}(m)\le65536m^2\lceil\log_2(2m)\rceil .
$$

该界允许奇异输入，对原行数和条目大小没有限制。定理 1 另给出在最小值足够大时保证可表示的条件。两项结论都没有运行时间保证。

上界证明可独立阅读。若[第二篇的下界](../../research/open-directions/mq-near-quadratic.md)也成立，两者合起来给出 $g_{\mathbb Z}(m)=m^{2+o(1)}$，上下界之比至多为常数乘 $\log^3(2m)$。精确增长阶仍待确定。

| 主题 | 内容 |
| --- | --- |
| [逐行取整](../../audits/mq-gram-compression/adaptive.md) | 四维稠密例的三个尺度，逐步核对势、误差与原 Gram。 |
| [初稿](../../research/open-directions/gram-polynomial-upper.md)与[复审](../../audits/mq-gram-compression/independent.md) | 保留按整块控制误差的双对数方案，可与新版逐行估计对照。 |
| [单主元](../../audits/mq-gram-compression/obstruction.md)与[正交主元块](../../research/open-directions/gram-block-obstruction.md) | 固定原坐标时的取整代价下界。无法由此推出表示长度的相应下界。 |
| [归一化损失](../../research/open-directions/gram-normalized-obstruction.md)与[审读](../../audits/mq-gram-compression/normalized.md) | 对所有逆序对偶逐投影最短基，连续多个主元的平均归一化误差迹有时至少为对数阶。例子本身有线性行数表示。 |
| [线性码分组](../../research/open-directions/gram-coded-sparse.md)与[审读](../../audits/mq-gram-compression/codes.md) | 分块稀疏且系数多项式有界时，在固定块数和次线性块长条件下取得幂次节省。 |

归一化损失补注把主列之间允许的整幺模变换纳入证明。它解释了只用常数乘维数作正交化平方长门槛时，逐列常数迹预算的限制。单对数一般上界的证明不依赖补注。[Schur 补复算](../../verification/mq-gram-compression/schur.py) · [计算记录](../../verification/mq-gram-compression/schur.json)

## 能否去掉最后一个对数因子

[四页英文补稿](../../papers/mq-gram-graded/mq-gram-graded.pdf) · [TeX](../../papers/mq-gram-graded/main.tex) · [中文归约证明](../../research/open-directions/gram-polynomial-reduction.md) · [复核与五套核验](../../audits/mq-gram-graded/review.md)

Let $B(n,H)$ be the maximum finite integral Gram length in dimensions at most $n$ over positive definite inputs with entries bounded by $H$ in absolute value. Using both theorems from the first draft, the companion note reduces the general quadratic bound problem to polynomially bounded entries.

$$
 g_{\mathbb Z}(m)\le B(21m,(21m)^{11})+O(m\log(2m)).
$$

因此，如果两篇上界稿的推导都成立，要证一般二次界，只需对条目绝对值至多为阶数十一次幂的可表示正定整矩阵证明二次界。阶数依然可以任意大，**一般二次界仍待证明**。

### 按位拆列与近二次高度

[中文证明](../../research/open-directions/gram-digit-reduction.md) · [English note](../../research/open-directions/gram-digits-en.md) · [分组保护行](../../research/open-directions/gram-reserve-sharing.md) · [两套复算及审读](../../audits/mq-gram-graded/digits.md)

The digit lifting lemma reduces the required height further. Assuming the estimates above, fix any $\varepsilon>0$ and an integer $d>9/\varepsilon$. Set $n=21dm$. For all sufficiently large $m$,

$$
g_{\mathbb Z}(m)\le B(n,n^{2+\varepsilon})+O(m\log(2m)).
$$

对任意固定的 $\varepsilon>0$，只要处理最大对角元至多为 $n^{2+\varepsilon}$ 的可表示正定整数输入，就足以解决一般二次长度问题。维数增幅依赖于 $\varepsilon$。计数下界表明，若要求逐行还原原始矩阵，固定倍数扩维无法统一达到二次高度。允许换成同一 Gram 的其他表示时，端点仍然开放。

| 进一步的问题 | 本轮得到的条件或限制 |
| --- | --- |
| [何时无需先给表示](../../research/open-directions/gram-graded-barrier.md) | 从第 2 列起，只要求第 $j$ 列的正交化平方长达到 $65536j\lceil\log_2(2m)\rceil$。 |
| [如何使用列高与商格](../../research/open-directions/gram-height-entropy.md) | 若某个整基的每个正交化平方长均为 $O(m\log m)$，可把行数上界改进到 $O(m^2\log\log m)$。 |
| [少数方向能否任意大](../../research/open-directions/gram-kernel-extension.md) | 若除 $O(m/\log m)$ 个方向以外的独立整列满足文稿中的对数和条件 $E=O(m)$，可得二次上界。 |
| [预定配对的限制](../../research/open-directions/gram-entropy-obstruction.md) | 同一份输入可能使多套事先指定的配对都失败，但用其他方法可大幅压缩。 |

## 随机赋号及其他特殊输入

设 $A$ 有 $m$ 列，各行的非零位置预先给定，随后独立均匀取正负号。随机赋号稿给出的高概率上界为 $O(m^2/\log^2m)$，误差对支撑和任意有限行数统一。

| 主题 | 稿件 | 相关审读 |
| --- | --- | --- |
| 任意预定支撑与典型最坏长度 | [主定理、第 9 至 11 节](../../research/open-directions/gram-sign-upper.md) | [随机赋号](../../audits/mq-dual-height/sign.md) |
| 有限阶整列独立 | [独立性条件](../../research/open-directions/gram-limited-independence.md) | [复核](../../audits/mq-dual-height/limited.md) |
| 均匀行宽与密度门槛 | [加强上界](../../research/open-directions/gram-uniform-upper.md) | [复核](../../audits/mq-dual-height/uniform.md) |
| 分块稀疏、确定性输入 | [压缩定理](../../research/open-directions/gram-sparse-obstruction.md) | [复核](../../audits/mq-dual-height/sparse.md) |
| 模结构限制 | [能量估计](../../research/open-directions/gram-modular-energy.md) | [综合审读](../../audits/mq-dual-height/review.md) |

随机赋号模型中，达到同阶的最坏支撑用到 [02](../02-gram-lower-bounds/README.md) 中的概率下界和条件平均。将该界推广到一般确定性矩阵仍是开放问题。均匀行宽稿还有额外的分布与密度条件。

---

研究稿尚待独立同行审读。内部审读和有限计算的范围见[逐文件索引](files.md)。
