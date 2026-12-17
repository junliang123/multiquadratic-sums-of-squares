[项目首页](../../README.md) · [全部材料与复算文件](files.md)

# 03　整数 Gram 长度上界与稀疏压缩

**Integral Gram length, random signs and sparse compression**

The current draft gives an argument for $g_{\mathbb Z}(m)=O(m^2\log(2m))$ for all representable integral Gram matrices. It uses dual lattice projections and a rounding construction with a variable number of digits. The sharper result for random signs assumes independent signs on prescribed supports. These claims await independent review.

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

最新补注把主列之间允许的整幺模变换纳入证明。它解释了只用常数乘维数作正交化平方长门槛时，逐列常数迹预算的限制。单对数一般上界的证明不依赖补注。[Schur 补复算](../../verification/mq-gram-compression/schur.py) · [计算记录](../../verification/mq-gram-compression/schur.json)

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
