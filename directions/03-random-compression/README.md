[项目首页](../../README.md) · [全部材料与复算文件](files.md)

# 03　随机赋号 Gram 矩阵与确定性稀疏压缩

**Random signs and deterministic sparse compression**

For arbitrary supports fixed before independent signs are drawn, the drafts bound the typical integral Gram length uniformly in the number of rows. Separate deterministic estimates apply to block-sparse inputs.

本方向目前有五份中文专题稿。设 $A$ 有 $m$ 列，各行的非零位置预先给定，随后独立均匀取正负号。主稿给出的高概率上界为 $O(m^2/\log^2m)$，误差对支撑和任意有限行数统一。

| 主题 | 稿件 | 相关审读 |
| --- | --- | --- |
| 任意预定支撑与典型最坏长度 | [主定理、第 9 至 11 节](../../research/open-directions/gram-sign-upper.md) | [随机赋号](../../audits/mq-dual-height/sign.md) |
| 有限阶整列独立 | [独立性条件](../../research/open-directions/gram-limited-independence.md) | [复核](../../audits/mq-dual-height/limited.md) |
| 均匀行宽与密度门槛 | [加强上界](../../research/open-directions/gram-uniform-upper.md) | [复核](../../audits/mq-dual-height/uniform.md) |
| 分块稀疏、确定性输入 | [压缩定理](../../research/open-directions/gram-sparse-obstruction.md) | [复核](../../audits/mq-dual-height/sparse.md) |
| 模结构限制 | [能量估计](../../research/open-directions/gram-modular-energy.md) | [综合审读](../../audits/mq-dual-height/review.md) |

上界证明可独立阅读。达到同阶的最坏支撑用到 [02](../02-gram-lower-bounds/README.md) 中的概率下界和条件平均。这里没有对一般确定性矩阵建立相同上界。均匀行宽稿还有额外的分布与密度条件。

---

研究稿尚待独立同行审读。内部审读和有限计算的范围见[逐文件索引](files.md)。
