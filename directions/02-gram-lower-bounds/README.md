[项目首页](../../README.md) · [全部材料与复算文件](files.md)

# 02　整数二次型的近二次长度下界与唯一表示

**Near-quadratic lower bounds and unique Gram representations**

One construction bounds the shortest representation. A stronger construction rules out all inequivalent representations over totally real algebraic integers, even with arbitrarily many rows.

设 $G=A^{\mathsf T}A$，用行数计算矩阵表示长度。这里要证明存在正定 $m$ 阶整数 Gram 矩阵，使长度至少达到 $m^2/(\log m)^2$ 的量级。

| 证明路线 | 当前稿件给出的结论 | 阅读入口 |
| --- | --- | --- |
| 固定行宽 | 对随机样本以高概率排除短表示，得到近二次下界 | [证明](../../research/open-directions/mq-near-quadratic.md) · [PDF](../../papers/mq-degree-growth/mq-degree-growth.pdf) · [审读](../../audits/mq-degree-growth/review.md) |
| 可变行宽 | 控制所有长度的竞争表示，得到所有行子集的唯一性 | [证明](../../research/open-directions/mq-exact-length.md) · [PDF](../../papers/mq-exact-length/mq-exact-length.pdf) · [审读](../../audits/mq-exact-length/review.md) |

第一条路线可独立审读。第二条额外处理随机行数、重复行的重数计数及非有理系数。适用范围为充分大的 $m$，显式常数很小。

## 与其他方向的关系

[03](../03-random-compression/README.md) 的匹配下界用到随机样本的概率结论。[04](../04-specialization/README.md) 和 [05](../05-hereditary-towers/README.md) 的近二次唯一性应用要用到更强的矩阵结论。一般整数二次型的同阶上界仍待解决。

---

研究稿尚待独立同行审读。内部审读和有限计算的范围见[逐文件索引](files.md)。
