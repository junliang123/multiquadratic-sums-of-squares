[项目首页](../../README.md) · [全部材料与复算文件](files.md)

# 05　平方自由根式的恢复密度与全部无限子域

**Density of Gram recovery and hereditary constructions**

The first draft counts failures of Gram recovery. The second constructs a single tower in which every infinite subfield contains suitable finite layers, even when the subfield has infinite index.

## 失败率

在 $w\equiv1\pmod4$ 的平方自由数中，固定素因子个数 $t\ge2$，取给定对数幂输入界和充分长的对数幂窗口。恢复失败比例的量级为 $\log\log\log x/\log\log x$，最小素因子过小渐近解释几乎全部失败。统计对象为 Gram 恢复条件。

[密度证明](../../research/open-directions/mq-density-blocks.md) · [英文稿](../../papers/mq-density-blocks/mq-density-blocks.pdf) · [审读](../../audits/mq-density-blocks/review.md)

## 一座塔的所有无限子域

先预给每块的素因子个数，再选取素数构造 $K$，最后任取其无限子域 $E$。对每个二幂 $D\ge2$，可在 $E$ 中反复选出 $D$ 次域，得到 $3D/2$ 项的初等版本。所有子集都在最大实多二次域中保持唯一性。

[选域证明](../../research/open-directions/mq-hereditary.md) · [英文稿](../../papers/mq-hereditary/mq-hereditary.pdf) · [相对恢复](../../audits/mq-hereditary/relative.md) · [拼接](../../audits/mq-hereditary/glue.md)

两条路线共享计数与恢复方法。塔的构造还须处理所有有限子积。充分大次数下的近二次版本另用 [02](../02-gram-lower-bounds/README.md) 的强矩阵定理。初等版本可独立于该矩阵定理阅读。

---

研究稿尚待独立同行审读。内部审读和有限计算的范围见[逐文件索引](files.md)。
