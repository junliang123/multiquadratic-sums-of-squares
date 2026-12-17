# 第三篇的分列门槛、计数与高度归约复核

2026 年 12 月 17 日。研究对象为可用整数行表示的正定整数 Gram 矩阵。五篇研究笔记同属第三篇。校核来自同一模型家族，可能有相关错误。原有两条输入和本轮证明都没有独立同行审阅或形式化认证。以下区分无条件于输入高度的归约、带额外数学假设的特例和方法限制。这里未进行新的全球优先权调查。

## 1. 依赖与范围

| 稿件 | 主要结论 | 核心输入 |
| --- | --- | --- |
| [多项式高度归约](../../research/open-directions/gram-polynomial-reduction.md) · [英文源码](../../papers/mq-gram-graded/main.tex) | 一般二次上界等价于只对条目至多为阶数十一次幂的可表示正定输入证明二次上界。 | 上一版定理 A+ 和 B+、截取、保护行、两次无偏取整。无需本轮带号配对上界。 |
| [分列门槛](../../research/open-directions/gram-graded-barrier.md) | 从第二列起有 $h_j^2\ge65536j\lceil\log_2(2m)\rceil$ 即可构造至多 $24m\lceil\log_2(2m)\rceil$ 行。 | 原坐标的 Schur 补、进位映射和分段行列式估计。不预设已有表示。 |
| [正交化长度与商格计数](../../research/open-directions/gram-height-entropy.md) | 上三角归一化后按 $\log^+(h_i h_j/m)$ 收费，允许事先指定任意保护行。 | 交叉项相消、二阶矩、高斯求和及投影降秩。无需一般上界的取整过程。 |
| [核格延拓](../../research/open-directions/gram-kernel-extension.md) | 只给一组低高度列时，未控制的 $b$ 个方向产生 $O(mb\log(2m))$ 附加项。 | 上一版 A+、B+，带号分组、保护行修正。 |
| [计数的界限](../../research/open-directions/gram-entropy-obstruction.md) | 任意固定套数的事先配对，可能在 $\Theta(m^2\log\log m)$ 行时都检不出相消。 | 三值无关模板、着色及 Sylvester 矩阵。例子有更短的表示。 |

上一版的两项输入见[单对数稿](../../research/open-directions/gram-adaptive-upper.md)。归约先用 B+ 将原表示行数控制在 $O(m^2\log m)$ 内，再用 A+ 完成缺少的正定整数尾块。没有在中间用到待证的 $O(m^2)$。取 $\alpha=3/4$ 时 $\nu=19$，所以 $21>1+\nu$。系数上界为 $21m^{10.5}\lceil\log_2(2m)\rceil^8$，对充分大的 $m$ 可放宽至 $(21m)^{11}$。这并没有把所有维数的问题变成一次固定规模的穷举。

## 2. 重点反查

**归约。** 核格的截取可能引入额外维数。若假定一次性增加超过常数乘 $m$ 个方向，先在投影独立的坐标子集中限制核格，再用余体积比较即可导出矛盾。此处只用首次超界前的余体积估计，避免循环。详见[截取与端点](cutoff.md)。保护行之外允许任意表示，但按行删减后可能降秩，须在剩余列生成格中取基。饱和的原基 $X$ 保证 $X^{\mathsf T}$ 整满射，新的 $X'$ 无须饱和。第一轮无偏取整控制原子空间中的分量，第二轮在其正交补中作逐步条件取整。二者的混合二阶矩为零。最近整数一般不能直接给出同一预算。见[提升复核](reduction.md)。由非零像的最小值不能直接推出最小奇异值，必须按单位上三角因子依次选取修正目标。见[延拓复核](extension.md)。

**分列门槛。** 旧逆序对偶基中首个投影非零的向量编号至多为当前步号。更早的旧向量全在已选空间中，正交补投影不会比旧正交化长度更长。非降门槛在取新基后仍成立。第一列只要求正整数平方长，实际主元为 1 时一行处理。逐步取整时把首坐标从误差空间删除，每个增量只支撑于当前尾部。设更新前余量为 $X$，更新后扣除新误差之前为 $C=X+\delta P$。恒等式

$$
 X^{-1}-C^{-1}=C^{-1}(C-X)C^{-1}+C^{-1}(C-X)X^{-1}(C-X)C^{-1}
$$

给出所需的迹差。$P$ 和 $X$ 不必交换。$128 T_j\le p_j/4$ 和初值 $p_j/4$ 合在一起正好保证第 $j$ 列最终不超过 $p_j/2$。进位数由两种位数上界中较小者确定，在实际主元给定前即可按 $h_j$ 安排。

**计数与反例。** 预定匹配关系和自适应选取匹配有不同量词。对每一个预定的有限匹配族，存在避开其中所有碰撞的输入。不能把它改写为存在同一个输入避开所有匹配。完整模板可以换配对压缩，也可以用矩形直接构造更短的表示。见[计数复核](entropy.md)与[模板复核](obstruction.md)。

## 3. 实际核验

在仓库根目录用 Python 3.10 或以上版本运行。脚本只依赖标准库。移除参数时重新生成同名 JSON，检查模式逐字节比较。

~~~sh
python verification/mq-gram-graded/graded.py --check
python verification/mq-gram-graded/entropy.py --check
python verification/mq-gram-graded/extension.py --check
python verification/mq-gram-graded/obstruction.py --check
python verification/mq-gram-graded/reduction.py --check
~~~

- [分列门槛](../../verification/mq-gram-graded/graded.json)使用 3 至 6 维的五组原始整数矩阵，含第一主元为 1 的例子及两次进位底数由 2 转为 3 的情形。共 326 次更新，其中 261 次非零，269 次投影与原余量不交换，5 次选择非最近整数。逐步验证势递减与真实余阵，恢复行数分别为 22、35、51、36 和 68。测试基正交化平方长非降，逆序对偶基确为逐投影最短，未在一般输入上搜索格基。
- [计数](../../verification/mq-gram-graded/entropy.json)枚举 2137 个配对，另验带保护行合并、组大小限制和三个非饱和降秩例。
- [延拓](../../verification/mq-gram-graded/extension.json)在有大剪切的整数表示上检验两次交叉修正和尾部拼接，11 行变为 9 行。
- [预定配对](../../verification/mq-gram-graded/obstruction.json)的 16 行例中固定配对有 256 个不同子集和，改配后为 255 个。有一例把 320 行经 Sylvester 构造降为 59 行。
- [任意替换的整数提升](../../verification/mq-gram-graded/reduction.json)逐项枚举 16 个首轮分支和 93 条联合路径。另用 9 行例检查直接改为最近整数的失败。

这些计算不能验证任意维数的极值。仍需优先审查核心输入、辅助维数的统一性和饱和格基的使用。对系数至多为阶数十一次幂的全部矩阵，目前仍没有一般二次上界。
