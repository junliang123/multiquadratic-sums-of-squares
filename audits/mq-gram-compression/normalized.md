# 正交主列的归一化迹障碍复核

项目内 AI 复核，尚待独立同行评议与形式化核验。对象为[归一化补稿](../../research/open-directions/gram-normalized-obstruction.md)，输入为[正交块命题](../../research/open-directions/gram-block-obstruction.md)与[逐行更新的进位恒等式](../../research/open-directions/gram-adaptive-upper.md)。取正整数 $b,t$ 和 $Q\ge1$，要求 $d=Qt$ 为整数，$d\ge2^{16}$，$D=\log_2 d$，$t\ge32bD$。以下只需正交块命题的全块情形。

## 1. 完成与常数

进位底数取 $2$，$p=2^{r-1}$，$x_u=p$。将输入向量删去第 $u$ 位后记为 $v_*$，则 $(I-f_ux^{\mathsf T}/p)v$ 的其余坐标为 $v_*$，第 $u$ 位为 $-x_*^{\mathsf T}v_*/p$。故首块算子范数平方至多 $d/p^2<16/3$，次块范数至多 $3$。横拼后范数平方小于 $16$，对 $b$ 个不交行段用块对角拼接仍成立。

误差行共 $b(2r+3)\le b(D+5)\le t$。尾部不作三角变换，每行先定权 $W$，逐位上下取整的零均值凸组合给出 $\epsilon W\epsilon^{\mathsf T}\le\operatorname{tr}W/4$ 的一种选择。沿用逆迹势，空间维数和步数预算均为 $t$，初始屏障 $1/4$，增量 $1/(4t)$，故 $\operatorname{tr}W\le8t$。对 $J=\epsilon^{\mathsf T}\epsilon/(8t)$ 得 $\operatorname{tr}(WJ)\le1/4$，足以逐行更新。校正目标可依赖先前取整。于是误差行叠成的 $E$ 满足 $\|E\|_{\rm op}^2\le4t$，该次实现的 $Z=PE$ 满足 $\|Z\|_{\rm op}^2\le64t$。追加 $cI_t$ 后

$$
64dI\preceq S=c^2 I+Z^{\mathsf T}Z\preceq(81d+64t)I\preceq145dI.
$$

归一化损失 $S^{-1/2}Z^{\mathsf T}ZS^{-1/2}$ 的最大特征值至多 $64t/(64t+c^2)\le1/2$。由 $\operatorname{rank}Z\le b(r+4)$，其迹至多 $b(D/2+5)/2$。这里的损失只计追加行之前的实现。

## 2. 对偶选基与合同

写原格基为上三角块矩阵 $R=\left(\begin{smallmatrix}\sqrt d I_b&G_0/\sqrt d\\0&R_2\end{smallmatrix}\right)$，其中 $R_2^{\mathsf T}R_2=S$。对偶格 $R^{-\mathsf T}\mathbb Z^{b+t}$ 在前 $b$ 维空间的投影恰为 $d^{-1/2}\mathbb Z^b$。投影核由 $(0,R_2^{-\mathsf T}e_j)$ 生成，每个长至多 $1/(8\sqrt d)$。逐投影最短基尚未选足 $t$ 个核向量时，至少一个核生成元仍有非零投影，而任何核外向量的投影长至少 $1/\sqrt d$。故对偶先选满核空间。其余投影格为正交等长格，每一步只能选带号坐标轴。提升所加的已选分量不必为零，但在最后 $b$ 个对偶向量的主空间分量中只形成三角剪切。对等长正交格，最短投影的提升**可以加上先前主轴的整数倍**，故若不要求大小约化，逆序对偶的原格前 $b$ 列一般仅保证与原主列相差整幺模变换。例如 $b=2$ 时，依次提升为 $e_1/\sqrt d$ 与 $(e_2+e_1)/\sqrt d$ 仍满足最短投影条件，逆序对偶给出 $\sqrt d\,e_2$ 与 $\sqrt d\,(e_1-e_2)$。若作标准大小约化，整数剪切系数均被约成零，才必为带号置换。$b=1$ 无此区别。

不论哪一种约定，原格换基均为 $\left(\begin{smallmatrix}U&B\\0&V\end{smallmatrix}\right)$，$U,V$ 整幺模。逆变换把任意首块整数实现拉回原坐标。最小范数解是向主列空间的正交投影，故正交残差变成 $ZV$，实 Schur 补变成 $V^{\mathsf T}SV$。归一化迹不变。由正交块命题和 $S\preceq145dI$，任意首块实现的归一化迹大于 $bD/(512\cdot145Q)$。完整表示中只保留首块非零的 $a$ 行时，损失矩阵半正定且至多为 $I$，秩至多 $a-b$，故 $a$ 至少为 $b$ 加上上述下界。

## 3. 逐列与整块

首 $b$ 步实际输出可拼成首块实现，设其误差为 $Z$。尾余阵为 $S-Z^{\mathsf T}Z$。按主稿的原坐标恒等式，它又是 $R^{\mathsf T}(I-F)R$ 的首块 Schur 补。消去上三角的前块后，以 $R_2$ 归一化得到损失

$$
F_{22}+F_{21}(I-F_{11})^{-1}F_{12}.
$$

当 $0\preceq F\prec I$ 时，$F^2\preceq F$ 的首块给出 $F_{12}F_{21}\preceq F_{11}-F_{11}^2$。乘正定权 $(I-F_{11})^{-1}$ 取迹，第二项的迹至多为 $\operatorname{tr}F_{11}$。故整块损失的迹至多为 $\operatorname{tr}F$。$b=1$ 时首列误差补零，$F_{11}=F_{12}=0$，两迹相等。

这限制指定首块和上述选基规则下的归一化迹。它没有推出一般长度的超二次下界，也没有排除其他主元次序或不同的全局误差控制。

## 4. 有限复算

[脚本](../../verification/mq-gram-compression/schur.py)与[运行记录](../../verification/mq-gram-compression/schur.json)包含 30 组有理数 Schur 计算、18 次分块换基与 6 组整数部分表示，支撑不等式三组取等、三组严格。在仓库根目录运行下列命令可逐字节核对。该测试未枚举所有基或所有整数目标表。

~~~sh
python verification/mq-gram-compression/schur.py --check
~~~
