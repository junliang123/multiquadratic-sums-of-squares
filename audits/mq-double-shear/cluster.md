# 短方向斜率聚集时的相对误差闭合

2026 年 12 月 17 日。项目内 AI 辅助推导和核查。[主稿](../../research/open-directions/mq-double-shear.md) · [三格稿](../../research/open-directions/mq-three-lattices.md) · [取整轨道证明](../mq-three-lattices/orbit.md) · [核验脚本](../../verification/mq-double-shear/cluster.py) · [计算记录](../../verification/mq-double-shear/cluster.json)

本篇审查主稿最后一次剪切中的局部论证。把能否选到这样的窗口与下面的引理分开。假定新格已经固定，按三格稿第 3 至 5 节取得有界基、共同共轭行空间及同色轨道。在这个设定中，短方向斜率的直径趋于零就能排除满段，无须限制方向数为一或二。尚未作外部同行评审或形式化验证。

## 1. 输入和结论

记 $U_t=\left(\begin{smallmatrix}1&t\\0&1\end{smallmatrix}\right)$，$\mathcal A_P(C)=PCP^{\mathsf T}$，$e_1,e_2$ 是两个坐标列。下标 $i$ 标记满段。格数固定，分组后有界基组记作 $\mathcal J$，且
$$
 P_{j,i}\longrightarrow B_j=
 \begin{pmatrix}h_j&g_j\\0&1/h_j\end{pmatrix},
 \qquad h_j>0,\qquad D_j=P_{j,i}B_j^{-1},\qquad
 \det D_j=1,\quad (D_j)_{21}\ne0 .
$$
末项是有限阶段的条件。若格中非零水平向量的最短长度趋于无穷，则有界基的第一列最终不可能水平。

取 $\alpha_j=h_j^{-2}$，$n_j(k)=\lfloor k\alpha_j\rfloor$。在已选无限同色集 $\mathcal K$ 中，每个固定位置 $k$ 在充分晚的段内都有一份实际见证。按三格稿的取法令
$$
 Y=(H,(C'_j)_{j\in\mathcal J}),\qquad
 C'_j=\mathcal A_{U_{-n_j(k)}} C_j,\qquad
 X=\mathcal A_{U_k}H,\qquad G_j=\mathcal A_{B_jU_{n_j(k)}}C'_j .
$$
每份见证的所有同步共轭行张成同一实空间 $V$。行坐标是全实代数整数，绝对共轭有共同界。对于实际共轭行，$H,C'_j$ 均半正定，$H_{22}>0$。可从已选子列的任意充分晚处同时取到任意预先固定的有限个位置。

对任意 $Y\in V$，三格稿式 (8) 给出
$$
             f=X_{22}=\sum_j (G_j)_{22}.                      \tag{1}
$$
这里的 $B_j$ 已经取极限，$D_j$ 则保留第 $i$ 段的实际值。定义
$$
 F_i(t;k,Y)=\mathcal A_{U_t}X-
           \sum_j\mathcal A_{D_j U_t}G_j .                     \tag{2}
$$
在每个固定位置、充分晚的段和所选见证的每个共轭上，$F_i(0;k,Y)$ 是短方向外积的非负组合。设这些方向可写成 $p_s=(s,1)^{\mathsf T}$，斜率集为 $\mathcal S_i$，直径
$$
           \delta_i=\max_{r,s\in\mathcal S_i}|r-s|\longrightarrow0 .
$$
空集时置 $\delta_i=0$，余项恒为零。三格稿中短方向的斜率绝对值趋于无穷用于得到 (1)。下文一旦有 (1)，估计常数就与各斜率的绝对大小无关。

**引理。** 满足上述条件及三格稿第 5 节取整轨道延拓性质的满段序列不存在。

双剪切中应先选第一参数并固定旋转后的格，再把第二参数当作 (2) 所依赖的单参数位置。例如 $L=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ 且 $Z'=A-tR_0$ 时，$L(R_0,A)^{\mathsf T}=(A,-R_0)^{\mathsf T}=U_{-t}(Z',-R_0)^{\mathsf T}$。若最后才对 (2) 整体作一般线性换坐标，换坐标矩阵可能不与 $U_t$ 交换，下文的系数计算需要重新论证。

## 2. 固定有限点并控制两个系数

令 $\mathfrak m(k,n)$ 为 $k,n$ 所有二次以下单项式组成的行，包含常数项。先取有限集 $K_0\subseteq\mathcal K$，使相应评价行构成全部同色评价行所在空间的一组基。再取 $k_1,k_2\in\mathcal K$，使每个 $j$ 的 $n_j(k_1)\ne n_j(k_2)$。由于 $\alpha_j>0$ 且指标有限，取足够远的两点即可。记 $K_*=K_0\cup\{k_1,k_2\}$。这些点固定后才令 $i$ 充分大。

每点只取前述已稳定颜色的见证，记它的同步共轭行集为 $\mathcal Y_{i,k}$。令
$$
 M_i=\max_{k\in K_*,\,Y\in\mathcal Y_{i,k}}(F_i(0;k,Y))_{22}\ \ge0 .
$$
这是有限个数的最大值。对每段取任意一条短方向的斜率 $r=r_i$，无短方向则取 $r=0$。令 $n_r=(1,-r)$ 为行向量。在上述实际行上写 $F_i(0)=\sum_s \lambda_s p_s p_s^{\mathsf T}$，其中 $\lambda_s\ge0$，$\sum_s\lambda_s=(F_i(0))_{22}$。于是
$$
 |n_rF_i(0)e_2|\le\delta_i M_i,\qquad
 |n_rF_i(0)n_r^{\mathsf T}|\le\delta_i^2 M_i .                \tag{3}
$$
同一段内的 $r$ 固定，不随位置或见证而变。

**行换基。** 令 $d=\dim V$，行坐标绝对值界为 $B\ge1$。在每个基点 $k_0\in K_0$ 选 $d$ 个独立共轭行和一个非零 $d$ 阶子式。子式为非零代数整数，故在某个共轭下绝对值至少为一。在有限正规闭包中同时对这些行施该自同构，仍是该基点的实际共轭行。由余子式界，$V$ 内坐标绝对值至多 $B$ 的任一行都是这些行的线性组合，系数绝对值之和至多 $d\cdot d! B^d$。这里取共轭只为选行，不对带任意实系数的表达式作用自同构。因 (2) 关于 $Y$ 线性，(3) 可在每个基点转给任一上述有界行，右侧同乘一个固定常数。

**评价行换基。** 记
$$
 \Phi_i(k,n;Y)=\mathcal A_{U_k}H-
             \sum_j\mathcal A_{P_{j,i}U_{n_j}}C'_j .
$$
由于 $B_jU_{t\alpha_j}=U_t B_j$，有精确等式
$$
        F_i(t;k,Y)=\Phi_i(k+t,n(k)+t\alpha;Y).                 \tag{4}
$$
右侧沿实直线移动，没有重新取整。由[轨道证明式 (6)](../mq-three-lattices/orbit.md)，对每个 $k\in K_*$，$\mathfrak m(k+t,n(k)+t\alpha)$ 在全部实 $t$ 下均属于所选基行的张成空间。因此取其一次或二次系数，仍为这些基行的线性组合。也可取 $t=-1,0,1$ 作中心差分直接得到。组合系数只由固定的评价行、$\alpha$ 及所求位置决定。有限多个位置可取共同上界。

对固定的 $Y\in\mathcal Y_{i,k}$，先在各基点按行换基估计，再用 (4) 提取系数。即使 $n_r$ 很大，它在同一段中也只作为同一个多项式的系数出现。由此得到
$$
 \begin{split}
 \epsilon_1&=[t^2]\,n_r F_i(t;k,Y)n_r^{\mathsf T},
      &|\epsilon_1|&\le C_2\delta_i^2 M_i,\\
 \epsilon_2&=[t]\,n_r F_i(t;k,Y)e_2,
      &|\epsilon_2|&\le C_1\delta_i M_i .                       \tag{5}
 \end{split}
$$
常数 $C_1,C_2$ 独立于 $i,r,M_i$。本步只对有限评价行的线性组合估计误差，没有延拓半正定性，也没有要求每个 $Y\in V$ 都能实现为见证。

## 3. 吸收误差与两点矛盾

以下在 $K_*$ 的每个实际位置及所选的各个共轭行上计算。简记 $F_i(t;k,Y)=F(t)$，令
$$
 a_j=n_rD_j,\qquad q_j=e_2^{\mathsf T}D_j,\qquad
 \nu_j=a_je_1,\qquad z_j=q_je_1,\qquad f_j=(G_j)_{22}.
$$
由 $\det D_j=1$，有
$$
                    \nu_j q_j-z_j a_j=e_2^{\mathsf T}.          \tag{6}
$$
在 (2) 中比较 (5) 的两个系数，得到
$$
 \sum_j\nu_j^2 f_j=f-\epsilon_1,\qquad
 \sum_j(\nu_j q_j+z_j a_j)G_j e_2=f-\epsilon_2 .
$$
将 (6) 右乘 $G_j e_2$ 并求和，结合 (1)，第二式给出
$2\sum_j\nu_j q_jG_j e_2=2f-\epsilon_2$。故
$$
 \begin{aligned}
 0&\le\sum_j(q_j-\nu_j e_2^{\mathsf T})G_j
                       (q_j-\nu_j e_2^{\mathsf T})^{\mathsf T}\\
  &=(f-F_{22}(0))-(2f-\epsilon_2)+(f-\epsilon_1)\\
  &=-F_{22}(0)+\epsilon_2-\epsilon_1 .                         \tag{7}
 \end{aligned}
$$
在达到 $M_i$ 的实际行上用 (5)，可得
$$
                      M_i\le (C_1\delta_i+C_2\delta_i^2) M_i .
$$
括号内最终严格小于一，所以每个充分晚的段都有 $M_i=0$。这个论证不需要为正的 $M_i$ 建立与域次数无关的下界。

现对 $K_*$ 内全部所选共轭行应用 (7)。两项误差都为零，每个半正定二次型逐项取零。半正定矩阵把二次型零向量映到零向量，所以对每个 $j$ 有
$$
 z_j(G_j)_{12}+\big((D_j)_{22}-\nu_j\big)(G_j)_{22}=0 .        \tag{8}
$$
这是行变量的线性式，故在各个实际位置都对整个 $V$ 成立。对同一段的同一 $Y\in V$ 有
$$
 (G_j)_{12}=(C'_j)_{12}+(n_j(k)+g_j/h_j)(C'_j)_{22},
 \qquad (G_j)_{22}=(C'_j)_{22}/h_j^2 .
$$
把 $k_1,k_2$ 的 (8) 相减得到
$$
        z_j\big(n_j(k_1)-n_j(k_2)\big)(C'_j)_{22}=0 .
$$
因 $z_j\ne0$ 且括号非零，所有 $(C'_j)_{22}$ 在 $V$ 上恒为零。由 (1) 得 $H_{22}=0$，与实际见证矛盾。若有界基组为空，(1) 已直接给出矛盾。

## 4. 有限核验的范围

[脚本](../../verification/mq-double-shear/cluster.py)用 Python 3.10 及以上标准库，无参数重建[记录](../../verification/mq-double-shear/cluster.json)，带 `--check` 复算并逐字节比较。记录含脚本原始字节的 SHA-256。计算分两组进行。

* **矩阵恒等式。** 四种参考斜率、一至七块中的四种块数和十二组参数，共 192 次。各 $D_j$ 行列式为一，各 $G_j$ 半正定，$X_{22}=\sum f_j$。直接在 $t=-1,0,1$ 取差分，比较 (6)、两项系数及 (7)。其中 144 次 $F_{22}(0)>0$。另取九组秩一数据核对 (8) 中的两点作差。这里没有假设余项来自聚集的短方向。
* **评价与误差界。** 固定 $\alpha=(1/2,2/3)$，分别取步长六和一的前 24 个位置。二次以下评价行秩分别为三和九。各点用共轭行 $(u,\pm v\sqrt2)$，其中 $u\ge3$，$1\le v\le2$。用三条斜率 $r,r+\delta/3,r+\delta$ 构造正余项，权重关于共轭行线性且关于评价变量次数至多二。分别直接提取系数和用基点换行换基，核对 144 次，两种计算均在 $\mathbb Q(\sqrt2)$ 中精确完成。三档中心、直径和权重尺度下，步长六的 $(C_1,C_2)$ 均为 $(8/9,2/27)$，步长一的均为 $(29/12,3/8)$。所有样本均有 $C_1\delta+C_2\delta^2<1$。这些人造余项没有附加 (1)、(2) 的矩阵分解条件。

两组分别核对配方和相对误差估计。有限计算不证明无限同色集、窗口选择、平方表示转移或本引理的渐近结论。
