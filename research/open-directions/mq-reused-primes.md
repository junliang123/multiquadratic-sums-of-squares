# 按将来还会用到的素数选择主层

2026 年 12 月 17 日。项目内 AI 辅助研究稿。本文使用[线性增长稿第 2 节的局部运算](../../papers/mq-balanced-gaps/main.tex)和[近二次唯一 Gram 输入](mq-exact-length.md)。没有假设线性增长定理的整体结论。各层的新增素数积可以相对旧总积小于任意固定正幂。关键在于哪些旧素数还能进入后面的列分母。[例子](mq-reuse-examples.md) · [审读](../../audits/mq-balanced-gaps/review.md)

## 1. 两个独立的数量

设 $K=\mathbb Q(\sqrt{w_i}:i\ge1)$ 是无限实多二次域，生成字用正平方自由数表示。令 $Q_0=1,P_i=w_i/\gcd(w_i,Q_{i-1}), Q_i=Q_{i-1}P_i$。用 $\oplus$ 表示素数集合的对称差，$1$ 为空字。置
$$
 H_i=\prod_{\substack{p\mid P_i\\ \exists j>i:\ p\mid w_j}}p,\qquad
 C_i=\prod_{v\le i}H_v,\qquad
 \Phi_i=P_i/C_i .
$$

$C_i$ 会记住已经停止使用的旧素数。如此定义是为了让 $C_k/C_i$ 正好计量从第 $i+1$ 到第 $k$ 层的全部可能损失。它不等于截至第 $i$ 层仍有可能出现的素数之积。另设
$$
 R_i=\max_{z\in\{1\}\cup\{w_j:j>i\}}
       \gcd(z,Q_{i-1})\ \gcd(z\oplus w_i,Q_{i-1}).
$$
每个最大值只涉及有限多个素数支撑。记 $W_i=w_i/P_i$，$a=\gcd(z,Q_{i-1})$，则
$$
 a\,\gcd(z\oplus w_i,Q_{i-1})
    =W_i\left(\frac a{\gcd(a,W_i)}\right)^2 .
\tag{1}
$$
所以只把 $z$ 在 $W_i$ 以外的旧投影计两次。用两个独立最大值估计这个乘积可能损失很大。

**定理。** 若 $\Phi_i\to\infty$，且在下标集合
$$
 \mathcal L=\{i:\Phi_i\le\Phi_v\text{ 对每个 }v>i\}
$$
中有无穷子列沿其 $R_i/P_i\to0$，则[线性增长稿](mq-balanced-gaps.md)的全部结论成立，仍取输入宽度 $m=D/2$。特别地，条件
$$
              P_i/C_i\to\infty,\qquad R_i=o(P_i)
\tag{2}
$$
足够。没有要求 $\Phi_i$ 单调，也不要求这些极限有固定的幂次余量。

这里任给 $[K:K_*]<\infty$ 的子域及全实代数域 $B$，要求 $B$ 各有限子域在所有塔中奇素数处不分歧。每个充分大的二幂 $D$ 都有无穷多个可选的 $D$ 次域 $F\subseteq K_*$，各有 $n\gg D^2/\log^2D$ 个非零整元。全部行子集的平方和在 $\mathcal O_{BK}$ 上仍有唯一表示，忽略换序、变号和零项。最短长度等于子集大小，迹互异，任意非空差积完全正规。近二次数量依赖项目原矩阵稿，未获独立同行审查或形式化验证。

## 2. 证明

先按[英文稿第 2 节](../../papers/mq-balanced-gaps/main.tex)用有限前缀修正以后的字，使其奇、模四余一且根式在 $K_*$ 中。**此处不再对其余早块作取补。** 修正只涉及固定前缀的素数，既不改变后面的 $P_i$，也不改变后面的 $H_i$。重新定义 $C_i$ 后，它对充分大的 $i$ 只差同一个固定正倍数，故 $\mathcal L$ 在尾部不变。$R_i$ 至多相差固定倍数，因每个旧投影仅在固定素数上变化。这验证了假设的保持。由 $\Phi_i\to\infty$，每个尾部都能取到最小值，$\mathcal L$ 无穷。

取 $D=2^b$，按英文稿第 1 节取 $m=D/2$ 列并统一换列。用 $N_0$ 表示所有子集的平方列范数上界。从 $\mathcal L$ 取足够大的起点 $r$，使 $Q_r\ge100D$，$4N_0<\Phi_r$，$N_0\le Q_r^3$。从定理所给的无穷子列中逐次取 $b$ 个主层。给定上一个下标 $l$（首次为 $r$），先按字在 $Q_l$ 上的投影保留一个无穷同色类，再从中选择 $i>l$，令 $q=Q_l,\ Q=Q_{i-1},\ P=P_i$，要求
$$
 Q\ge q^{1000},\qquad
 16q^{15}\left(\sqrt{R_i/P}+1/\Phi_i\right)<1 .
\tag{3}
$$
每次 $q$ 已固定，故选择可行。以后的细化只在留下的类中进行。

列用尚未合并的主层子集 $J$ 编号，类型为 $S(J)=\bigoplus_{j\in J}w_j$。令 $M_l(S)=\gcd(S,Q_l)$，类型要求 $M_l(S)x^2$ 对每个条目 $x$ 整。初始时原列放在偶位置，每列复制一次到奇位置。因为主字在 $Q_r$ 上相同，偶位置整。竞争表示中副本也必相等，这是由差列平方范数为零得到的。因此起点恰好恢复整数环上的输入问题。

对第 $l$ 层每个规定的平方范数 $g$ 保持
$$
 H(g)\le Q_l^3,\qquad
 4M_l(S)H_{\rm geo}(g)<P_l ,
\tag{4}
$$
其中 $H$ 是最大绝对共轭，$H_{\rm geo}$ 为归一化绝对范数。起点时所有主字都来自严格更高层，故 $M_r(S)\mid C_r$，由起点选择得 (4)。

**跳过的层。** 设 $l<v<i$。上述两种输入类型中涉及的每个主字均在 $v$ 以上，故
$$
 \frac{M_{v-1}(S)}{M_l(S)}\mid C_{v-1}/C_l,\qquad
 \gcd(P_v,S)\mid H_v.
$$
于是
$$
\begin{aligned}
 4M_{v-1}(S)H_{\rm geo}(g)\gcd(P_v,S)
 &< P_l\,C_v/C_l\\
 &=\Phi_l C_v\le\Phi_v C_v=P_v .
\end{aligned}
\tag{5}
$$
这就在整个间隔中排除了高层竞争列，应用的是英文稿引理 2，取竞争列大于 $l$ 时的最小定义层。规定的旧列提供所需旧层整性。最后一层以上同样使用 (5)，此时类型为空。

**主层合并。** 在合并 $S$ 与 $S\oplus w_i$ 时，$S$ 是更高主字的和。所有更高主字在 $Q_i$ 上相同，所以 $S$ 在此前缀的投影为空或与某个单字相同。写
$$
 a=M_{i-1}(S),\qquad c=M_{i-1}(S\oplus w_i),\qquad
 h=\gcd(S,P_i).
$$
这里用小写 $c$ 代表英文稿的第二个分母积，以免和 $C_i$ 混淆。有
$$
 ac\le R_i,\qquad ah=M_i(S)\le C_i .
$$
英文稿第 2 节的恢复误差和加权几何平均高度分别满足
$$
\begin{aligned}
 4q^9(\sqrt{ac/P}+q^6ah/P)
     &\le4q^{15}(\sqrt{R_i/P}+1/\Phi_i)<1,\\
 4ahH_{\rm geo}(g_{\rm out})
     &\le4q^{15}(ah+\sqrt{Pac})<P.
\end{aligned}
$$
另由最大共轭界
$$
 H(g_{\rm out})\le2q^3(q^{12}+Pc/(ah^2))
                 \le2q^3(q^{12}+PQ)\le Q_i^3 .
$$
这给出下一步的 (4)。合并逆向先恢复第二列的范数，再用 (5) 将这一列降回 $l$，才可清奇分母，继续恢复第一列和混合内积。所有平移对各行子集统一。输出的最后一列类型为空，无须辅助层。各主根式的新素数保证独立，全部正系数路径接收同号的 Gram 差，得到迹和完全正规性。将起点逐次推后，由分歧得到不同的数域。证毕。

## 3. 可以直接读取的特例

若每块最重单素的对数占比最终至少 $1-\delta$，且已规范化使严格后字避开它，则 $C_i\ll Q_i^\delta$，$R_i\ll Q_{i-1}^{2\delta}$。因此当 $0<\delta<1/2$，只要 $P_i/Q_{i-1}^{2\delta}\to\infty$ 就够。事实上
$$
 P_i/C_i\gg P_i^{1-\delta}/Q_{i-1}^{\delta}\to\infty .
$$
这包括线性增长稿的最大权趋一情形。一般例子中直接算 (1) 更有效，见[七素数块和零指数例子](mq-reuse-examples.md)。若同一阶段出现多个同尺度独立方向，还可改用[最小投影法](mq-minimum-packets.md)，它另有关于旧投影的假设。

[复算脚本](../../verification/mq-balanced-gaps/transfer.py) · [输出](../../verification/mq-balanced-gaps/transfer.json)。这些有限表只检验不等式和代数接口。
