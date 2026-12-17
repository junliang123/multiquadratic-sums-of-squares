# 相邻层共享素数时的近二次长度与唯一平方和

2026 年 12 月 16 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文处理[多数符号稿第 6 节](mq-signed-descent.md)给出的链式例子。矩阵输入来自[全实整数环上的唯一表示定理](mq-exact-length.md)第 1 节。

## 1. 结论

设 $s_0,s_1,\ldots$ 与 $p_1,p_2,\ldots$ 是全部两两互异的奇素数，满足

$$
d_j=p_js_{j-1}s_j,\qquad
\log d_{j-1}=o(\log p_j)\quad(j\to\infty).
\tag{1}
$$

置 $K_0=\mathbb Q$，$K_j=\mathbb Q(\sqrt{d_1},\ldots,\sqrt{d_j})$，$K=\bigcup_j K_j$。根号均取正值。除了 (1)，无需比较 $s_j$ 与 $p_j$ 的大小。

**定理。** 对每个充分大的二幂 $D$，$K$ 中存在无穷多个不同的 $D$ 次子域 $F$，每个都含有 $n\ge cD^2/(\log D)^2$ 个整元 $y_1,\ldots,y_n$，其中 $c>0$ 为绝对常数。记 $S_I=\sum_{i\in I}y_i^2$，$I\subseteq\{1,\ldots,n\}$。可同时满足以下结论。

1. 在整个 $\mathcal O_K$ 中，$S_I$ 的任意有限项整平方和表示都只与给定表示相差换序、逐根变号及增删零项。特别地，最短长度恰为 $|I|$。
2. 所有 $S_I$ 的 $F/\mathbb Q$ 迹两两不同。对 $I\ne I'$，$S_I-S_{I'}$ 在 $F/\mathbb Q$ 上完全正规，即对每个中间域 $E$，其在 $\operatorname{Gal}(F/E)$ 下的共轭构成 $F$ 的一组 $E$ 基。特别地，每个非空子集和都生成 $F$。

记 $\mathcal V_j$ 为 $d_1,\ldots,d_j$ 张成的平方类空间，以正平方自由数为代表，以素因子集合的对称差 $\oplus$ 为加法。每个 $d_i$ 含有独有的 $p_i$，故 $[K_j:\mathbb Q]=2^j$。若一个平方类 $d$ 的最大生成下标是 $j\ge2$，则 $p_j\mid d$，且 $d$ 与 $d_{j-1}$ 有公共因子。确实，若用了 $d_{j-1}$ 则共有 $p_{j-1}$，否则共有 $s_{j-1}$。所以用 $u=\gcd(d,d_{j-1})$ 分割 $d$，得到多数符号稿中的 $M(d)\le d_{j-1}/u\le d^{o(1)}$。该稿的分割假设在这里不成立。

## 2. 先把竞争表示限制在当前层

记 $T$ 为归一化绝对迹。在 $K_k$ 中写 $x=\sum_{e\in \mathcal V_k}c_e\sqrt e$，各 $c_e\in\mathbb Q$。不同根式的符号特征正交，故 $T(x^2)=\sum_e e c_e^2$。若 $x$ 为整元，用相应符号加权求和全部共轭，得 $2^k c_e\sqrt e$ 为整元。因 $e$ 平方自由，对此式取平方即知 $2^k c_e\in\mathbb Z$。

若 $x\in\mathcal O_{K_k}\setminus K_{k-1}$，必有非零项含 $p_k$，从而 $T(x^2)\ge p_k/4^k$。由 (1)，最终 $p_k>d_{k-1}^2$，所以 $d_k$ 最终严格递增且 $\log d_k$ 至少按几何级数增长。于是

$$
\frac{p_k}{4^k d_{k-1}}\longrightarrow\infty.
$$

对任一固定 $C$，充分大的 $j$ 满足

$$
x\in\mathcal O_K,\quad T(x^2)\le C d_j\quad\Longrightarrow\quad x\in K_j .
\tag{2}
$$

否则取含 $x$ 的最小层 $k>j$，则 $p_k/4^k>C d_{k-1}\ge C d_j$。同理，$T(x^2)\le C$ 已足以保证 $x\in K_{j-1}$。

## 3. 共享素数只在恢复内积时暂时保留

从 $(d_j)$ 中选取一个模四同余的无穷子列，固定其中一项 $r$，置 $H=\mathbb Q(\sqrt r)$。后续 $j$ 在这条子列中取得充分大。给定有限批已经固定的 $\mathcal O_K$ 上的矩阵，列分成两半 $U_1,\ldots,U_l$ 和 $V_1,\ldots,V_l$，所有列的范数平方在每个实嵌入下都不超过常数 $A\ge1$。固定整数 $c_\nu$，要求 $|c_\nu-c_\mu|>2A$（$\nu\ne\mu$），并固定一个非空有限集 $\mathcal A\subseteq\mathcal O_H$。令 $L$ 为距 $\sqrt{d_j/r}$ 最近的正奇数之一。对任意 $z\in\mathcal A$ 合并为

$$
t_\nu=\frac{\sqrt{d_j}+L\sqrt r}{2}+c_\nu+z,\qquad
Y_\nu=U_\nu+t_\nu V_\nu .
\tag{3}
$$

由于 $d_j\equiv L^2r\bmod4$，半和满足首一方程 $X^2-L\sqrt r X+(L^2r-d_j)/4=0$，所以 $t_\nu$ 是整元。

**合并引理。** 对充分大的 $j$，对所有给定输入与所有允许的 $z$，(3) 对每一行数把输入 Gram 矩阵在 $\mathcal O_K$ 上的全部表示双射到输出 Gram 矩阵的全部表示。

**证明。** 记 $d=d_j$，$R=s_{j-1}$，$\tau$ 为 $K_j/K_{j-1}$ 的非平凡自同构。合并前的任意表示都由第 2 节限制在 $K_{j-1}$ 中。对每个 $K_{j-1}$ 的实嵌入，在 $\sqrt d$ 与 $\sqrt r$ 异号的延拓上 $|t_\nu|\le C_0$，另一延拓上 $|t_\nu|\le\sqrt d+C_0$，其中 $C_0$ 与 $j$ 无关。故任意输出表示 $Y'_\nu$ 在两支上的列范数分别至多为 $C_1$ 和 $C_1\sqrt d$，由 (2) 各条目均属于 $\mathcal O_{K_j}$。定义

$$
B_\nu=\frac{Y'_\nu-\tau Y'_\nu}{\sqrt d}\in K_{j-1}^{\,n'},\qquad
A_\nu=Y'_\nu-t_\nu B_\nu\in K_{j-1}^{\,n'},
$$

其中 $n'$ 为当前表示的行数。此时尚未得到这两列整性。

对每个 $h\in \mathcal V_{j-1}$，令 $g_h=\gcd(h,d)=\gcd(h,R)$，所以 $g_h$ 只可能是 $1$ 或 $R$。取 $Q=2^{j-1}$。由第 2 节对 $Y'_\nu$ 的分母界，移动项在作差时系数加倍，且 $\sqrt{h\oplus d}/\sqrt d=\sqrt h/g_h$，故

$$
Q B_\nu=\sum_{h\in \mathcal V_{j-1}} b_{\nu,h}\frac{\sqrt h}{g_h},
\qquad b_{\nu,h}\in\mathbb Z^{n'}.
\tag{4}
$$

于是 $Q^2R\langle B_\nu,B_\mu\rangle$ 为整元。事实上两个分母均为 $R$ 时，两个根式的乘积本身含因子 $R$。又由定义 $d\langle B_\nu,B_\mu\rangle$ 为整元，且 $\gcd(Q^2R,d)=R$。所以

$$
R\langle B_\nu,B_\mu\rangle\in\mathcal O_{K_{j-1}} .
$$

将两支的列之差作内积，除以 $d$，再将竞争表示与原表示相减。同支的两项由输出 Gram 相等抵消，余下四个异支项各至多为 $C_1^2\sqrt d$，因而每个实嵌入下都有

$$
\big|\langle B_\nu,B_\mu\rangle-\langle V_\nu,V_\mu\rangle\big|
\le4C_1^2/\sqrt d .
$$

由 (1)，$R\le d_{j-1}=d^{o(1)}$，上式乘 $R$ 后小于一。非零整元的绝对范数至少为一，故所有 $B$ 内积均已精确恢复。

**消去分母。** 对每个对角元取归一化迹，用 (4) 得

$$
Q^2 T(\langle V_\nu,V_\nu\rangle)
=\sum_{R\nmid h}h\|b_{\nu,h}\|^2
+\frac{p_{j-1}}R
\sum_{R\mid h}\frac{h}{R p_{j-1}}\|b_{\nu,h}\|^2 .
\tag{5}
$$

两个和的指标均取自 $\mathcal V_{j-1}$。第二个和是非负整数，因为在前 $j-1$ 层中只有 $d_{j-1}$ 含 $R$，而它还含独有的 $p_{j-1}$。左端为整数，因为旧列平方范数是 $K_{j-1}$ 的整元，其归一化迹分母整除 $Q$。所以第二个和乘 $p_{j-1}/R$ 后也为整数，非零时至少为 $p_{j-1}$。但左端至多为 $4^{j-1}A<p_{j-1}$，矛盾。故 (4) 中所有带分母 $R$ 的项都消失。

现在 $Q B_\nu$ 和 $d B_\nu$ 都是整列，且 $Q,d$ 互素，故 $B_\nu$ 为整列，$A_\nu$ 随即也是整列。

最后记 $\Delta$ 为竞争内积减原内积，令

$$
X=\Delta\langle U_\nu,U_\mu\rangle,\qquad
P=\Delta\langle V_\nu,U_\mu\rangle,\qquad
Q'=\Delta\langle U_\nu,V_\mu\rangle ,
$$

竞争列按 $U\mapsto A,V\mapsto B$ 代换。输出 Gram 相等给出 $X+t_\nu P+t_\mu Q'=0$。比较 $1,\sqrt d$ 的系数，得 $P+Q'=0$ 和 $X+(c_\nu-c_\mu)P=0$。当 $\nu=\mu$ 时 $P=Q'$，三项全为零。因此 $A_\nu$ 的平方范数已恢复，对任意 $\nu,\mu$ 均有 $|X|\le2A$。若 $\nu\ne\mu$，间距条件使整元 $P$ 在每个嵌入下的绝对值小于一，故仍有三项全为零。这样恢复了全部输入内积。反向拆分由 $\tau$ 唯一确定，合并前的表示都被 $\tau$ 固定，故拆分与 (3) 互逆。$\square$

## 4. 精确次数与同时完全正规

现可直接使用[多数符号稿第 5 节](mq-signed-descent.md)的参数选择。为说明该步骤不再用分割假设，简述如下。写 $D=2^{b+1}$，$m=2^b$，由矩阵定理取 $n=\lfloor e^{-10^7}m^2/(2(\log m)^2)\rfloor$ 个整数行 $u_i$，各子集 Gram 矩阵 $G_I$ 互异且全部表示唯一。选末坐标为一的整数列 $v$，使 $a_I=v^{\mathsf T}G_Iv$ 两两不同。这可由有限多个非零齐次二次式在末坐标等于一的格上同时避零得到。用 $v$ 替代单位矩阵的最后一列作整幺模换列，仍保留全部表示。

取 $\eta=1+\sqrt r$，令 $z=Z\eta$，其中 $Z$ 遍历 $0,\ldots,2bD\,4^n$。用同一个参数对半合并 $b$ 轮。每轮对先前全部可能输入、全部子集取共同上界，固定该轮的偏移后再选充分大的新下标 $j_k$，使第 3 节同时适用。可让所选下标与此前下标及 $r$ 的下标均相差至少二。所选根式和 $\sqrt r$ 独立，故 $F=H(\sqrt{d_{j_1}},\ldots,\sqrt{d_{j_b}})$ 的次数为 $D$。合并引理保证每个允许参数都有全部子集的精确长度和唯一性。

只有原末坐标的乘子含有全部 $b$ 轮的因子。因此在 $S_I-S_{I'}$ 中，取 $\prod_{k\in J}\sqrt{d_{j_k}}$ 的 $H$ 系数，其关于 $Z$ 的次数至多为 $2b-|J|$，该次项的系数为

$$
(a_I-a_{I'})\eta^{2b-|J|}.
$$

确实，最高次项必须取末坐标乘子的平方，对每个 $k\in J$ 有两份因子任选一份取根式，恰好抵消系数 $1/2$。由于 $\eta$ 每个正整数次幂的两个有理坐标都非零，所有差的全部根式坐标均为非零多项式。至多 $D\,4^n$ 个这样的多项式，每个次数至多 $2b$，故能选一个参数使它们同时非零。

常数坐标非零给出迹互异。对任一中间域对应的子群，其每个符号特征都可延拓到整个 Galois 群。因此任一差在每个子群特征上的投影都是非空组根式项之和，由有理线性无关性可知非零。各投影在中间域上线性无关，数目恰为相对次数，又都在共轭的线性包中，故共轭构成基。固定此前选择后，最后一轮下标仍可有无穷多种选择，独有素数 $p_{j_b}$ 保证得到的子域两两不同。定理得证。
