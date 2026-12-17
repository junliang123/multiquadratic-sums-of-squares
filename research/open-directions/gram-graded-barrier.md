# 只在尚未消去的列上增加误差预算

2026 年 12 月 17 日。第三篇的充分条件加强稿。AI 辅助研究，待独立同行审读与形式化核验。本文沿用[单对数上界稿](gram-adaptive-upper.md)的整数进位恒等式，改变逆迹势的增量。对两种门槛的比较见[复核](../../audits/mq-gram-graded/review.md)。

## 1. 按列号增长的门槛

令 $G$ 为 $m$ 阶正定整对称矩阵，$L=\lceil\log_2(2m)\rceil$，$K=65536$，$M=KmL$。每次说到整数基，均允许对 $G$ 作整幺模合同。$h_j$ 表示基的第 $j$ 个 Gram–Schmidt 正交化长度，故 $h_j^2$ 是逐列实 Schur 补的第一个对角元。

**定理 1。** 若存在一组整数基满足

$$
 h_j^2\ge K j L\qquad (2\le j\le m),
 \tag{1}
$$

则 $G$ 可表示成至多 $24mL$ 个整数行的 Gram 矩阵。第一列无需额外假设。特别地，不要求输入已知可表示。

条件 (1) 中的右端也可以换成任意非降序列 $b_j$，只要

$$
 b_j\ge K j\log_2(2j),\qquad
 \sum_{j=2}^m b_j^{-1}\le1/2048. \tag{2}
$$

事实上 (1) 满足 (2)，因 $\sum_{j=2}^m 1/j\le\log m$，其中 $\log$ 为自然对数。$m=1$ 时用拉格朗日四平方定理即可。下设 $m\ge2$。

旧充分条件要求每列都达到 $KmL$。第 $i$ 步的真实误差和它的逐行上界，在前 $i$ 个坐标上都为零。下文把每一行的预算只加到第 $i$ 列以后的坐标上，因而第 $j$ 列只承担前 $j-1$ 步的开销。为处理极大的主元，还需先控制每个前缀所用的总位数。

## 2. 换基和前缀位数

把 $G$ 看作原格 $\Lambda$ 的基的 Gram 矩阵，在对偶格中逐次取投影最短向量并提升，取其逆序对偶基为新原格基。记新正交化长度仍为 $h_j$，对偶格正交化长度为 $a_i=1/h_{m+1-i}$。这一操作保持 (2) 的下界 $h_j^2\ge b_j$。

为此，从假设中的旧原格基取逆序对偶基，记为 $v_1,\ldots,v_m$。旧对偶正交化长度平方在 $p\le m-1$ 时至多为 $1/b_{m+1-p}$。新对偶基第 $i$ 步，令 $p$ 为首个在已选向量的正交补上投影非零的旧基编号。必有 $p\le i$，且更早的旧向量全位于已选空间。故 $v_p$ 的投影长度不超过其旧正交化长度。对 $i\le m-1$，最短选择满足 $a_i^2\le1/b_{m+1-p}\le1/b_{m+1-i}$。新原格第一列平方长至少为一，由整性和正定性保证。

记新基下 $G=R^{\mathsf T}R$，$R=\operatorname{diag}(h_j)U$，其中 $U$ 单位上三角。定义

$$
 d_j=h_j^2,\quad p_j=\min(d_j,M),\quad
 \gamma_j^2=d_j/p_j,\quad
 \beta_i^2=d_i/\min_{v\ge i}d_v .
$$

这里 $d_j$ 指原始的实主元，后续实际整主元另记为 $d$。选位数

$$
 s_i=\min\left\{
 \left\lceil\log_2\max(2,d_i)\right\rceil,\quad
 \left\lceil\log_2(M\beta_i^2)\right\rceil\right\}.
$$

[单对数稿第 2 节](gram-adaptive-upper.md)的连续分段行列式估计给出 $\sum_i\log_2\beta_i^2\le m\log_2 m$，故 $\sum_i s_i\le20mL$。又有单个前缀的估计

$$
 \sum_{i=1}^j \log_2 d_i\le j\log_2(jd_j).
 \tag{3}
$$

事实上，对偶格第 $m+1-j$ 步的投影格维数为 $j$，最短长度为 $1/h_j$，余体积为 $\prod_{i=1}^j h_i^{-1}$。用最短长至多为 $\sqrt j$ 乘余体积的 $1/j$ 次幂即得 (3)。

设 $T_j=\sum_{i<j}(2s_i+4)$。断言

$$
 512 T_j\le p_j\quad(j\ge2),\qquad
 \sum_{j=2}^m 1/p_j\le 1/1024 .
 \tag{4}
$$

若 $d_j\ge M$，用 $\sum_i(2s_i+4)\le44mL$ 即可。否则由所有 $d_i\ge1$ 与第一种位数界，(3) 给出 $T_j\le j(8+2\log_2(jd_j))$。对 $x\ge Kj\log_2(2j)$，有

$$
 512j(8+2\log_2(jx))\le x .
$$

将左端除以 $x$ 后递减。在下端点令 $u=\log_2(2j)\ge1$，则括号内至多 $8+2(16+3u)\le46u$，足够。最后 $\sum1/p_j\le\sum1/b_j+m/M$，得 (4)。

## 3. 统一处理极高主元与小主元

第 $i$ 步进入时，设实际整余阵首列为 $(d,g^{\mathsf T})^{\mathsf T}$，其中 $d_i/2\le d\le d_i$。当 $d=1$，用一行 $[1,g^{\mathsf T}]$ 精确实现，无额外误差。最后一列用四平方。其余情况下取 $B=\lceil d^{1/(2s_i)}\rceil$。对 $j>i$，

$$
 B^2/\gamma_j^2\le 8 .\tag{5}
$$

若用第一种位数，$B=2$。若用第二种，则 $d_i\le\beta_i^2d_j\le\beta_i^2 M\gamma_j^2$，故 $B^2\le4(M\beta_i^2\gamma_j^2)^{1/s_i}\le8\gamma_j^2$。

[单对数稿第 3 节](gram-adaptive-upper.md)给出至多 $s_i+4$ 个输出行和至多 $2s_i+4$ 次三角行取整。具体的主元列以 $1,B,\dots,B^{r-1}$ 开始，幂和平方不超过 $d$ 并取 $r$ 最大，末四项补齐。初次取整后从最高幂到第一幂依次修正内积，最后剩余差额直接加在第零行。精确公式见[初稿式 (5)](gram-polynomial-upper.md)。其尾部误差 $Z$ 相对实首列投影计算，前补 $i$ 列零记作 $\widehat Z_i$。设 $\Gamma=\operatorname{diag}(\gamma_j)$。将每条三角取整误差 $\epsilon U_*$ 改记为 $\eta=(0,\ldots,0,\epsilon\Gamma_*^{-1})$，星号为后 $m-i$ 列。由进位系数矩阵的算子范数平方至多 $16B^2$，

$$
 (\widehat Z_i U^{-1}\Gamma^{-1})^{\mathsf T}
 (\widehat Z_i U^{-1}\Gamma^{-1})
 \preceq\sum_\eta J_\eta,\qquad J_\eta=16B^2\eta^{\mathsf T}\eta .
$$

所有这些矩阵首行首列皆零。下节只在坐标 $2,\ldots,m$ 上工作，写 $P_i$ 为保留 $i+1,\ldots,m$ 的坐标投影。给定正定权 $W$，以已取出的坐标逐次最小化 $\eta W\eta^{\mathsf T}$，用上下整的零均值凸组合，按 (5) 得

$$
 \operatorname{tr}(WJ_\eta)
 \le4B^2\sum_{j>i} W_{jj}/\gamma_j^2
 \le32\operatorname{tr}(P_i W).
 \tag{6}
$$

每行只需在其目标已确定后才选权。没有作误差独立假设。

## 4. 矩阵门槛

记 $F$ 为已经处理的 $J_\eta$ 之和，$A$ 为正对角门槛，初始 $F=0$、$A=\operatorname{diag}(p_j/4)_{j=2}^m$。保持 $F\prec A$、$\Phi=\operatorname{tr}(A-F)^{-1}\le1/256$。初值由 (4) 保证。在主元 $i$ 的一行取整之前，令

$$
 \delta=128,\quad C=A+\delta P_i-F,\quad
 \Delta=\Phi-\operatorname{tr}C^{-1},\quad W=C^{-1}+C^{-2}/\Delta .
$$

只有 $i<m$ 时需要更新，故 $P_i\ne0$。令 $X=A-F$，则

$$
 X^{-1}-C^{-1}
 =\delta C^{-1}P_iC^{-1}
 +\delta^2 C^{-1}P_i X^{-1}P_i C^{-1}.
$$

此处 $F$ 无须和坐标投影交换。于是 $\Delta\ge\delta\operatorname{tr}(P_i C^{-2})>0$，故 $\operatorname{tr}(P_i W)\le1/256+1/128$。由 (6) 可取 $J=J_\eta$ 使 $\operatorname{tr}(WJ)\le3/8$。令 $q=\operatorname{tr}(C^{-1}J)$，则 $q<1$ 且 $\operatorname{tr}(C^{-2}J)\le(1-q)\Delta$。秩一逆矩阵公式给出 $C-J\succ0$ 和

$$
 \operatorname{tr}(C-J)^{-1}
 =\operatorname{tr} C^{-1}+\frac{\operatorname{tr}(C^{-2}J)}{1-q}
 \le\Phi .
$$

以 $A+\delta P_i,F+J$ 继续。第 $j$ 列在全过程仅增加至多 $128T_j\le p_j/4$，故 $F\preceq\operatorname{diag}(p_j/2)_{j=2}^m$。补回首坐标零后，以 $\operatorname{diag}(p_j^{-1/2})$ 作合同，利用 $\Gamma\operatorname{diag}(\sqrt{p_j})=\operatorname{diag}(h_j)$，得实际累计误差满足

$$
 \sum_{l\le i}(\widehat Z_lR^{-1})^{\mathsf T}(\widehat Z_lR^{-1})
 \preceq I/2 .
$$

由[原坐标 Schur 补恒等式](gram-polynomial-upper.md)，下一整余阵在原 Schur 补的一半和原 Schur 补之间。首步 $d=d_1$，归纳闭合。撤销换基，行数至多 $\sum_i(s_i+4)\le24mL$。

## 5. 几何判据和适用范围

**推论。** 若每个 $2\le j\le m$ 和每个满列秩 $V\in\mathbb Z^{m\times j}$ 都有

$$
 \det(V^{\mathsf T}GV)^{1/j}\ge j b_j ,
$$

其中 $b_j$ 满足 (2) 且非降，则有定理 1 的结论。只查本原子格也足够。事实上，逆序对偶基的前 $j$ 列生成一个本原子格，Gram 行列式为 $\prod_{i\le j}d_i$，由 (3) 得 $d_j\ge b_j$。这里直接从第 2 节的新基开始即可。

**与旧稿的区别。** 取三角对角例 $G=\operatorname{diag}(1,2KL,3KL,\ldots,mKL)$。条件 (1) 成立。旧稿要求所有对偶投影最短长度平方至多 $1/M$，而该例最后一个对偶投影长度为一。还可以取 $G=U^{\mathsf T}\operatorname{diag}(1,2KL,\dots,mKL)U$，其中 $U$ 为单位上三角有理矩阵，只要 $G$ 的条目仍为整数即可。这个加强只改变充分条件。对一般可表示矩阵，若有一步 $h_j^2<KjL$，该投影保留的原行数上界仍可高达 $Kj^2L$。故单用本稿尚未得到一般二次界。
