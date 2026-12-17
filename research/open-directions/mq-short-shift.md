# 末轮短平移与平方范数的直接恢复

2026 年 12 月 17 日。项目内 AI 辅助研究稿，尚待独立同行评审及形式化验证。本文讨论[超二次幂增长稿](mq-above-square.md)第 6 节的单列辅助步骤。给出一个可单独使用的局部引理，再说明何时可以跨过中间层。下文不对主树各轮的增长条件作推论。

## 1. 塔、分母和结论

设 $w_j$ 是正平方自由数，

$$
Q_0=1,\qquad P_j=w_j/\gcd(w_j,Q_{j-1}),\qquad
Q_j=P_jQ_{j-1},\qquad
E_j=B(\sqrt{w_1},\ldots,\sqrt{w_j}).
$$

其中 $B$ 为全实代数域，允许无限次。固定 $l<i$，要求 $l<v\le i$ 时 $P_v>1$ 为奇数，且 $E_{v-1}$ 的每个数域在 $P_v$ 的各素因子处不分歧。于是 $E_v/E_{v-1}$ 为二次扩张。记

$$
q=Q_l,\qquad Q=Q_{i-1},\qquad P=P_i,\qquad
w=w_i=PW,\qquad W\mid Q.
$$

假设 $w\equiv1\bmod4$。根号在指定实嵌入下取正值。取正奇数 $a,\lambda$，满足

$$
\lambda\mid W,\qquad (a,W)=1,\qquad a\lambda\mid q,\qquad C=aW .
\tag{1}
$$

这里和下文 $(u,v)$ 表示整数的最大公因数。$C$ 是 $Q$ 的平方自由因子。

对奇平方自由数 $M\mid Q_j$ 记

$$
\mathcal J_j(M)=\{x\in E_j:Mx^2\in\mathcal O_{E_j}\}.
$$

称条目全在此集合内的列为第 $j$ 层的 $M$ 型列。无须假设 $\sqrt M$ 在塔中。对素数 $p$ 上方的每个素位按 $v_p(p)=1$ 归一，条件是 $p\mid M$ 时 $v_p(x)\ge-1/2$，在其他素位要求整性。特别地，$\mathcal J_j(M)$ 对加法封闭。所有有限素位与范数计算只需在含当前元素的有限子域内进行。

设 $g=X\cdot X$，目标列 $X$ 为第 $l$ 层的 $a\lambda$ 型列，点号为普通双线性内积。令

$$
H(g)=\max_{\sigma}|\sigma g|,\qquad
R=\max(1,a\lambda H(g)).
$$

对正奇数 $c$ 取

$$
L_c=(c+\sqrt w)/2,\qquad G=L_c^2g.
$$

**单列恢复定理。** 若

$$
\gcd(c,W)=\lambda,\qquad R|c^2-w|<\lambda P ,
\tag{2}
$$

则对每个有限行数，$V\mapsto L_c V$ 在以下两个集合之间给出双射。

* 满足 $V\cdot V=g$ 的第 $i-1$ 层 $a\lambda$ 型列。
* 满足 $Y\cdot Y=G$ 的第 $i$ 层 $a$ 型列。

若另有 $P_v>4R$ 对所有 $l<v<i$ 成立，第一项中的第 $i-1$ 层可以换成第 $l$ 层。双射保持行顺序，且与逐行变号、置换和增删零行相容。

本定理使用的 $c$ 只需被 $\lambda$ 整除，并要求它避开 $W/\lambda$ 的各个素因子。第 4 节证明可取

$$
|c-\sqrt w|<\lambda L_t,\qquad
t=\omega(W/\lambda),\qquad
L_t=2^t\lceil\sqrt{2t+1}\rceil .
\tag{3}
$$

$\omega$ 是不同素因子个数。因 $L_t=Q^{o(1)}$，这将给出一个比按整个 $C$ 选择平移更短的上界，尤其适用于 $W/\lambda$ 很大的情形。

## 2. 局部条件和内积

记 $\tau$ 为 $E_i/E_{i-1}$ 的对合。给定输出表示 $Y$，定义旧域中的两列

$$
Z=Y+\tau Y,\qquad V=\frac{Y-\tau Y}{\sqrt w},\qquad
2Y=Z+\sqrt w\,V .
\tag{4}
$$

若 $Y$ 为 $a$ 型，便有

$$
Z\in\mathcal J_{i-1}(a),\qquad V\in\mathcal J_{i-1}(C)
\tag{5}
$$

逐条目成立。事实上，加减相对共轭保持各个素位的赋值下界。在 $p\mid W$ 处，$Y$ 整，除以 $\sqrt w$ 可以引入 $-1/2$ 的下界。在 $p\mid P$ 处同样先得到这个下界，但 $V$ 在旧域中，赋值为整数，故仍整。在 2 处 $\sqrt w$ 是单位，其余位置直接得到 (5)。

反过来，若 $V$ 是 $a\lambda$ 型列，则 $cV$ 是 $a$ 型列，且 $V$ 是 $C$ 型列。在每个奇素位，$\sqrt w V$ 也是 $a$ 型列，因为 $\lambda\mid W$。在 2 处由 $c$ 为奇数、$w\equiv1\bmod4$ 可知

$$
L_c^2-cL_c+(c^2-w)/4=0
$$

是整系数首一方程，故 $L_cV$ 在 2 处整。这证明正向映射成立。

将 $Y\cdot Y=L_c^2g$ 乘以四，比较 $1,\sqrt w$ 的系数，得到

$$
Z\cdot Z+w V\cdot V=(c^2+w)g,\qquad
Z\cdot V=cg .
\tag{6}
$$

写 $D=V\cdot V-g$。由 (5) 及 $a\lambda\mid C$，$CD$ 是旧域整元。特别要注意，现在只知道 $V$ 为 $C$ 型列，尚不能由 $c$ 的选择推断 $cV$ 为 $a$ 型列。

在每个旧域实嵌入下，$Z,V$ 的 Gram 矩阵半正定。用 (6) 求行列式可得

$$
0\le(c^2 g-wD)(g+D)-c^2g^2
=D\big((c^2-w)g-wD\big)
$$

在每个嵌入下成立。这个关于 $D$ 的二次式的两个根是 $0$ 与 $(c^2-w)g/w$。由于 $g$ 在所有实嵌入下非负，无论 $c^2-w$ 的正负，都有

$$
H(CD)\le\frac{C|c^2-w|}{w}H(g)
\le\frac{R|c^2-w|}{\lambda P}<1.
\tag{7}
$$

若 $CD\ne0$，其在任一有限定义域中的绝对范数至少为一，与 (7) 矛盾。故 $V\cdot V=g$，且由 (6) 得 $Z\cdot Z=c^2g$ 和 $Z\cdot V=cg$，从而

$$
(Z-cV)\cdot(Z-cV)=0,\qquad Z=cV .
$$

因此 $Y=L_cV$。这里先恢复了完整的两个向量的 Gram 矩阵，再使用它所强制的比例关系。

现在 (5) 等价于

$$
V\in\mathcal J_{i-1}(aW),\qquad
cV\in\mathcal J_{i-1}(a)
\quad\Longleftrightarrow\quad
V\in\mathcal J_{i-1}\bigl(a\gcd(c,W)\bigr).
\tag{8}
$$

确实，在 $p\mid a$ 处前一条件允许 $-1/2$，后一条件不会加强它。在 $p\mid W$ 处前一条件允许 $-1/2$，后一条件在 $p\nmid c$ 时要求整，在 $p\mid c$ 时允许该下界。在其他素位第一项本已要求整性。由 (2) 得到 $V$ 恰有输入所需的类型。反向公式 (4) 唯一，故逐行数双射成立。这也涵盖 $g=0$ 的情形。

## 3. 恢复到指定低层

若 $V$ 不在第 $l$ 层，取容纳它的最小层 $v$，则 $l<v<i$。令 $\nu$ 为 $E_v/E_{v-1}$ 的对合，$M=a\lambda\mid q$。有 $V\in\mathcal J_v(M)$，且 $Mg$ 为整元，后者也可直接由目标列的条件得到。因 $g$ 被 $\nu$ 固定，

$$
M(V-\nu V)\cdot(V-\nu V)
=4Mg-M(V+\nu V)\cdot(V+\nu V)
$$

是非零整元。对每个 $p\mid P_v$，因 $p\nmid M$，$V-\nu V$ 在这些素位整。其每个非零条目都是旧域元素乘以 $\sqrt{w_v}$，赋值在 $1/2+\mathbb Z$ 中，故至少为 $1/2$。从而上式被 $P_v$ 整除，而其所有实共轭至多为 $4MH(g)$。用非零整元的范数下界得 $P_v\le4R$，矛盾。故 $V$ 在第 $l$ 层。定理得证。$\square$

这里的中间层条件有独立作用。例如令 $E_l=\mathbb Q(\sqrt2)$，下一层加入 $\sqrt5$，再在更高层用 $a=\lambda=W=1$ 的乘子。$g=5$ 在第 $l$ 层有表示 $1^2+2^2$，在更高层还有单根 $\sqrt5$。乘上 $L_c^2$ 后相应的单根经 (4) 恢复为 $\sqrt5$，不能落回 $E_l$。即使把最后的 $P$ 加大并使 (2) 成立，单凭末层恢复也不能排除这一现象。

## 4. 互素的近似平移

令 $n=W/\lambda$，$t=\omega(n)$，取 (3) 的 $L_t$。对于任意连续的 $L_t$ 个整数 $k$，考虑 $\gcd(2k+1,n)=1$ 的个数。对每个 $d\mid n$，因 $d$ 为奇数，$d\mid2k+1$ 恰给出一个模 $d$ 的剩余类，在区间内的次数与 $L_t/d$ 相差小于一。故容斥给出

$$
\#\{k:\gcd(2k+1,n)=1\}
> L_t\prod_{p\mid n}(1-1/p)-2^t .
$$

从小到大排列 $n$ 的素因子 $p_1,\ldots,p_t$。由 $p_j\ge2j+1$，

$$
\prod_{p\mid n}(1-1/p)^{-1}
\le\prod_{j=1}^t\frac{2j+1}{2j}
\le\prod_{j=1}^t\sqrt{\frac{2j+1}{2j-1}}
=\sqrt{2t+1}.
$$

因此上述个数严格为正，$n=1$ 时结论也成立。区间

$$
\left|\lambda(2k+1)-\sqrt w\right|<\lambda L_t
$$

的两个端点按 $k$ 计算均为无理数，距离为 $L_t$，故它包含恰好 $L_t$ 个连续整数。取其中与条件相符的 $k$，置 $c=\lambda|2k+1|$。取绝对值不会增大与正数 $\sqrt w$ 的距离。由 $W$ 平方自由，$\gcd(c,W)=\lambda$，且得到 (3)。

对 $t\ge1$ 有 $L_t\le4^t$，因为 $\lceil\sqrt{2t+1}\rceil\le2^t$。又 $t!\le n\le Q$，所以 $\log L_t=O(\log Q/\log\log Q)$，这对所有 $n\mid Q$ 一致成立。另有下列便于直接代入的粗界，

$$
Q\ge2^{200}\quad\Longrightarrow\quad L_t\le Q^{1/5}.
\tag{9}
$$

若 $t\le36$，则 $L_t\le9\cdot2^{36}<2^{40}$。若 $t=37$，最小的 37 个奇素数即从 3 到 163 的全部素数，乘积大于 $2^{210}$，而 $(9\cdot2^{37})^5<2^{210}$。此后 $L_{t+1}/L_t\le20/9$，下一枚奇素数至少为 $2t+3>(20/9)^5$，归纳即得 $L_t^5\le n$。这里的有限乘积也可用文末脚本复算。

## 5. 可直接使用的大小界

不必另设两支范数界。由 (3)，

$$
\frac{R|c^2-w|}{\lambda P}
<2R L_t\sqrt{W/P}+\frac{R\lambda L_t^2}{P}.
\tag{10}
$$

因此只要右端至多为一即可。一个便于检验的充分条件是

$$
P\ge16 R^2 L_t^2 W .
\tag{11}
$$

确实，此时第一项至多为 $1/2$，第二项由 $\lambda\le W$ 和 $R\ge1$ 至多为 $1/16$。另由 (3)、(11)，$|c-\sqrt w|/\sqrt w<1/(4R)$，故

$$
aH(G)
\le aH(g)\frac{(c+\sqrt w)^2}{4}
\le \frac{81R}{64\lambda}PW
<\frac{2R}{\lambda}PW .
\tag{12}
$$

对于固定的有限批目标列，只需统一取 $R$ 不小于全部 $a\lambda H(g)$ 和一。所取 $c$ 可同时使用。主树和其他辅助层的乘子若在各自的根式基中有非负坐标，本轮的 $L_c$ 及 $L_c^2$ 也都在 $1,\sqrt w$ 两个位置有严格正的有理坐标，因此保留前稿的同号展开。

**一组显式参数。** 若

$$
q\ge2,\qquad Q\ge q^{200},\qquad
P\ge Q^{3/2},\qquad R\le q^5 ,
\tag{13}
$$

则无须额外的 $C$ 上界即可满足 (11)。由 (9) 和 $W\mid Q$，

$$
16 R^2 L_t^2 W/P\le 16Q^{1/20+2/5+1-3/2}
=16Q^{-1/20}<1.
$$

若再有 $C\le q^{1/3}Q^{2/3}$，则 (12) 还给出

$$
aH(G)<2q^{16/3}Q^{2/3}P\le PQ=Q_i .
\tag{14}
$$

这一线性上界在继续选择下一辅助层时可直接用作输入。若希望用第 3 节降到第 $l$ 层，仍须另检验各中间层。例如只要 $R\le q^{11/10}$，其间每层有 $P_v\ge Q_{v-1}^{3/2}$，并且 $q^{2/5}>4$，就能应用。

**平方边界的参数。** 设 $0<\kappa\le1$，$\eta=\sqrt\kappa/16$，并且

$$
q\ge\max(100,\kappa^{-1}),\qquad Q\ge q^{100},\qquad
P_v\ge\kappa Q_{v-1}^2\quad(l<v\le i).
$$

若 $a\lambda H(g)\le\eta q$ 且 $C\le q^{1/3}Q^{2/3}$，则 (11) 及第 3 节的中间层条件均成立，而且 $aH(G)\le\eta Q_i$。事实上 $R\le q/16$，中间层 $P_v\ge\kappa q^2\ge q>4R$。由 (9) 及 $P\ge Q^2/q$，

$$
16R^2L_t^2W/P\le16q^3Q^{-3/5}<1.
$$

再由 (12)，

$$
\frac{aH(G)}{Q_i}
<2q^{4/3}Q^{-1/3}
\le2q^{-32}<\frac{1}{16\sqrt q}\le\eta .
$$

这里无需额外取一个未指定的渐近阈值。

**一般指数形式。** 若 $R\le Q^\alpha$、$W\le Q^\beta$，对任意固定 $\theta>0$，只须 $P\ge Q^{2\alpha+\beta+\theta}$ 且 $Q$ 足够大，便由 $L_t=Q^{o(1)}$ 得到 (11)。此处还可直接用实际的 $L_t$ 和 $|c^2-w|$ 检验 (10) 或 (2)。这些估计只涉及当前的辅助层。

## 6. 互素条件的必要性示例

取 $E_{i-1}=\mathbb Q(\sqrt5)$，$P=241$、$W=5$、$w=1205$、$a=\lambda=1$、$c=35$，以 $g=1$ 为目标。此时 $|c^2-w|=20<P$，但 $\gcd(c,W)=5$。数

$$
x=L_c/\sqrt5=(7\sqrt5+\sqrt{241})/2
$$

是整元，因为 $(\sqrt5+\sqrt{241})/2$ 满足首一方程 $Z^2-\sqrt5 Z-59=0$。于是 $L_c^2$ 既有单根 $L_c$，又有五个根均为 $x$ 的表示。后一表示按 (4) 恢复出五个 $1/\sqrt5$，都不整。这个失败正由 (8) 的额外分母 5 解释。

[有限检验脚本](../../verification/mq-square-boundary/shift.py)与[结果](../../verification/mq-square-boundary/shift.json)使用整数和有理数运算，分别检查区间、局部赋值、二次内积恒等式和代表性数值界。有限运算不证明任意塔及任意行数的结论。
