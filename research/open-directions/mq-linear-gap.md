# 有界代数元组的共轭线性关系与显式间隙

2026 年 12 月 17 日。项目内 AI 辅助研究稿，待独立审读和形式化验证。本文给出[负平移稿](mq-negative-shift.md)所需的线性关系引理。其证明不使用平方和或多二次域的结构。第 1 节给一般实系数的阈值，第 3 节给代数系数的简式，第 5 节允许只在一个有界次数的旧域上取延拓嵌入。[有限核验](../../verification/mq-negative-shift/gap.py) · [记录](../../verification/mq-negative-shift/gap.json)

## 1. 结论

固定 $m\ge1$ 和系数向量 $a=(a_1,\ldots,a_m)\in\mathbb R^m$。对代数元组 $u=(u_1,\ldots,u_m)$，取一个容纳全部坐标的有限正规扩张 $L/\mathbb Q$，在其全部复嵌入 $\sigma$ 上定义
$$
 H_2(u_j)=\big(\mathbb E_\sigma|\sigma u_j|^2\big)^{1/2},
 \qquad
 \epsilon_2=\big(\mathbb E_\sigma|a\cdot\sigma u|^2\big)^{1/2},
 \qquad
 \epsilon_\infty=\max_\sigma|a\cdot\sigma u|.
$$
点积始终表示线性组合。每个嵌入中使用同一个 $a$，即使 $a_j$ 是代数数也不随之翻号。扩大 $L$ 只会使各项等次数重复。

设 $D,H\ge1$，并假定

* 每个 $H_2(u_j)\le H$。
* 有非零代数数 $z$ 使全部 $zu_j$ 整，且 $H_{\rm geo}(z)=|\operatorname N_{L/\mathbb Q}z|^{1/[L:\mathbb Q]}\le D$，需要时把 $z$ 及其共轭加入 $L$。

最常用的是取正整数 $z$ 清分母。若整数 $q\ge1$ 满足全部 $qu_j^2$ 整，可以取 $z=\sqrt q$ 和 $D=\sqrt q$。若每个条目各有一个不超过 $D_0$ 的正整数分母，也可取这些分母的最小公倍数，粗界为 $D_0^m$。

对 $1\le r\le m$ 置
$$
 K_r=(\sqrt r\, D H)^r,\qquad
 \mu_r=\min\left\{|a\cdot v|:\
  v\in\mathbb Z^m,\quad \|v\|_\infty\le K_r,\quad
  |\operatorname{supp} v|\le m-r+1,\quad a\cdot v\ne0\right\}.
\tag{1}
$$
空集的最小值取 $+\infty$。$a=0$ 时结论显然。否则每个 $\mu_r$ 都是正数。

**线性间隙引理。** 令 $r$ 为全部共轭行 $\sigma u$ 的秩。若有一行不垂直于 $a$，则 $r\ge1$ 且
$$
                    \boxed{\epsilon_\infty\ \ge\ \epsilon_2\
                        \ge\ \frac{H\mu_r}{K_r}.}
\tag{2}
$$
因而 $\epsilon_\infty$ 或 $\epsilon_2$ 严格小于 $\min_{1\le r\le m}H\mu_r/K_r$ 时，所有共轭行都满足精确线性关系。阈值只依赖于 $m,a,D,H$，与 $L$ 及其次数无关。若只知道最大绝对共轭不超过 $H$，则第一条假设自动成立。全实性可去掉，证明也允许固定的复系数。

## 2. 整数 Plücker 坐标与行列式

从共轭行中取 $r$ 个独立行 $\sigma_1u,\ldots,\sigma_ru$ 组成矩阵 $M$。对有序的 $r$ 列取行列式 $\Delta_J$，先用递增下标记各坐标。整个行空间在 $\operatorname{Gal}(L/\mathbb Q)$ 下不变，因而每个 $\gamma M$ 都是相同行空间的另一组基。其所有最大子式同时乘上同一个非零因子。所以相对于任一非零子式的比值都在 $\mathbb Q$。于是
$$
                  \Delta_J=\delta p_J,\qquad
        \delta\in L^\times,\quad p_J\in\mathbb Z,\quad \gcd_J p_J=1 .
\tag{3}
$$
这组本原整数称为该行空间的 Plücker 坐标，差一个整体符号。若 $\Delta_J=0$，则 $p_J=0$。取 $\zeta=\prod_{i=1}^r\sigma_i z$。逐行清分母后每个 $\zeta\Delta_J$ 都整。由 Bézout 等式 $\zeta\delta$ 也整，故
$$
                   H_{\rm geo}(\delta)\ \ge\ D^{-r}.
\tag{4}
$$

对每一列 $M_j$，用 $\gamma$ 遍历全部嵌入，得
$$
       \mathbb E_\gamma\|\gamma M_j\|_2^2
          =\sum_{i=1}^r\mathbb E_\gamma|\gamma\sigma_i u_j|^2
          \le rH^2 .
$$
按列用 Hadamard 不等式，再对 $\gamma$ 取几何平均，利用几何平均不超过均方根，有
$$
       H_{\rm geo}(\delta)|p_J|
          \le \prod_{j\in J}
                   \big(\mathbb E_\gamma\|\gamma M_j\|_2^2\big)^{1/2}
          \le (\sqrt r H)^r .
$$
因此 $\max_J|p_J|\le K_r$。这些整数决定行空间。例如用一个非零子式的列为基，其他列的坐标由子式之比给出。故在给定 $m,D,H$ 后，共轭行张成的有理子空间只有有限多个。这不要求代数元组本身只有有限多个。

假设 $Ma\ne0$，把 $a$ 视为列。因为 $M$ 的列张成整个 $r$ 维空间，可用其中 $r-1$ 列将 $Ma$ 补成一组基。将这组列按固定顺序记为 $J$。按最后一列展开得
$$
           \det(M_J,Ma)=\delta(a\cdot v)\ne0 ,
$$
其中 $v_j=0$ 对 $j\in J$ 成立，其余分量是 (3) 中相应子式的整数坐标，按列顺序带符号。于是 $v$ 满足 (1)。$r=1$ 时 $J$ 为空，同一公式成立。对每个 $\gamma$，直接把**固定**的 $a$ 乘到共轭矩阵上，仍有
$$
       \det(\gamma M_J,(\gamma M)a)=(\gamma\delta)(a\cdot v).
$$
最后一列的平均平方范数为 $r\epsilon_2^2$。重复 Hadamard 和几何平均的步骤得到
$$
 D^{-r}\mu_r\le H_{\rm geo}(\delta)|a\cdot v|
          \le(\sqrt r H)^{r-1}\sqrt r\,\epsilon_2 .
$$
这就是 (2)。若 $Ma=0$，全部共轭行是 $M$ 的复线性组合，因而全部满足关系。

## 3. 代数系数可直接用范数

设 $a_j$ 全为代数数，$F=\mathbb Q(a_1,\ldots,a_m)$，$d=[F:\mathbb Q]$。取正整数 $E$ 使 $E a_j$ 均整，置
$$
           A=\max_{\tau:F\hookrightarrow\mathbb C}\sum_{j=1}^m|\tau a_j| .
$$
假设 $a\ne0$ 且每个 $u_j$ 的最大绝对共轭不超过 $H$。若 $\epsilon_\infty>0$，则
$$
              \boxed{\epsilon_\infty\ge (ED)^{-d}(AH)^{1-d}.}
\tag{5}
$$

确实，取一行使 $a\cdot\sigma u\ne0$，在共同正规扩张中取非零整元
$$
                       E\,\sigma(z)\,(a\cdot\sigma u).
$$
它的绝对范数的次数方根至少为一。对全部嵌入 $\gamma$，因子 $\gamma\sigma(z)$ 的绝对值几何平均至多为 $D$。恰有 $1/d$ 的嵌入固定 $F$，在这些嵌入下最后一个因子至多为 $\epsilon_\infty$。其余嵌入用 $AH$。所以 $1\le ED\,\epsilon_\infty^{1/d}(AH)^{1-1/d}$。这里没有假定 $F$ 与元组的定义域线性无交。对有理系数，(5) 简化为 $1/(ED)$，无需共轭上界。

阈值必须配合严格不等式。取 $m=1$、$a_1=1/E$、$u_1=1/D$，其中 $D$ 为正整数，则正好取到 (5) 的有理情形。另一个边界是只看一个任意实嵌入。令 $u_n=2-2\cos(2\pi/n)$，$n\ge3$。这是非零全实整元，所有共轭都在 $[0,4]$，但指定的实像趋于零。仅在一个实像上看见很小的值不足以推出精确关系。

## 4. 可计算性与变化的系数

对任意给定的实向量，(1) 表示一个有限集合上的正间隙。若知道系数的有理线性关系空间并能以任意精度逼近各系数，就能先剔除确切为零的值，再逐次逼近其余有限多个数，直到每个绝对值都有正的有理下界。枚举时可将 $D,H,K_r$ 向上取有理或整数界，在 (2) 的分母处用相应上界。代数系数在最大共轭版本可直接用 (5)，无需枚举。若用 (2) 的均方根版本，也可对 (1) 中每个非零 $E(a\cdot v)$ 取范数，得到
$$
                      \mu_r\ge E^{-d}(A K_r)^{1-d}.
$$

仅有实数近似值的接口时，不存在对所有系数统一输出正阈值的算法。即使 $m=D=H=1$，若算法对零系数在有限次精度询问后输出某个正数，将这些询问全部以零作答，也与充分小的非零有理系数相容。取 $u_1=1$ 即会违反该阈值。这说明为何必须区分阈值的存在、给定精确零关系后的可计算性和代数系数的显式估计。

若 $a^{(n)}\to a$，而 $u^{(n)}$ 满足相同的 $D,H$ 界，则
$$
 \epsilon_2(a,u^{(n)})\le
   \epsilon_2(a^{(n)},u^{(n)})+H\|a^{(n)}-a\|_1 .
$$
只要右端趋于零，充分晚时就有 $a\cdot\sigma u^{(n)}=0$ 对每个 $\sigma$ 成立。得到的是**极限系数**的等式。具体场合可以对固定有限多个线性式取各阈值的最小值。若关系是仿射的，加入坐标 $1$ 并重新核实公共分母即可。对有限个固定单项式也能这样做，例如 $q u_j$ 均整且 $H_\infty(u_j)\le H$ 时，次数不超过 $k$ 的全部单项式可取公共分母 $q^k$ 和上界 $H^k$。

## 5. 只测有界次数旧域上的延拓

设 $F_0$ 是已指定一个嵌入的数域，$[F_0:\mathbb Q]\le d_0$，在这个嵌入下把 $F_0$ 看成 $\mathbb C$ 的子域。设 $L$ 也包含 $F_0$。本节用全体嵌入下的最大绝对共轭界 $H$，但只对 $G_0=\operatorname{Gal}(L/F_0)$ 测残差
$$
                    \epsilon_{F_0}=\max_{\sigma\in G_0}|a\cdot\sigma u|.
$$
结论是仍有只依赖于 $m,a,D,H,d_0$ 的正间隙。允许 $F_0$ 在这个次数界内改变。

对 $G_0$ 的行取秩 $r$、基矩阵 $M$ 和一枚非零子式 $\Delta_0$。若 $r=0$ 则无需讨论。记 $\mathcal B_r$ 为所有次数不超过 $d_0$、系数绝对值不超过 $(2K_r)^{d_0}$ 的非零整系数多项式的全部复根，另加零。每个比值 $\alpha=\Delta_J/\Delta_0$ 都在 $F_0$，并且属于这个有限集。为证后一个断言，仍令 $\zeta=\prod_i\sigma_i z$，令 $f$ 是 $\alpha$ 的本原整系数最小多项式，次数 $e\le d_0$。写 $N=[L:\mathbb Q]$，则
$$
 \prod_{\gamma\in\operatorname{Gal}(L/\mathbb Q)}
   \big(\gamma(\zeta\Delta_0)T-\gamma(\zeta\Delta_J)\big)
         =c f(T)^{N/e},\qquad 0\ne c\in\mathbb Z .
$$
左端系数整且有理，各根按同一重数出现，$c$ 的整性由本原多项式的乘法性得到。对 $f$ 记 $M(f)$ 为首项系数绝对值乘上各根的 $\max(1,|\alpha'|)$ 之积。于是
$$
 M(f)^{1/e}\le
 \left(\prod_\gamma|\gamma\zeta|\,
          \max\{|\gamma\Delta_0|,|\gamma\Delta_J|\}\right)^{1/N}
 \le D^r(\sqrt r H)^r=K_r .
$$
根的初等对称式给出各系数绝对值至多 $2^e M(f)\le(2K_r)^{d_0}$。故 $\mathcal B_r$ 的界不含 $L$ 的次数。

令 $\nu_r$ 为全部 $v\in\mathcal B_r^m$、$|\operatorname{supp}v|\le m-r+1$ 中 $|a\cdot v|$ 的最小非零值。集合允许变号，因为多项式 $f(-T)$ 的系数界相同。若 $\epsilon_{F_0}>0$，同第 2 节取 $r-1$ 列补 $Ma$，现在用 $\Delta_0$ 提出公因子，余下的线性式系数为带符号的子式比值。在 $G_0$ 上这些比值不变。因此
$$
 |\gamma\Delta_0|\,\nu_r\le(\sqrt r H)^{r-1}\sqrt r\,\epsilon_{F_0}
               \quad(\gamma\in G_0).
$$
另一方面 $\zeta\Delta_0$ 非零且整，故 $H_{\rm geo}(\Delta_0)\ge D^{-r}$。其余嵌入各有 $|\gamma\Delta_0|\le(\sqrt r H)^r$。令 $d=[F_0:\mathbb Q]$，则 $G_0$ 上的几何平均至少为 $D^{-rd}(\sqrt r H)^{-r(d-1)}$。合并得到
$$
                  \boxed{\epsilon_{F_0}\ge H\nu_r/K_r^{d_0}.}
\tag{6}
$$
若 $a$ 为代数向量，取其系数域和 $F_0$ 的合成域，在 (5) 的范数证明中只将固定这个合成域的嵌入计入小残差部分，便得到更直接的界。若 $a$ 任意实，(6) 的有限枚举需要判定与 $\mathcal B_r$ 中代数系数的确切零关系。对于固定旧域上各个不同的嵌入，可以分别选取固定系数和阈值，再取有限个阈值的最小值。

## 6. 有限核验范围

脚本按整数和有理数复算共轭行、最大子式的共同因子、本原坐标、非零线性式的行列式界及旧域上的子式比值。另检验给定有理系数取等和部分嵌入趋零的边界。有限例子不证明上述与次数无关的断言。
