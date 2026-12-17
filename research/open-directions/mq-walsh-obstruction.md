# Walsh 降层界的尖锐例与单项检验的局限

2026 年 12 月 17 日。项目内 AI 辅助研究补遗，待外部评审和形式化验证。[Walsh 主稿](mq-walsh-descent.md) · [私有素数稿](mq-private-descent.md) · [可变例外集](mq-moving-exceptions.md) · [有限检验](../../verification/mq-walsh-descent/bent.py) · [记录](../../verification/mq-walsh-descent/bent.json)

**结论。** 即使每个生成字有私有奇素数，且所有字都模四余一，单根式的最小代价随层数一致趋于无穷，仍不足以保证所有允许类型的有界元素落入同一个有限前缀。下面的类型只用辅助字的共享部分，反例元素的常数坐标为零，最大绝对共轭甚至可趋于零。另一个参数选择表明，秩为 $r$ 的 Walsh 界中因子 $2^{r/2}$ 对每个正偶数 $r$ 都不能减小。

这里审查的是降层方法的一个条件。反例没有给出任何指定平方和的第二种表示，也不排除改用其他主字或方法证明平方长度结论。

## 1. 记号与需要比较的界

在有理数上取有限组正、奇、平方自由的生成字 $w_i\equiv1\bmod4$，每字至少有一枚素数不在其余字中出现。用 $v$ 表示下标集的二元向量，记 $d_v$ 为相应各字素因子集合的对称差，$d_0=1$。私有素数保证所有平方类独立。$S$ 是共享素数的平方自由积。记

$$
 G_v=\gcd(S,d_v),\qquad R_S(v)=\frac{d_v}{G_v^2},\qquad
 H(x)=\max_\sigma|\sigma x|.
$$

若 $Sx^2$ 是代数整数，称 $x$ 为 $S$ 型。单项 $\sqrt{d_v}/G_v$ 是 $S$ 型，它的平方高度为 $R_S(v)$。一般 $x=\sum_v \beta_v\sqrt{d_v}$ 取 $\beta_v\in\mathbb Q$，其支撑记作 $\mathcal A=\{v:\beta_v\ne0\}$。

为明确“尖锐”所指，先在本例所需的有理底域上重证比较式。令 $\nu(d)$ 计数 $d$ 中模四余三的不同素因子，置
$$
 Q(v)=\nu(d_v)/2+\nu(G_v)\pmod 2,\qquad \eta_v=(-1)^{Q(v)} .
$$
因 $d_v\equiv1\bmod4$，第一项为整数。由对称差计数，$Q(v+u)-Q(v)-Q(u)=\nu(\gcd(d_u,d_v))\bmod2$。这是交替双线性型，其矩阵为 $B_{ij}=\nu(\gcd(w_i,w_j))\bmod2$。记秩为 $r$。对任意非零 $S$ 型 $x$ 有
$$
 \min_{v\in\mathcal A}\sqrt{R_S(v)}\le 2^{r/2}H(x).
 \tag{1}
$$

### 1.1 二进整性与符号

记 $\chi_z(v)=(-1)^{z\cdot v}$，$\alpha_v=\beta_vG_v$。$x$ 在二上各处整，当且仅当
$$
 f(z)=\sum_v \eta_v \alpha_v\chi_z(v)
 \tag{2}
$$
对每个 $z$ 在二处整。以下用多仿射插值验证。对出现的每枚奇素数 $p$，置 $\epsilon_p=\mathbf1_{p\equiv3\bmod4}$，$s_p=\mathbf1_{p\mid S}$，取
$$
 t_p=(-1)^{s_p\epsilon_p}\,\mathrm i^{\epsilon_p}\sqrt p/p^{s_p},
 \qquad \mathrm i^2=-1.
$$
允许进入辅助复数域验算整性。因 $t_p^2=(-1)^{\epsilon_p}p^{1-2s_p}\equiv1\bmod4$ 在二处成立，$(1\pm t_p)/2$ 在二处整。它们是首一多项式 $X^2-X+(1-t_p^2)/4$ 的根。换成 $t_p^{-1}$ 也成立。由定义
$$
 \prod_{p\mid d_v}t_p=\eta_v\sqrt{d_v}/G_v .
$$

于是 $x=F((t_p)_p)$，其中 $F(X)=\sum_v\eta_v\alpha_v\prod_{p\mid d_v}X_p$。$F$ 在符号立方体上的值恰为 (2) 的值，因为每组素数符号的选择给出一个字符，而私有素数可独立改变各字的符号。记本次有限素数集为 $\mathcal D$，对任意多仿射多项式 $P$ 有
$$
 P(Y)=\sum_{\xi\in\{\pm1\}^{\mathcal D}}
 P(\xi)\prod_p\frac{1+\xi_pY_p}{2},
$$
因此若所有 $f(z)$ 在二处整，则 $x$ 在二处整。反过来，将插值用于 $P(X)=F((t_pX_p)_p)$。它在立方体上的值为 $x$ 的共轭，代入 $Y_p=\pm t_p^{-1}$ 即得全部 $f(z)$ 的二进整性。

若 $x$ 为 $S$ 型，则在每个奇素数处，将各翻号共轭乘以相应字符后取平均可提取 $\beta_v\sqrt{d_v}$，平均的分母是二幂。因此每个单项仍满足该奇处的类型赋值界。由于 $\beta_v$ 为有理数，$v_p(\beta_v)\ge-1$，且只有 $p\mid G_v$ 时才允许负值。故 $\alpha_v$ 在所有奇处整，(2) 是整数。

### 1.2 由秩得到高度因子

写 $\mathbb E$ 为二元向量空间上的均匀平均，置
$$
 g(z)=\sum_v \alpha_v\chi_z(v),\qquad
 h(z)=\sum_v \alpha_v\sqrt{R_S(v)}\chi_z(v).
$$
$h(z)$ 正是 $x$ 的共轭。记 $\widehat\eta(z)=\mathbb E_v\eta_v\chi_z(v)$。展开平方，按两变量之差 $u$ 分组，内层求和在 $Bu\ne0$ 时为零，得
$$
 \widehat\eta(z)^2=\mathbb E_u\mathbf1_{Bu=0}(-1)^{Q(u)}\chi_z(u).
$$
$Q$ 在核上为线性函数，故此值为零或 $2^{-r}$。由 $\sum_z\widehat\eta(z)^2=1$ 有 $\sum_z|\widehat\eta(z)|=2^{r/2}$。关系 $g(z)=\sum_t\widehat\eta(t)f(z+t)$ 给出 $\mathbb E|g|\le2^{r/2}\mathbb E|f|$。设 $D_0=\min_{\mathcal A}\sqrt{R_S(v)}$。由正交性及 $f$ 取整数值，
$$
 D_0\mathbb E|f|\le D_0\mathbb E f^2
 \le\sum_v \alpha_v^2\sqrt{R_S(v)}
 =\mathbb E(gh)\le H(x)2^{r/2}\mathbb E|f| .
$$
$x\ne0$ 使 $\mathbb E|f|>0$，即得 (1)。

## 2. 构造一个秩为 $k$ 的块

取正偶数 $k$，记 $m=2^k$，$1<L\le m$，$\lambda=L^{1/m}$。取任意 $0<\varepsilon\le2^{-3k}$。下面所有选取均可避开预先给定的任意有限素数集。

用 $\mathbb F_2^{k+1}$ 中非零向量 $u$ 作标签，记标准基为 $e_j$。为每个标签选择两个大于一的奇平方自由数 $a_u,b_u$。所有 $2(2^{k+1}-1)$ 个数两两互素，且满足

$$
 \lambda<a_u/b_u<\lambda(1+\varepsilon),\qquad b_u\equiv1\bmod4 .
 \tag{3}
$$

令
$$
 \mathcal P=\{e_j:1\le j\le k\}
 \ \cup\ \{e_{2j-1}+e_{2j}:1\le j\le k/2\}.
$$
要求 $a_u\equiv3\bmod4$ 当且仅当 $u\in\mathcal P$。第 $k+1$ 个坐标留作附加坐标，不参与以上配对。

**选数理由。** 逐个标签处理，用 $M$ 表示四乘以当前须避开的全部奇素数之积。在模 $M$ 下指定一个与 $M$ 互素、模四符合要求的剩余类。取充分大的模四余一素数 $b_u$ 避开已用素数。这样的素数任意大，因对有限素数集的乘积 $P$，$(2P)^2+1$ 的每个素因子均在集合外且模四余一。由于 $\log m/m$ 在 $m\ge4$ 上递减，$\lambda\le\sqrt2$，所求 $a_u$ 的区间在 $(b_u,2b_u)$ 内，故自动与 $b_u$ 互素。

区间长度 $X=\lambda\varepsilon b_u$，在指定类中有 $X/M+O(1)$ 个整数。若含某个平方因子 $p^2$，则 $p\nmid M$，由中国剩余定理相应个数至多 $X/(Mp^2)+1$。对 $p\le\sqrt{2b_u}$ 求和，坏数至多
$$
 \frac XM\sum_{n\ge3}n^{-2}+O(\sqrt{b_u})
 \le\frac{X}{2M}+O(\sqrt{b_u}).
$$
这里 $M,k,L,\varepsilon$ 都在取 $b_u$ 前固定，所以可取到所需的 $a_u$。选完一对，将其素因子加入回避集再继续。

定义 $k+1$ 个核心字和一个辅助字
$$
 w_j=\prod_{u_j=1}a_ub_u \quad(1\le j\le k+1),
 \qquad S=\prod_{u\ne0}b_u,\qquad w_{k+2}=cS ,
$$
其中 $c>mS$ 是一枚未用的模四余一素数，也可用未用的此类素数的平方自由积。前 $k$ 个字各含恰好两个 $\mathcal P$ 标签，第 $k+1$ 个不含，故所有字均模四余一。$a_{e_j}$ 的素因子是第 $j$ 字的私有素数，辅助字有私有部分 $c$。每个 $b_u$ 同时出现在核心字和辅助字中，所以 $S$ 正好是辅助字的共享部分。不存在仅靠引入新私有分母而降低高度的情形。

### 2.1 全部非空单项的代价

对核心下标 $v\in\mathbb F_2^{k+1}$，暂省略辅助位零。记 $U_v=\{u:u\cdot v=1\}$。有
$$
 d_v=\prod_{u\in U_v}a_ub_u,\qquad
 G_v=\prod_{u\in U_v}b_u,\qquad
 R_S(v)=\prod_{u\in U_v}a_u/b_u .
$$
只要 $v\ne0$，恰有 $m$ 个标签被选中。因此
$$
 L<R_S(v)<L(1+\varepsilon)^m .
 \tag{4}
$$
若同时选入辅助字，且允许 $v=0$，则 $d'=cS\oplus d_v$（即取两个素数集的对称差），$\gcd(S,d')=S/G_v$，直接得
$$
 \frac{d'}{\gcd(S,d')^2}=\frac{c\,d_v}{S}>m.
 \tag{5}
$$
由此对所有非空下标均有严格下界 $L$。把允许类型换成 $S$ 的任一因子，分母减小，下界仍成立。

### 2.2 相位与秩

每个 $b_u$ 含偶数枚模四余三的素数，故 $\nu(G_v)\equiv0\bmod2$。在两核心字的交集中，只须计算来自 $\mathcal P$ 的标签个数模二。每对 $2j-1,2j$ 的非对角交集恰含其中一个，其他不同坐标的交集不含。对角元均为零。第 $k+1$ 个核心字和辅助字对应的两行两列为零。因此 $B$ 是 $k/2$ 个
$\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$ 的直和，再添两个零方向，秩恰为 $k$。

记 $v=(y,1)$，$y\in\mathbb F_2^k$，仍不取辅助字。由极化公式，相位限制到这个仿射片为
$$
 Q(y,1)=\sum_{j=1}^{k/2} y_{2j-1}y_{2j}+\ell(y)+a
 \quad\text{于 }\mathbb F_2 ,
$$
其中 $\ell$ 线性。即使标签用合数实现，模四余三的素因子数也只会通过附加的仿射项改变此式。写 $\eta(y)=(-1)^{Q(y,1)}$，则
$$
 \left|\sum_{y\in\mathbb F_2^k}\eta(y)(-1)^{z\cdot y}\right|=2^{k/2}
 \qquad(z\in\mathbb F_2^k).
 \tag{6}
$$
因为每对变量求和时，$\sum_{a,b\in\mathbb F_2}(-1)^{ab+pa+qb}=2(-1)^{pq}$。这是平坦 Walsh 谱，也称 bent 函数的性质。

## 3. 无常数项的有界组合

取
$$
 x=\frac1m\sum_{y\in\mathbb F_2^k}
       \eta(y)\frac{\sqrt{d_{(y,1)}}}{G_{(y,1)}} .
 \tag{7}
$$

这里没有零下标，亦没有常数项。只翻第 $k+1$ 个核心字会把 $x$ 变成 $-x$。附加坐标的作用在于让整个支撑都满足 (4)，同时保持完整的 $k$ 维平坦谱。

在每个奇处，因 $m$ 是二幂，(7) 的每个加项都是局部 $S$ 型，加法保持该条件。对二处用 (2)，把 (7) 中 $\sqrt{d_{(y,1)}}$ 的系数乘以 $G_{(y,1)}$ 和相位后恰为 $1/m$。所以 (2) 在三组坐标 $z=(z',z_0,z_*)$ 上的值为
$$
 \frac{(-1)^{z_0}}m\sum_y(-1)^{z'\cdot y}
     =(-1)^{z_0}\mathbf1_{z'=0},
$$
其中 $z'$ 有 $k$ 位，$z_0$ 是附加坐标，$z_*$ 属于辅助字。这给出二处整性，从而 $Sx^2$ 整。这里没有从 (7) 中减去任何带二幂分母的常数。

每个实嵌入的值由 (7) 中各项乘上 $(-1)^{z'\cdot y+z_0}$ 得到。由 (4) 写
$$
 \sqrt{R_S(y,1)}=\sqrt L(1+\delta_y),\qquad
 0<\delta_y<(1+\varepsilon)^{m/2}-1\le m\varepsilon .
$$
最后一步由二项展开与几何级数比较，因 $m\varepsilon\le1/16$。将所有 $\delta_y$ 暂置零，由 (6) 所得每个共轭的绝对值都等于 $\sqrt{L/m}$。恢复误差后，所有实嵌入 $\sigma$ 一致满足
$$
 \left|\frac{|\sigma x|}{\sqrt{L/m}}-1\right|
             \le m^{3/2}\varepsilon\le 2^{-3k/2}.
 \tag{8}
$$
另一方面，共轭平方平均为 $m^{-2}\sum_y R_S(y,1)>L/m$，故 $H(x)>\sqrt{L/m}$。

现在固定任一正偶数 $k$。用 (1)、(4)、(8) 得
$$
 1\le\frac{2^{k/2}H(x)}
               {\min_{v\in\mathcal A}\sqrt{R_S(v)}}
   <1+m^{3/2}\varepsilon .
$$
同样适用于分母取块内全部非空下标的最小值，因 (5) 给出同一严格下界。$\varepsilon$ 可任意小，故每个秩 $k$ 上 (1) 的因子 $2^{k/2}$ 都最优。事实上，本节有理底域上的正秩情形只能任意接近一。若支撑有多项，则各 $R_S(v)$ 分属不同平方类，第 1.2 节中以 $D_0$ 代替各项权重的那一步严格。若只有一项，(2) 给出 $|\alpha_v|\ge1$，故 $H(x)\ge D_0$，也不能在 (1) 中取等。

## 4. 无限排列中的单项发散与降层失败

令 $k=2,4,6,\ldots$，每块避开以前所有素因子，依次列出其核心字及辅助字，取这些根式生成的实多二次域 $K$。给第 $k$ 块选 $1<L_k\le2^k$，$L_k\to\infty$。用 $S_k,x_k$ 表示 (7) 对应的类型和元素。允许类型族取所有有限多个 $S_k$ 的乘积，空积也包括在内。它们就是从全部辅助字的共享部分取得的有限对称差。甚至允许这些乘积的任意因子，下面结论不变。

给定任意非空有限下标集 $I$，把其在各块的部分记为 $I_k$。因为不同块素因子不交，对任一允许类型 $T$ 有
$$
 \frac{d_I}{\gcd(T,d_I)^2}
 =\prod_{I_k\ne\varnothing} R_{\gcd(T,S_k)}(I_k)
 >\prod_{I_k\ne\varnothing}L_k .
$$
所以当 $\max I\to\infty$，所有非空单项代价对 $T$ 一致趋于无穷。另一方面，$x_k$ 具有 $S_k$ 型，且非零。翻转本块附加坐标将其变号而固定前面所有块，故这些元素不可能全在同一个有限前缀内。两种选择有如下不同作用。

- $L_k=2^k$ 给出 $1<H(x_k)\le1+2^{-3k/2}$，展示单项代价与秩因子的临界比例。
- $L_k=2^{k/2}$ 给出 $H(x_k)\le 2^{-k/4}(1+2^{-3k/2})\to0$，而所有单项代价仍一致发散。

即使只允许单个辅助字的共享部分及空类型，反例已经存在。这里 $S_k$ 随块变化，不能由此推断固定分母，特别是整类型下的有界元素也有这种行为。[可变例外集判据](mq-moving-exceptions.md)有额外的逐字下界和有界例外数，本例没有推翻该判据。

## 5. 有限精确检验

[Python 3.10 以上标准库脚本](../../verification/mq-walsh-descent/bent.py)取 $k=2,4,6$，各自测试 $L=2^k$ 与 $L=2^{k/2}$。全部标签 $a_u,b_u$ 在有限例中直接取素数，以试除验证，辅助私有部分用许多模四余一素数的积。以整数幂比较 (3) 的严格不等式。每组保留素数列表摘要，完整列表由脚本确定性重建。

- 六块共检查 666 个非空平方类、139776 次极化恒等式及 139264 次跨两块的交积公式。各块都逐点核对 (2)、(6)，对各根式用整数平方根给出步长 $2^{-80}$ 的包围区间，计入所有舍入误差后检查 (8) 和高度严格下界。
- 另对 $k=2,4$ 的四个模型直接构造 $Sx^2$ 的首一整系数消去多项式。写 $e_y=S\oplus d_{(y,1)}$，则 $Sx^2=m^{-2}(\sum_y\eta(y)\sqrt{e_y})^2$。在整数根式格中展开 $m^2(X-Sx^2)$，逐个对前 $k$ 个坐标与翻号后的多项式相乘。最后检查每个系数均被 $m^{2m}$ 整除，除后首项为一、次高系数与迹相符。这样不使用二进判据也能在这四个模型中直接核对整性，所得次数分别为 4 和 16。

运行并核对[带脚本 SHA-256 的记录](../../verification/mq-walsh-descent/bent.json)可用

~~~sh
py -3 -B verification/mq-walsh-descent/bent.py --check
~~~

有限检验只涵盖上述模型。无穷族、最优常数与降层失败依赖前述证明。
