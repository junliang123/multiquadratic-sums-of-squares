# 用一元多项式的导数估计平方项数

把符号取值换成 $`x_j\in\{0,1\}`$，使右端在 $`x=0`$ 处取最小值。若各次单坐标翻转带来的增量同阶，而最小值不大，一个次数受限的 $`r`$ 元平方表示必须有足够多的坐标。以下常数可直接用于[按半径标号的无限方格域](mq-boolean-rank.md)。

## 定量布尔引理（MQ-BOOLEAN-DERIVATIVE）

设 $`f:\{0,1\}^n\to\mathbb R^r`$ 每个坐标的唯一多线性多项式次数至多 $`k\ge1`$，且
$$
   \|f(x)\|^2=u+\sum_{j=1}^n w_j x_j,\qquad
             0\le u\le U,\qquad 0<c\le w_j\le C .
$$
令 $`\delta=\sqrt{U+c}-\sqrt U`$，$`A=\sqrt{U+C}+\sqrt U`$。则
$$
          r\ \ge\ \frac{n}{6(2k-1)^2}\frac{\delta^2}{A^2}.             \tag{1}
$$
即使 $`U,c,C,k`$ 随 $`n`$ 变化，也可在每个配置中使用其实际值。特别地，若 $`U,C`$ 有统一上界、$`c`$ 有正的统一下界，而 $`k=o(\sqrt n)`$，则 $`r\to\infty`$。

**证明。** 写 $`v_i=f(e_i)-f(0)`$。由三角不等式和 $`u\mapsto\sqrt{u+c}-\sqrt u`$ 单调递减，有 $`\|v_i\|\ge\delta`$。对任意布尔点，
$$
             \|f(x)-f(0)\|\le A\sqrt{|x|},\qquad |x|=\sum_jx_j .
$$
在原点两边都是零；在 $`|x|\ge1`$ 时用 $`\|f(x)\|\le\sqrt{U+C|x|}`$ 即可。

取独立均匀符号 $`\epsilon_h\in\{-1,1\}`$，令 $`a=(\epsilon_1,\ldots,\epsilon_r)/\sqrt r`$。对任意实向量 $`v`$，置 $`Z=\sum_h\epsilon_hv_h`$。展开得 $`\mathbb E Z^2=\|v\|^2`$，$`\mathbb E Z^4=3\|v\|^4-2\sum_h v_h^4\le3\|v\|^4`$。Hölder 不等式给出 $`(\mathbb E Z^2)^3\le(\mathbb E|Z|)^2\mathbb E Z^4`$，故 $`\mathbb E|\langle a,v\rangle|\ge\|v\|/\sqrt{3r}`$。令 $`J=J(a)=\{i:\langle a,v_i\rangle>0\}`$。利用对称性，
$$
    \mathbb E_a\sum_{i\in J}\langle a,v_i\rangle\ge\frac{n\delta}{2\sqrt{3r}},
                       \qquad \mathbb E_a|J|\le n/2.                    \tag{2}
$$

固定 $`a`$，令 $`X_i=0`$ 对 $`i\notin J`$，并让其余 $`X_i`$ 独立取值 $`1`$ 或 $`0`$，取 $`1`$ 的概率为 $`t`$。定义
$$
                  P(t)=\mathbb E_X\langle a,f(X)-f(0)\rangle .
$$
每个保留下来的 $`s`$ 次多线性单项式期望为 $`t^s`$。故 $`\deg P\le k`$，$`P(0)=0`$，而 $`P'(0)=\sum_{i\in J}\langle a,v_i\rangle`$。对 $`0\le t\le1`$，Jensen 不等式给出
$$
                       |P(t)|\le A\,\mathbb E_X\sqrt{|X|}\le A\sqrt{|J|t}.
$$
于是 $`Q(z)=P(z^2)/z`$ 延拓为次数至多 $`2k-1`$ 的奇多项式，在 $`[-1,1]`$ 上绝对值至多 $`A\sqrt{|J|}`$，且 $`Q'(0)=P'(0)`$。由下证的一元导数界，
$$
             P'(0)\le(2k-1)A\sqrt{|J|}.
$$
对 $`a`$ 再取期望，结合 (2) 和 $`\mathbb E_a\sqrt{|J|}\le\sqrt{n/2}`$，化简即得 (1)。

这里用到的是经典 Bernstein 多项式不等式的中点情形，可用 Lagrange 插值直接证明。令 $`m=2k-1`$，取 $`m+1`$ 个节点 $`z_j=\cos(j\pi/m)`$，$`0\le j\le m`$。因 $`m`$ 为奇数，节点两两取反且均非零；$`\Omega(z)=\prod_j(z-z_j)`$ 为偶多项式。第 $`j`$ 个 Lagrange 基多项式满足
$$
          \mathcal L_j'(0)=-\frac{\Omega(0)}{z_j^2\Omega'(z_j)} .
$$
节点递减，故这些导数依次交替变号。Chebyshev 多项式 $`T_m(\cos\theta)=\cos(m\theta)`$ 在节点上的值依次为 $`(-1)^j`$，并且 $`|T_m'(0)|=m`$。对 $`T_m`$ 作插值便得 $`\sum_j|\mathcal L_j'(0)|=m`$。再对任一次数至多 $`m`$ 的 $`Q`$ 插值，得 $`|Q'(0)|\le m\sup_{[-1,1]}|Q|`$，包括 $`k=1`$ 的情形。

## 用接近平方根的整数平移选取目标

沿用[奇素数惯性次数界的假设](mq-boolean-rank.md)：给定 $`d_j\equiv1\bmod 4`$ 的正平方自由数及独立翻号 $`\sigma_j`$，每个 $`J_j`$ 中的奇素数以 $`\sigma_j`$ 生成惯性，置 $`P_j=\prod_{q\in J_j}q`$。取 $`a_j`$ 为距离 $`\sqrt{d_j}`$ 最近的奇整数，令
$$
           t_j=(a_j+\sqrt{d_j})/2,\qquad S=\sum_jt_j^2,\qquad
           T(S)=\tfrac14\sum_j(a_j^2+d_j).
$$
$`t_j`$ 是整数，因为它与 $`(1+\sqrt{d_j})/2`$ 相差普通整数。固定正整数 $`L`$。设 $`k<n`$，并且任意 $`k+1`$ 个不同 $`P_j`$ 的乘积均大于 $`4^{k+1}L^2T(S)`$。则对任一整表示 $`L^2S=\sum_{h=1}^r y_h^2`$，由惯性迹估计，每个根在所选符号群上的函数次数至多为 $`k`$。这里每个 $`k+1`$ 重差分在对应奇素数处均整除其极大理想，非零时平方迹至少为这些 $`P_j`$ 的积，而由三角不等式至多为 $`4^{k+1}T(y_h^2)`$。这一步使用新的 $`T(S)`$，允许 $`k`$ 随配置增长。

取 $`D=\min_j d_j`$，将每个嵌入读出的 $`y_h`$ 除以正实数 $`L\sqrt D`$。取 $`x=0`$ 对应各 $`\sqrt{d_j}`$ 均取负号，翻到正号记为 $`x_j=1`$。独立性保证所有这些取值同时可达。所得 $`f`$ 满足引理，其参数可取
$$
    u=U=\frac1{4D}\sum_j(a_j-\sqrt{d_j})^2\le\frac{n}{4D},\qquad
    w_j=\frac{a_j\sqrt{d_j}}{D},\qquad c=\min_j w_j,\quad C=\max_j w_j. \tag{3}
$$
当 $`D\to\infty,\ n/D\to0`$，且 $`\limsup\max_jd_j/D\le B<\infty`$ 时，$`u\to0,\ c\to1,\ \limsup C\le B`$。于是 (1) 给出
$$
       \liminf\frac{(2k-1)^2\ell_K(L^2S)}{n}\ \ge\ \frac1{6B}.          \tag{4}
$$
正向的内积和迹问题只用于建立次数界；(3) 以后所用的不等式均在实向量空间中。

**被开方数大小悬殊时。** 设 $`D_*=\max_j d_j`$。如果 $`k<\lceil n/2\rceil`$，且任意 $`k+1`$ 个不同 $`P_j`$ 的乘积都大于 $`8\cdot4^{k+1}L^2nD_*`$，也能得到绝对常数乘 $`n/(2k-1)^2`$ 的长度下界。只保留最大的 $`n'=\lceil n/2\rceil`$ 个被开方数；它们因独立翻号而互异，所以最小值至少为 $`n'`$。对这些指标令 $`h_j=\lceil\sqrt{D_*/d_j}\rceil`$，将 $`t_j`$ 换成 $`h_j(a_j+\sqrt{d_j})/2`$，以其平方和重定义 $`S`$。由 $`1\le h_j^2d_j/D_*\le4`$ 及 $`|a_j-\sqrt{d_j}|\le1`$ 得
$$
 T(S)\le8nD_*,\qquad u\le\sum_{j}\frac{1}{d_j}\le1,\qquad
     \tfrac12\le w_j=\frac{h_j^2a_j\sqrt{d_j}}{D_*}\le6 .
$$
最后两端用 $`d_j\equiv1\bmod4,\ d_j>1`$，故 $`d_j\ge5`$。由惯性差分的迹下界，次数仍至多 $`k`$。在 (1) 中取 $`n',U=1,c=1/2,C=6`$ 即有
$$
   \ell_K(L^2S)\ge\frac{n}{12(2k-1)^2}
        \frac{(\sqrt{3/2}-1)^2}{(\sqrt7+1)^2}.
$$
该判据只需比较惯性素数积与 $`nD_*`$，允许所选 $`d_j`$ 之间没有统一的比值上界。

## 方格域上的显式线性常数与面积数量级

取[按半径排列模四余一素数的方格域](mq-boolean-rank.md)，保留两条分离的特殊边 2、3。在半径 $`R`$ 的原单行配置中，$`n=\lfloor R/2\rfloor`$，各方格边的半径为 $`R`$ 或 $`R+1`$。框 $`[-R,R]^2`$ 中有 $`4R(2R+1)`$ 条边，因此这些标号在模四余一素数列中的序号均为 $`8R^2+O(R)`$。由固定算术级数素数定理，任两边标号之比趋于 1。每个 $`d_j`$ 为四个边标号之积，故 (4) 中可取 $`B=1`$。写 $`H=R^2\log R`$，边标号均为 $`\Theta(H)`$，所以 $`D=\Theta(H^4)`$，而 $`T(S)=O(nH^4)`$。任选五个不同方格各自的一条惯性边，其素数积为 $`\Omega(H^5)`$。$`n/H\to0`$ 保证对每个固定 $`L`$ 最终均满足 $`k=4`$ 的严格次数界。由 (4)，
$$
                        \liminf_{R\to\infty}\frac{\ell_K(L^2 S)}n
                              \ge\frac1{294}.
$$
尤其对充分大的 $`R`$ 有 $`\ell_K(L^2S)\ge n/300`$，开始成立的半径可以依赖 $`L`$。同时 $`L^2 S=\sum_j(Lt_j)^2`$ 给出上界 $`n`$。

选取多行可使项数随 $`R^2`$ 增长。以 $`(2j,R+2h)`$ 为左下角取单位方格，其中 $`0\le j<\lfloor R/2\rfloor`$、$`0\le h<\lfloor R/200\rfloor`$。它们边两两不交，$`n=\lfloor R/2\rfloor\lfloor R/200\rfloor`$，半径介于 $`R`$ 与 $`1.01R+1`$。上述框内边数和固定模数素数定理给出边标号最大最小比的上极限至多 $`(1.01)^2`$，故 $`\limsup\max_j d_j/D\le(1.01)^8<2`$。仍有 $`n/H=O(1/\log R)\to0`$，五条惯性边的积同样足够排除五次项。在同一个域中，对每个固定 $`L`$，这组整平方和满足
$$
          \liminf_{R\to\infty}\frac{\ell_K(L^2S)}{n}
                  \ge\frac1{294(1.01)^8}>\frac1{320}.
$$
故对充分大的 $`R`$，实际最短整平方长度至少为 $`n/320`$，至多为 $`n`$。所有 $`\sqrt{d_j}`$ 均在最大二进不分歧子域 $`M`$，所以 $`L=2`$ 时同一下界也适用于惯性四线上的最短长度 $`m_4(4S)`$。这个应用使用方格边权在所选半径区间内的比较以及五重惯性积的不等式；对一般无限实多二次域，能否总找到满足两项条件的配置仍待证明。
