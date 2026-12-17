# 上剪切下的秩一方向与正性

2026 年 12 月 17 日。项目内 AI 数学推导和复核。[计算脚本](../../verification/mq-three-lattices/rigidity.py) · [精确记录](../../verification/mq-three-lattices/rigidity.json) · [前版三行行列式](../mq-three-labels/identity.md)。本文只证明固定矩阵下的代数引理，未验证从任意竞争表示得到固定矩阵的步骤。尚无外部评审或形式化验证。

## 1. 记号与位置数

令 $e_1,e_2$ 为标准列向量，写
$$
     U_t=\begin{pmatrix}1&t\\0&1\end{pmatrix},\qquad
     p_r=(r,1)^{\mathsf T},\qquad n_r=(1,-r),\qquad E=e_1e_1^{\mathsf T}.
$$
取实对称半正定矩阵 $H,C_1,\ldots,C_m$，以及 $D_j\in\operatorname{SL}_2(\mathbb R)$，假定
$$
          f=H_{22}=\sum_j f_j>0,\qquad f_j=(C_j)_{22},
          \qquad z_j=(D_j)_{21}\ne0 .
$$
称 $f_j>0$ 的项为活动项。令
$$
                 F(t)=U_t H U_t^{\mathsf T}-
                  \sum_j D_j U_t C_j U_t^{\mathsf T}D_j^{\mathsf T}.
$$
这里全部矩阵与所说的方向均固定，只有 $t$ 改变。每个坐标是次数至多二的多项式，因此只要三个不同位置的 $F(t)$ 落在同一指定线性子空间，全部实位置都落在其中。这个插值论证不延拓半正定性。下文只在明确指定的实际位置要求 $F(t)\succeq0$。

## 2. 一条秩一方向

**引理一。** 若所有 $F(t)$ 都属于 $\mathbb R p_r p_r^{\mathsf T}$，则 $F(t)\preceq0$ 对所有 $t$ 成立。若某个 $t_0$ 满足 $F(t_0)\succeq0$，则每个非活动项均有 $C_j=0$，每个活动项均有秩一且
$$
          e_2^{\mathsf T} D_j U_{t_0} C_j e_2=\nu_j f_j,\qquad
          \nu_j=n_r D_j e_1 .
 \tag{1}
$$
特别地，$t_0=0$ 给出 $e_2^{\mathsf T}D_j C_j e_2=\nu_j(C_j)_{22}$。整个余项满足
$$
         F(t)=-(t-t_0)^2\left(\sum_j f_j z_j^2\right)p_rp_r^{\mathsf T} .
 \tag{2}
$$
所以至多一个位置可以半正定，且该位置余项为零。

**证明。** 记 $n=n_r$，设行向量 $q_j=e_2^{\mathsf T}D_j$，$a_j=nD_j$。由 $nF(t)=0$ 得到两个恒等式。先比较 $nF(t)n^{\mathsf T}$ 的二次项，再对 $nF(t)e_2$ 求导，得到
$$
 \sum_j f_j\nu_j^2=f,\qquad
 f=\sum_j\left(\nu_j q_j U_t C_j e_2+z_j a_j U_t C_j e_2\right).
$$
因为 $a_j U_t$ 和 $q_j U_t$ 组成的两行行列式为一，首坐标分别为 $\nu_j,z_j$，所以
$$
             \nu_j q_j U_t C_j e_2-z_j a_j U_t C_j e_2=f_j .
$$
结合 $\sum f_j=f$，得 $\sum_j\nu_j q_j U_t C_j e_2=f$。这是对各 $C_j$ 所给半内积作柯西不等式时的交叉项。直接配方可保留等号条件。写 $w_j(t)=q_jU_t-\nu_j e_2^{\mathsf T}$，便有
$$
                -F_{22}(t)=\sum_j w_j(t) C_j w_j(t)^{\mathsf T}\ge0 .
 \tag{3}
$$
因 $p_r$ 的第二坐标是一，$F_{22}(t)$ 就是余项在该直线上的系数。

若 $F(t_0)\succeq0$，则 (3) 右侧每项为零。由半正定性，$w_j(t_0)C_j=0$。右乘 $e_2$ 即得 (1)。行 $w_j(t_0)$ 的首坐标 $z_j$ 非零，故活动项的秩只能为一。非活动项因半正定必为 $(C_j)_{11}E$，此时 (3) 的对应项等于 $(C_j)_{11}z_j^2$，只能有 $C_j=0$。最后
$$
             w_j(t)=w_j(t_0)+(t-t_0)z_j e_2^{\mathsf T}
$$
给出 (2)。此证明没有除以 $\nu_j$ 或 $f_j$。

## 3. 两条不同的秩一方向

**引理二。** 只取一个矩阵 $C$ 和 $D$，再假定 $H_{12}=C_{12}$。给定 $r\ne s$，若全部 $F(t)$ 属于 $\operatorname{span}\{p_rp_r^{\mathsf T},p_sp_s^{\mathsf T}\}$，则
$$
              H=C,\qquad D\mathbb R p_r=\mathbb R p_r,\qquad
                           D\mathbb R p_s=\mathbb R p_s .
 \tag{4}
$$
特别地，写 $H-C=\lambda E$ 时有 $\lambda=0$。

**证明。** 在二维对称矩阵的三维空间内，上述平面恰由 $n_r F(t)n_s^{\mathsf T}=0$ 定义。令
$$
  x=t+H_{12}/f,\quad
  \delta_H=\det H/f^2,\quad \delta_C=\det C/f^2,\qquad
  (\nu_i,\omega_i)=n_iD\quad (i=r,s).
$$
两端先除以 $f$，得到二次多项式恒等式
$$
             (x-r)(x-s)+\delta_H
               =(\nu_r x+\omega_r)(\nu_s x+\omega_s)
                    +\delta_C\nu_r\nu_s .
 \tag{5}
$$
二次项给 $\nu_r\nu_s=1$。由行列式一，有 $\nu_r\omega_s-\nu_s\omega_r=r-s$。两边的判别式因此分别为
$$
       (r-s)^2-4\delta_H,\qquad
       (\nu_r\omega_s-\nu_s\omega_r)^2-4\delta_C(\nu_r\nu_s)^2 .
$$
两者相等给出 $\det H=\det C$。因 $f>0$ 且非对角元相同，必有 $H=C$。又由 (5) 的一次项及行列式分别有
$$
       \omega_r/\nu_r+\omega_s/\nu_s=-r-s,\qquad
       \omega_s/\nu_s-\omega_r/\nu_r=r-s .
$$
于是 $n_iD=\nu_i n_i$，其核线 $\mathbb R p_i$ 被 $D$ 保持。证毕。

**正性检验。** 令 $X=U_{t_0}H U_{t_0}^{\mathsf T}$。若 $F(t_0)\succeq0$，由 (4) 有 $DXD^{\mathsf T}\preceq X$。特别在 $t_0=0$ 时，比较的是 $DHD^{\mathsf T}$ 与 $H$。

* 若 $H$ 正定，两个矩阵行列式相同。用 $X^{-1/2}$ 作合同变换，所得正定矩阵的特征值均至多一而乘积为一。因此 $DXD^{\mathsf T}=X$。于是 $D$ 共轭于平面旋转，又保持实直线，只能为 $\pm I$，这与 $D_{21}\ne0$ 矛盾。
* 若 $H$ 秩一，$X=f p_xp_x^{\mathsf T}$，其中 $x=t_0+H_{12}/f$。在垂直于 $p_x$ 的方向比较两端，得 $Dp_x=\mu p_x$，且 $|\mu|\le1$。这时只推出像线不变和该线上的收缩界。由 (4)，$D$ 有两条独立实特征线，特征值乘积为一。因 $D\ne\pm I$，恰有一条线的特征值模小于一。故只有当 $p_x$ 在该线上时才可能半正定，至多有一个实际位置。

## 4. 位置数的边界

已知整条曲线的线性约束时，两个不同位置的半正定性足以排除以上两种情形。若线性约束也仅来自位置采样，三个不同位置就足够，前提是三处共用同一组矩阵和方向。各点给出不同输入时，必须另证能固定参数。这里不能直接用不同输入做插值。

**一个真实位置可以有非零余项。** 取 $r=0,s=1$，$H=C=e_2e_2^{\mathsf T}$，
$$
               D=\begin{pmatrix}2&0\\3/2&1/2\end{pmatrix}.
$$
矩阵 $D$ 沿 $p_0,p_1$ 的特征值分别为 $1/2,2$。直接相乘得
$$
               F(t)=\tfrac34(1-t)^2 p_0p_0^{\mathsf T}
                          -3t^2 p_1p_1^{\mathsf T}.
$$
所以 $F(0)$ 半正定且非零。在秩一情形不能从等行列式推出保持原矩阵。

**两个样点不能代替恒等式。** 取 $r=2,s=-2$，
$$
       H=\begin{pmatrix}16&-2\\-2&4\end{pmatrix},\quad
       C=\begin{pmatrix}1&-2\\-2&4\end{pmatrix},\quad
       D=\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
$$
按 $(11,12,22)$ 排列，$F(0)=(12,-4,3)$，$F(1)=(12,4,3)$，均正定且满足 $F_{11}=4F_{22}$。但 $F(2)=(20,12,-5)$，已经离开这个平面。此时 $\lambda=15$。

## 5. 有限计算与恒等式的范围

脚本用整数稀疏多项式逐系数比较七个等式，包括单项的混合导数、配方、活动项的判等式和两方向的判别式。对 $D$ 的行列式保留一般因子，代入一即得证明所用的情形。另以有理数检验一方向的 1,400 个位置和两方向的 3,360 个位置。一方向中 700 个位置含有额外的非活动项。两方向中 240 个位置余项半正定，均为非零秩一矩阵。这些样例只检验所选矩阵，实参数的结论由前面的证明给出。
