# 三个平移位置的行列式与半正定刚性

2026 年 12 月 17 日。项目内 AI 局部复核。[精确计算脚本](../../verification/mq-three-labels/identity.py) · [记录](../../verification/mq-three-labels/identity.json)。本项只证明下列矩阵命题，不涉及把实际竞争列化为这些矩阵的步骤。未作外部评审或形式化验证。

## 1. 行列式恒等式

设
$$
 H=\begin{pmatrix}u&v\\v&f\end{pmatrix},\qquad
 U_k=\begin{pmatrix}1&k\\0&1\end{pmatrix},\qquad
 E=\begin{pmatrix}1&0\\0&0\end{pmatrix},\qquad
 D=\begin{pmatrix}a&b\\c&d\end{pmatrix}.
$$
写 $\gamma=\det D$，$X_k=U_k H U_k^{\mathsf T}$ 与
$$
                   F(k)=X_k-D(X_k-\lambda E)D^{\mathsf T}.
$$
取三个位置 $k_1,k_2,k_3$，共用同一组 $H,D,\lambda$。记 $\Delta$ 为依次取 $(F_{11}(k_i),F_{12}(k_i),F_{22}(k_i))$ 作行的三阶行列式。中间坐标取非对角元本身。令 $V=\prod_{i<j}(k_j-k_i)$。则
$$
 \Delta=-f^2\left[f(1-\gamma)\big((1+\gamma)^2-(a+d)^2\big)
                        +\lambda c^2(1+\gamma)\right]V .
 \tag{1}
$$
特别地，当 $\gamma=1$ 时，
$$
                 \boxed{\Delta=-2\lambda c^2 f^2 V .}
 \tag{2}
$$
所以三个不同实位置的行向量线性相关且 $cf\ne0$ 时，行列式一的假设迫使 $\lambda=0$。

**证明。** 先将对称矩阵按上述顺序写成三维列。变换 $X\mapsto DXD^{\mathsf T}$ 的矩阵为
$$
 T=\begin{pmatrix}
 a^2&2ab&b^2\\
 ac&ad+bc&bd\\
 c^2&2cd&d^2
 \end{pmatrix},\qquad R=I-T .
$$
记 $e_j$ 为三维坐标向量。$F(k)$ 的坐标列是二次以下多项式，其常数项、一次项、二次项依次为
$$
   C_0=R(u,v,f)^{\mathsf T}+\lambda T e_1,\qquad
   C_1=R(2v,f,0)^{\mathsf T},\qquad C_2=fR e_1.
$$
原行列式为 $V\det(C_0,C_1,C_2)$。按列的多线性，
$$
      \det(C_0,C_1,C_2)=-f^3\det R
                   +\lambda f^2\det(T e_1,R e_2,R e_1).
$$
直接展开得 $\det R=(1-\gamma)((1+\gamma)^2-(a+d)^2)$。因 $Te_1=e_1-Re_1$，另一项中的行列式可将首列换成 $e_1$，余子式为
$$
                -(1-ad-bc)c^2-2ac^2d=-c^2(1+\gamma).
$$
代入即得 (1)，没有除以任何待定参数。

## 2. 零校正项

**命题。** 设 $H,D$ 为实矩阵，$H\succeq0$，$f>0$，$\det D=1$，$\lambda=0$。只要两个不同的实数 $k$ 使 $F(k)\succeq0$，就有 $D=\pm I$，于是对每个 $k$ 都有 $F(k)=0$。

若 $H$ 正定，则 $0\prec DX_kD^{\mathsf T}\preceq X_k$ 且两端行列式相等。用 $X_k^{-1/2}$ 作合同变换，所得正定矩阵两个特征值均至多一且乘积为一，故 $DX_kD^{\mathsf T}=X_k$。对第一个位置 $k_1$，矩阵 $Q=X_{k_1}^{-1/2}D X_{k_1}^{1/2}$ 属于 $\operatorname{SO}(2)$，并保持
$$
                    X_{k_1}^{-1/2}X_{k_2}X_{k_1}^{-1/2}.
$$
后者不是标量矩阵，因为两个 $X_k$ 的右下角均为 $f$，非对角元 $v+kf$ 不同。故 $Q$ 保持两条不同的实特征直线，只能为 $\pm I$。

若 $H$ 秩一，则 $X_k=f w_k w_k^{\mathsf T}$，其中 $w_k=(v/f+k,1)^{\mathsf T}$。半正定不等式使 $D w_k=\mu_k w_k$ 且 $|\mu_k|\le1$，将垂直于 $w_k$ 的向量代入即可先得到共线性。不同位置的两向量独立，故 $\mu_{k_1}\mu_{k_2}=\det D=1$。两个特征值同为一或同为负一，结论成立。

**假设边界。** 下面各例均取 $\lambda=0$。

* 若只要求 $f>0$ 而容许 $H$ 不定，取 $H=\operatorname{diag}(-2,1)$，$D=\operatorname{diag}(2,1/2)$。此时 $F(k)=\operatorname{diag}(3(2-k^2),3/4)$，在 $-1,0,1$ 三处均正定。
* 若 $f=0$，取 $H=E$ 和 $D=\operatorname{diag}(1/2,2)$。所有位置都有 $F(k)=3E/4$。
* 只取一个位置也不够。$H=I$，$D$ 为直角旋转时 $F(0)=0$，但 $D\ne\pm I$。
* 两点结论依赖方向保持。取 $H=\operatorname{diag}(3,1)$，$D$ 的两行为 $(0,2),(1/2,0)$，则 $\det D=-1$，$F(-1)=F(1)=0$，但 $F(0)=\operatorname{diag}(-1,1/4)$。

## 3. 计算范围

程序把 $a,b,c,d,u,v,f,\lambda,k_1,k_2,k_3$ 当作十一个独立变量，用稀疏整数多项式直接乘矩阵并展开三行行列式。式 (1) 两侧各有 108 个非零单项式，最高总次数为 12，逐项相减得零。对式 (2) 还核验一般行列式与特殊右端的差恰为
$$
         (\gamma-1)f^2\left[f\big((1+\gamma)^2-(a+d)^2\big)-\lambda c^2\right]V .
$$
这是对多项式恒等式所有系数的比较。

半正定部分另作有限核验。取 $2D$ 的四个条目为 $[-4,4]$ 内整数且 $\det(2D)=4$，共 364 个矩阵。取 $0\le u\le3$，$1\le f\le3$，$-3\le v\le3$ 的半正定整数 $H$，共 40 个。对 $k=-2,-1,0,1,2$ 共检查 72,800 次。程序也分别检验第 2 节的四组边界。有限样例与一般实矩阵上的证明分开。
