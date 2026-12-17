# 变行列式下的两支估计与面积一格

2026 年 12 月 17 日。项目内 AI 辅助推导、独立审读及有限计算，待外部同行评审和形式化验证。[固定行列式稿](../../research/open-directions/mq-quadratic-factors.md) · [紧格审读](../mq-close-primes/compact.md) · [原约化型及抵消例](../mq-quadratic-factors/forms.md) · [核验程序](../../verification/mq-density-blocks/lattice.py) · [记录](../../verification/mq-density-blocks/lattice.json)

## 1. 局部方程和分母

令 $w>1$ 为模四余一的奇平方自由数，$t=\omega(w)$，$m$ 为严格小于 $\sqrt w$ 的最大奇数。置
$$
 C=w-m^2,\qquad \delta=\sqrt w-m,\qquad
 \theta=\frac{m+\sqrt w}{2}.
$$
则 $4\mid C$，$0<\delta<2$，$0<C<4\sqrt w$，$\theta^2=m\theta+C/4$。本篇各显式常数均独立于 $C,t$。

取全实代数域 $L$，其每个有限子域在 $p\mid w$ 的各素位均不分歧。竞争域为向 $L$ 添入每个 $\sqrt p$ 的合成域。取 $L$ 由其余素数的平方根生成就得到最大实多二次域。给定 $N\ge1$ 和整数 $K\ge0$，令 $X_0,Z$ 为 $L$ 上等长有限整列，在各实嵌入的平方范数均至多 $N$。记 $S=X_0-KZ$，列平方为自内积。设竞争域中任意行数的整列 $Y'$ 满足
$$
                     Y'^2=(S+\theta Z)^2 .
$$

各新素根的翻号独立，因为任一非空子积在所含奇素位有奇赋值。列出 $1<a_j<b_j,\ a_j b_j=w$ 的全部 $h=2^{t-1}-1$ 个互补对。写
$$
 Y'=R+\theta V+\sum_{j=1}^h(c_j\sqrt{a_j}+d_j\sqrt{b_j}).
$$
所有系数列均在 $L$ 中。先在普通根式基上按翻号特征求和，每个根式分量的 $2^t$ 倍都整。除去根式仅在所含奇素位损失半步，底域的赋值是整数，故系数的 $2^t$ 倍仍整。若 $1,\sqrt w$ 的原系数为 $r_0,v_0$，则 $R=r_0-mv_0,\ V=2v_0$。于是
$$
            2^t R,\quad 2^{t-1}V,\quad 2^t c_j,\quad 2^t d_j
                         \quad\text{均整}.
$$
所有局部判断都可在有限定义域中进行。

对每对因子选一个 $P_j\in\operatorname{SL}_2(\mathbb Z)$，两行记作 $r_j,s_j$，具体取法见第 2 节。令
$$
 G_j=P_j^{\mathsf T}
       \begin{pmatrix}a_j&-m\\-m&b_j\end{pmatrix}P_j,\qquad
 z_{j,i}=P_j^{-1}(c_{j,i},d_{j,i})^{\mathsf T},\qquad
 C_j=\sum_i z_{j,i}z_{j,i}^{\mathsf T}.
$$
这里 $i$ 遍历竞争列的行，$C_j$ 在所有实嵌入下均半正定。记
$$
 A=Z^2-V^2,\qquad B=S\cdot Z-R\cdot V,\qquad E=S^2-R^2 .
$$
在固定 $\sqrt w$ 的翻号子群上平均平方，只有下标相同或互补的两个特征之积有非零均值。用 $\sqrt w=2\theta-m$ 比较系数，再用定义展开末式，得
$$
 \begin{aligned}
 mA+2B&=4\sum_j r_j C_j s_j^{\mathsf T},\\
 E+(C/4)A&=\sum_j\operatorname{tr}(G_j C_j),\\
 E+2KB+K^2 A&=X_0^2-(R+KV)^2\le N .
 \end{aligned}                                                     \tag{1}
$$
每个 $P_j^{-1}$ 为整矩阵，故向量 $u=(A,B,E,(C_j)_j)$ 乘 $4^t$ 后各项均整。对称矩阵只取三个坐标，维数 $3+3h$。前两式的系数依赖于 $w$ 和选定的基，在同一块中不随 $K$ 或见证变化。

## 2. 变行列式的格基

对某一对略去下标，取面积一格
$$
 \Lambda_{a,b}=
 \left\{\left(u/\sqrt b,\sqrt a\,u-\sqrt b\,v\right)^{\mathsf T}
                     \mid u,v\in\mathbb Z\right\}.
$$
假定每个互补对的格最短非零长度至少 $\rho$，其中 $0<\rho\le1/4$。选一个最短格向量为第一列。其整数坐标本原，故可补成格基，使原整数坐标矩阵 $P$ 的行列式为一。第二列沿第一列平移到平行分量至多为第一列长度的一半。令
$$
 M=\begin{pmatrix}1/\sqrt b&0\\\sqrt a&-\sqrt b\end{pmatrix}P
    =\begin{pmatrix}x\\y\end{pmatrix},\qquad
 x=r/\sqrt b,\quad y=\sqrt a\,r-\sqrt b\,s .
$$
若首列长 $\lambda$，则次列长的平方介于 $\lambda^2$ 与 $\lambda^{-2}+\lambda^2/4$，故 $\lambda^2\le2/\sqrt3$。由 $\det M=-1$，
$$
 \|M^{-1}\|_F^2=\|M\|_F^2\le\lambda^{-2}+5\lambda^2/4\le2\rho^{-2}.
 \tag{2}
$$
下标 $F$ 表示矩阵各项平方和的平方根。又因
$$
          r/\sqrt b=(1,0)M,\qquad s/\sqrt a=(1,-1/\sqrt w)M ,
$$
用 (2) 分别估计正向与逆向，得到
$$
 \rho/2\ \le\ \|r\|/\sqrt b,\ \|s\|/\sqrt a\ \le\ 2/\rho .       \tag{3}
$$
该下界无需另设 $w$ 与 $\rho$ 的增长关系。

精确配方
$$
            G=Cx^{\mathsf T}x+(y-\delta x)^{\mathsf T}(y-\delta x)
$$
给出 $\det G=C$ 和 $\operatorname{tr}G\le(2C+10)\rho^{-2}$。在 (1) 中 $G$ 的系数可能随 $\sqrt w$ 增长。控制实际行 $u$ 时应当使用下面的两支界。

## 3. 总迹界没有额外的互补对数因子

固定 $L$ 的任一实嵌入。令 $\theta_\pm=(m\pm\sqrt w)/2$，在同一欧氏直和空间内定义
$$
 T_\pm=\left(R+\theta_\pm V,\
               (\sqrt{a_j}\,c_j\pm\sqrt{b_j}\,d_j)_{1\le j\le h}\right).
$$
在取 $\sqrt w$ 正负号的两个陪集上分别平均，得到
$$
             \|T_\pm\|^2=\|S+\theta_\pm Z\|^2 .
$$
事实上，陪集代表可能将某个互补对整体变号，平方范数不变。这里选择上述一致的整体符号，便于将两支相加减。

令 $H=N(K+2)^2$。由 $-1<\theta_-<0$ 和 $0<\theta_+<\sqrt w$，
$$
       \|T_-\|\le\sqrt H,\qquad \|T_+\|\le\sqrt{wH}.
$$
由首分量取差和小支界，$\|V\|\le2\sqrt H,\ \|R\|\le3\sqrt H$。其余分量取和再除以 $2\sqrt w$，并保留小支，得
$$
 \sum_j\|c_j/\sqrt{b_j}\|^2\le H,\qquad
 \sum_j\|\sqrt{a_j}\,c_j-\sqrt{b_j}\,d_j\|^2\le H .
$$
对每一行，$M_j z_{j,i}$ 的两坐标恰是这两组列的相应条目。由 (2) 和柯西不等式，
$$
 \boxed{\ \sum_j\operatorname{tr}C_j\le4\rho^{-2}H,\qquad
        |A|\le4H,\quad |B|\le7H,\quad |E|\le9H.\ }                \tag{4}
$$
这些估计同时覆盖所有共轭、任意竞争行数和任意 $t$。公分母 $4^t$ 和坐标维数仍随 $t$ 增长。

若全部 $C_j=0$，则混合列都为零。在 $m>14\cdot4^t H$ 时，(1) 第一式迫出 $A=0$，否则非零整元 $4^tA$ 在某个共轭下绝对值至少一。继而 $B=E=0$。翻转一枚新素根，记为 $\sigma$，则 $V=(Y'-\sigma Y')/\sqrt w$ 在二处整，奇处用 $2^{t-1}V$ 整。故 $V$ 和 $R=Y'-\theta V$ 都整，$X'=R+KV,\ Z'=V$ 恢复原两列的 Gram 矩阵。该大小条件下每个失败见证都有某个共轭满足 $\sum_j\operatorname{tr}C_j\ge4^{-t}$，因为非零总迹乘 $4^t$ 后整。

## 4. 总和恒等式和有理近似

令 $U$ 为 (1) 前两式共同核内的任一实子空间。对 $U$ 的任一点，展开 $G_j$ 后一次消去混合项，有
$$
 \begin{aligned}
 D_*&=\sum_j(a_j r_j C_j r_j^{\mathsf T}
                    + b_j s_j C_j s_j^{\mathsf T})\\
    &= E+(C/4)A+\tfrac m2(mA+2B)
     = E+\tfrac{w+m^2}4 A+mB .
 \end{aligned}                                                   \tag{5}
$$
若各 $C_j\succeq0$，则 $D_*\ge0$，所以 $A\ge-4(E+mB)/(w+m^2)$。若另有 $A=0,\ B\le0$，则 $0\le D_*\le E$。总迹为一时，写 $C_j=D_jD_j^{\mathsf T}$，每个 $D_j$ 为实二阶方阵。此时必有 $h\ge1$，最长的一列长度至少为 $1/\sqrt{2h}$。选取该列所在的 $j$，将该列归一成单位列 $z$，得
$$
       |s_j z|\le\sqrt{2hE/b_j},\qquad |r_j z|\le\sqrt{2hE/a_j}.
 \tag{6}
$$
不要求各个混合内积单独为零。

对网格近似可直接使用 (5)。设 $w\le W$，试验点 $u'=(0,B',E',(H_j)_j)$ 中 $B'\le0$，$H_j=D_jD_j^{\mathsf T}$，总迹在 $[1/2,2]$。若该点到 $U$ 的坐标无穷范数距离至多 $\eta$，则
$$
             D_*(u')\le E'+(16h+2)W\rho^{-2}\eta .
$$
事实上，每项二阶对称矩阵误差的算子范数至多 $2\eta$，由 (3) 左端的总误差至多 $16hw\rho^{-2}\eta$。右端三个系数的绝对值之和不超过 $2w$，且 $m B'\le0$。取 $\eta\le\rho^2/((16h+2)W)$，最长列长度至少 $1/(2\sqrt h)$，故 (6) 可将分子 $2hE$ 换成 $4h(E'+1)$。该推导只要求近似点的矩阵半正定，无需投影回 $U$ 后仍半正定。

## 5. 精确有限检查

[程序](../../verification/mq-density-blocks/lattice.py)用 Python 3.10 以上标准库，无参数重建[记录](../../verification/mq-density-blocks/lattice.json)，传入 `--check` 逐字节比较。记录含脚本原始字节的 SHA-256。格内积乘 $b$ 后写成 $x+y\sqrt w$，符号先按正负分支，再比较整数平方。整数剪切和带符号交换得到满足首列不长于次列、两倍内积绝对值至多首列平方的基。此时首列最短，因为整数系数组合 $(i,j)$ 的长度平方至少为首列平方乘 $i^2-|ij|+j^2$。

* 枚举 $5\le w\le4097$ 的全部平方自由且模四余一的数，另取 $w=a(a+4)$，$a=1009,65537,1000001$。共 832 个块、928 个非平凡互补对。用满足格最短长度下界的最大二幂倒数 $\rho\le1/4$，后三块的 $\rho^{-1}$ 分别为 $16,128,512$。逐对核查 (2)、(3)、配方、(1)、(4)、(5)。取 $X_0=0,Z=2,K=(m-1)/2$，由
  $$
        (1+\sqrt w)^2=(\sqrt a+\sqrt b)^2+(a-1)(b-1)
  $$
  把末项写成单位平方的相应份数，得到 $A=4$ 的实际表示。这里 $K$ 随 $m$ 变化。
* 取素数表 $5,13,17,29,37,41,53,61,73,89$ 的前 $t=1,2,3,5,8,10$ 项，令 $w$ 为其乘积。把 $\prod_{p\mid w}\frac{1+\sqrt p}{2}$ 的全部 $n=2^t$ 个翻号像作为竞争列。因各 $p\equiv1\bmod4$，每一项都整。平方和为 $N=\frac1n\prod_{p\mid w}(p+1)$，可取 $X_0$ 为 $N$ 个一，$Z=0$。程序按符号特征核对两陪集投影。每个互补对的矩阵为 $P_j^{-1}P_j^{-\mathsf T}/n$，且 $A=-4/n,\ B=2m/n,\ E=N-(1+m^2)/n$。分别取 $K=0,2,17$ 核查。大量单位行只通过数量参与计算。
* $w=1105$ 上使用两个[实际抵消例](../mq-quadratic-factors/forms.md)。一例以两个混合内积 $1/4,-1/4$ 相消得到 $A=B=0$。另一例为 $\theta^2+14^2+10^2=(\theta+2)^2+(\sqrt5-\sqrt{221})^2$，对应 $(A,B,E)=(0,-2,292)$。按本次格基总迹为 $289$。归一后以步长 $2^{-40}$ 近似矩阵因子、$\sqrt{-B}$ 和 $E$，核对坐标误差不超过 $1/884000$ 及放宽条带。

上述计算没有枚举所有竞争表示，也不构成任何无穷序列的密度证明。
