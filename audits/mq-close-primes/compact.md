# 近素数对的紧格情形与共同尾关系

2026 年 12 月 17 日。项目内 AI 辅助推导与核查。[系数整性](pair.md) · [共轭行空间](../mq-three-lattices/orbit.md) · [核验脚本](../../verification/mq-close-primes/compact.py) · [计算记录](../../verification/mq-close-primes/compact.json)

本篇只处理下面的面积一格的最短长度有统一正下界的情形。核心是先抽取一个对所有固定平移都适用的子列，再把随位置变化的实际行放到同一个有限维空间中。未作外部同行评审或形式化验证。

## 1. 设定与量词

取不同奇素数 $p,q$，令 $w=pq$，$m$ 为严格小于 $\sqrt w$ 的最大奇数。写
$$
 \theta=\frac{m+\sqrt w}{2},\qquad D=\frac{m^2-w}{4},
 \qquad \theta^2=m\theta-D .
$$
记 $\Omega$ 为全体正整数平方根的合成域，$F$ 为其中由 $p,q$ 以外的素数平方根生成的域。考虑
$$
 \Lambda_{p,q}=\left\{\left(\frac a{\sqrt q},\sqrt p\, a-\sqrt q\, b\right)^{\mathsf T}
                              : a,b\in\mathbb Z\right\}.
$$
这里 $\sqrt p,\sqrt q$ 取正实值。给定 $N\ge1$，允许取任意等长的有限整列 $X,Z\in\mathcal O_F^d$，其平方范数在每个嵌入下都不超过 $N$。记 $X^2=X\cdot X$。取正整数 $K$，令
$$
 S=X-KZ,\qquad Y=S+\theta Z .
$$
对于任意有限行数的竞争列 $Y'\in\mathcal O_\Omega^{d'}$，要求 $Y'^2=Y^2$。按四个特征唯一地写成
$$
                  Y'=R+\theta V+c\sqrt p+d_1\sqrt q             \tag{1}
$$
且右侧四列的条目在 $F$。下面称 $K$ 可用，若对全部上述输入和竞争列都有
$$
          c=d_1=0,\qquad
          \operatorname{Gram}(R+KV,V)=\operatorname{Gram}(X,Z).  \tag{2}
$$
在 $pq\equiv1\bmod4$ 的算术应用中，$\theta$ 整，且 (2) 中的 $R+KV,V$ 也整。几何证明只需 $D$ 有理，对 $pq\equiv3\bmod4$ 时的原始输出整性不另作断言。

**紧格结论。** 给定 $\eta>0$ 和一列 $\min(p,q)\to\infty$ 的素数对，若每个 $\Lambda_{p,q}$ 的最短非零长度至少为 $\eta$，可抽取一个无限子列和一个常数 $K_0$，使每个固定整数 $K\ge K_0$ 在该子列的充分晚处均可用。起始下标可依赖 $K$，不依赖竞争列的行数、系数域的次数或具体输入。这里不假设 $p/q$ 有正的上下界。

因此任给一个无界的正整数集合 $\mathcal T$、正整数 $b$ 和间隔 $L>0$，存在固定有限集 $\mathcal T_0\subset\mathcal T$，当 $\min(p,q)$ 足够大且格满足同一下界时，$\mathcal T_0$ 中至少有 $b$ 个彼此距离超过 $L$ 的可用位置。否则先在 $\mathcal T$ 中选一列间隔超过 $L$ 的递增位置，依次取前 $i$ 个位置内不足 $b$ 个可用点的反例，令最小素数随 $i$ 趋于无穷。在紧格结论给出的子列上选其中超过 $K_0$ 的 $b$ 个固定位置，晚到足以同时实现它们即矛盾。这一步只给有限选择，未给常数的有效数值。

## 2. 从竞争列到两条线性关系

在 $p,q$ 处，$F$ 的每个有限子域都不分歧，且两次翻号在 $\Omega/F$ 中独立。与[局部审读第 2 节](pair.md)相同，先按 $1,\sqrt w,\sqrt p,\sqrt q$ 投影。乘四后各根式分量都整，除去根式只在对应的奇素位损失半步，系数在不分歧域中，故四倍系数仍整。将前两项改写成 (1) 时若原系数是 $a_0,b_0$，则 $R=a_0-m b_0,\ V=2b_0$，所以
$$
                    4R,\quad 2V,\quad 4c,\quad 4d_1
$$
均为整列。

在任意给定的 $F$ 的实嵌入上考虑四种翻号。令 $\theta_\pm=(m\pm\sqrt w)/2$，有 $-1<\theta_-<0$，$0<\theta_+<\sqrt w$。同号两支和异号两支分别取半和及半差，得到
$$
 \|R+\theta_\pm V\|,\ \|\sqrt p\,c\pm\sqrt q\,d_1\|
              \le \sqrt N\,(1+|\theta_\pm-K|).
$$
先固定 $K$。相减后除以 $\sqrt w$，再用小支，得
$$
 \|R\|+\|V\|+\|c/\sqrt q\|+\|d_1/\sqrt p\|
                +\|\sqrt p\,c-\sqrt q\,d_1\|\ll_{N,K}1 .         \tag{3}
$$
这里控制的是整列的欧氏范数。常数无须乘上行数。

取格的一组有界基。具体地，以最短向量起首，它本原，可补成一组格基，第二列沿首列约化。若首列长 $l$，第二列长至多 $\sqrt{l^{-2}+l^2/4}$ 且不短于首列，所以 $\eta\le l\le(4/3)^{1/4}$。选符号使下式中的整数矩阵行列式为一，写
$$
 M_i=\begin{pmatrix}r_i\\ s_i\end{pmatrix}\in\mathrm{SL}_2(\mathbb Z),\qquad
 P_i=\begin{pmatrix}1/\sqrt{q_i}&0\\ \sqrt{p_i}&-\sqrt{q_i}\end{pmatrix} M_i
     =\begin{pmatrix}r_i/\sqrt{q_i}\\ y_i\end{pmatrix},
 \qquad y_i=\sqrt{p_i}\,r_i-\sqrt{q_i}\,s_i .
$$
下标 $i$ 标记素数对，$r_i,s_i,y_i$ 是行向量。实格基 $\det P_i=-1$，$P_i,P_i^{-1}$ 的元素均一致有界。取子列使 $P_i$ 收敛，极限仍可逆，故存在非零行向量 $\ell$ 满足
$$
        r_i/\sqrt{q_i}\longrightarrow\ell,\qquad
        s_i/\sqrt{p_i}=r_i/\sqrt{q_i}-y_i/\sqrt{w_i}
                      \longrightarrow\ell .                    \tag{4}
$$
特别地，两条整数行都是本原的，长度都趋于无穷。

对 (1) 逐行以 $M_i$ 为基，写 $(c,d_1)^{\mathsf T}=M_i(U_1,U_2)^{\mathsf T}$，这里每个分量代表一整列。设 $C=\operatorname{Gram}(U_1,U_2)$。由整幺模性，$4U_1,4U_2$ 整。由 (3) 和 $P_i^{-1}$ 的界，$\|U_1\|,\|U_2\|\ll_{N,K,\eta}1$。特别地，在所有嵌入下 $C$ 半正定且有界，$16C$ 整。另记
$$
    A=Z^2-V^2,\qquad B=S\cdot Z-R\cdot V,\qquad E=S^2-R^2 .
$$
对 $Y'^2$ 平均同时翻号以消去奇次交叉项，再比较 $1,\theta$ 的系数。因 $\sqrt w=2\theta-m$，得到
$$
 \begin{aligned}
       m_i A+2B &=4r_i C s_i^{\mathsf T},\\
       E-D_i A &=p_i r_i C r_i^{\mathsf T}
                +q_i s_i C s_i^{\mathsf T}-2m_i r_i C s_i^{\mathsf T}.
 \end{aligned}                                                   \tag{5}
$$
这些关系的系数有理。实际行还满足
$$
             E+2KB+K^2 A=X^2-(R+KV)^2\le N .                   \tag{6}
$$
式 (5)、(6) 都对每个同步共轭成立。两式中 $E$ 是标量，非系数域。

## 3. 先选子列，再固定平移

把 $z=(A,B,E,C_{11},C_{12},C_{22})$ 看作六维行。由 (3) 及格基界，对每个固定 $K$，$16z$ 的全部坐标都是有共同共轭界的代数整数。由此，全部同步共轭的实张成空间 $V(z)$ 只有有限多种。

具体地，选最大独立共轭行组。在有限正规闭包中，任一自同构把这组基行送到同一空间的另一组基行，故最大阶子式之比有理。对 $16z$ 的行取子式。若两非零子式之比为既约 $a/b$，则它们是 $a,b$ 分别乘同一非零代数整数。取该整元绝对值至少一的一个共轭可界住 $|a|,|b|$，因为子式有共同的绝对共轭界。用一个非零子式所在的列将基行归一化，其余坐标都是上述比值或零。这给出有限多种空间，包括秩零情形。详见[共轭行空间证明](../mq-three-lattices/orbit.md)第 3 节。

对每个 $i$ 记 (5) 移项后的两条线性泛函为 $L_i,L_i'$。先不固定 $K$，在 (4) 的所有无限子列 $I$ 中取一个使
$$
             \mathcal W=\operatorname{span}_{\mathbb R}
                         \{L_i,L_i':i\in I\}
$$
维数最小的子列。每个无限 $I'\subseteq I$ 的两条关系合起来都张成同一个 $\mathcal W$，因为张成空间包含在 $\mathcal W$ 中且维数不能降低。仅取原序列的稳定尾张成空间不够，交替出现的两组关系可以在不同子列上各自降低维数。

现在固定任意 $K$。若某个 $V(z)$ 在 $I$ 中无限多个下标上能被某份见证实现，则每个这样的下标的两条关系均消去这个空间的全部共轭行。由上述选择，这个空间包含于
$$
               \mathcal H=\bigcap_{i\in I}\big(\ker L_i\cap\ker L_i'\big).
$$
其余类型各只在有限多个下标上出现，类型数也有限。故对这个固定 $K$，**充分晚时所有实际见证和它们的共轭行均属于同一 $\mathcal H$**。这里包含了在同一位置变更域、输入或行数后的全部可能见证。起始下标可以依赖 $K$。空间 $\mathcal H$ 已先行选定，不依赖 $K$。

## 4. 半正定锥的归一截面

任取 $z\in\mathcal H$，在 (5) 第一式中除以 $\sqrt{w_i}$ 并取 $i\to\infty$。由 (4) 得
$$
                       A=4\ell C\ell^{\mathsf T}.                \tag{7}
$$
若 $C=0$，由 (7)、(5) 依次得 $A=B=E=0$。若 $C\succeq0$，则 $A\ge0$。考虑
$$
   \mathcal P=\{z\in\mathcal H:C\succeq0,\ \operatorname{tr}C=1\}.
$$
这是紧集。确实，$C$ 有界且闭，(7) 确定 $A$，再固定 $I$ 中任一指标，用 (5) 确定 $B,E$，三者均为 $C$ 的连续函数。若截面为空，已直接排除所有非零半正定 $C$。

**边界。** 在 $\mathcal P$ 上若 $A=0$，则 $C\ell^{\mathsf T}=0$，$C$ 秩一。由 (5) 得 $B=2r_i C s_i^{\mathsf T}$，所以
$$
 0\le y_i C y_i^{\mathsf T}
 =p_i r_i C r_i^{\mathsf T}+q_i s_i C s_i^{\mathsf T}-\sqrt{w_i}\,B .
$$
为取得所需的下界，要利用前两项非负，将同一等式写为
$$
          B\ge -y_i C y_i^{\mathsf T}/\sqrt{w_i}
                 \ge -\|y_i\|^2/\sqrt{w_i}.
$$
$y_i$ 一致有界，故 $B\ge0$。若 $B=0$，写 $C=u u^{\mathsf T}$，$u$ 为固定单位列。则对每个 $i\in I$，$r_i u=0$ 或 $s_i u=0$。固定直线上若有本原整数行，则至多有互为相反数的两条。这与两行长度都趋于无穷矛盾。因此
$$
                     A=0\quad\Longrightarrow\quad B>0
                           \qquad(z\in\mathcal P).               \tag{8}
$$

**一致增长。** 存在 $\lambda\ge0,\beta>0$，使 $\mathcal P$ 上 $B+\lambda A\ge\beta$。否则对每个正整数 $j$ 取一点使 $B+j A\le0$。由 $B$ 有界且 $A\ge0$，在任一收敛子列的极限上都有 $A=0,B\le0$，违反 (8)。令 $M=\max_{\mathcal P}|E|$。当 $K\ge 2\lambda$，
$$
              E+2KB+K^2 A\ \ge\ 2\beta K-M .                  \tag{9}
$$
取 $K_0$ 足够大，使 $K\ge K_0$ 时 (9) 严格大于 $16N$。

固定这样的 $K$，再取第 3 节给出的充分晚下标。若实际见证有 $C\ne0$，则 $16\operatorname{tr}C$ 为非零全正整元。取一个同步共轭使 $\operatorname{tr} C\ge1/16$。把该行整体除以 $\operatorname{tr}C$ 得到 $\mathcal P$ 中一点，按 (9) 再乘回即与 (6) 矛盾。因此 $C=0$，也就有 $c=d_1=0$，$A=B=E=0$。逆平移给出 (2)。

若 $pq\equiv1\bmod4$，则 $\theta$ 整。由 $2V$ 整和
$V=(Y'-\sigma_p Y')/\sqrt w$，其中 $\sigma_p$ 只翻转 $\sqrt p$，得 $V$ 在奇素位和二处均整。于是 $R=Y'-\theta V$ 也整。至此证明紧格结论。

## 5. 可精确核验的截面与真实边界例

为避免和列 $c$ 混淆，本节用 $c_0=1$ 或 $3$。对正整数 $n$ 写
$$
 p=4n^2+c_0,\qquad q=4(n+1)^2+c_0,\qquad
 m=4n(n+1)+c_0,\qquad r=(1,-n-1),\quad s=(1,-n).
$$
有 $pq=m^2+4c_0<(m+2)^2$，故 $D=-c_0$。这些格的指定基行列式绝对值为一，两列为
$$
 \left(1/\sqrt q,\sqrt p-\sqrt q\right)^{\mathsf T},\qquad
 \left(-(n+1)/\sqrt q,n\sqrt q-(n+1)\sqrt p\right)^{\mathsf T}.
$$
第一列长度平方小于五。第二列的第一坐标绝对值小于 $1/2$，第二坐标绝对值为
$c_0(2n+1)/(n\sqrt q+(n+1)\sqrt p)\le3c_0/8$。因此基的 Gram 迹小于七，行列式为一，最短非零长度平方大于 $1/7$。这个几何计算不需要 $p,q$ 为素数。

将 $r,s$ 代入 (5)。第一式是 $n$ 的至多二次多项式恒等条件，任意三个不同 $n$ 即可比较所有系数。第二式右侧等于 $4C_{11}+c_0 C_{22}$，可由 $2nr-2(n+1)s=(-2,0)$ 和 $r-s=(0,-1)$ 直接算出。因此共同解恰为
$$
    C_{12}=0,\quad A=C_{22},\quad
    B=2C_{11}-c_0 C_{22}/2,\quad E=4C_{11}.
$$
迹为一的半正定截面是线段，两端分别对应 $C_{11}=1$ 和 $C_{22}=1$。其上
$$
             E+2KB+K^2A=4(K+1)C_{11}+K(K-c_0)C_{22}.
$$
例如 $N=8$ 时，$K\ge32$ 已使两端都严格大于 $16N$。

边界 $A=0,B=2$ 还能由真实整平方表示实现。对上式中恰为素数的 $p,q$，取 $K=1$，$X=(2,2)^{\mathsf T},Z=(1,0)^{\mathsf T}$，有 $N=8$ 且
$$
             (\theta+1)^2+2^2=(\theta-1)^2+(\sqrt p+\sqrt q)^2.
$$
因 $p+q-2m=4$，两边相等。右侧第二行的非平凡根式分量给 $C=\operatorname{diag}(1,0)$，确实违反 (2)。这说明不能仅由格紧就跳过大平移的选择。这里不声称两条二次多项式同时取素有无穷多解。

## 6. 核验范围

[脚本](../../verification/mq-close-primes/compact.py)使用 Python 3.10 及以上标准库，无参数重建[计算记录](../../verification/mq-close-primes/compact.json)，带 `--check` 逐字节复算。记录包含脚本原始字节的 SHA-256。

* 对 $c_0=1,3$ 各取八个试除确认的素数对，检查指定基的紧性界，再从标准基做整剪切约化。以 $q$ 乘格内积后只需比较 $a+b\sqrt{pq}$ 的符号，全部用整数运算。对每个约化基再核查 120 个邻近非零整数向量。另逐个核对上述两份整平方表示的系数。
* 每族枚举全部 56 组三个不同的参数，核对关系秩为四、共同核由两端张成。另以 $C=\operatorname{diag}((j+\sqrt2)^2,1)$，$2\le j\le9$ 作共轭行样本，比较有理部分和根号二系数张成的空间。此处只测试线性方程，未断言每个抽象行都来自实际竞争列。
* 两个截面各取 17 个等距点，对 $1\le K\le64$ 共核验 2,176 次线性目标值和端点公式。有限程序未枚举全部行空间、任意次数的系数域或无穷多个素数对。
