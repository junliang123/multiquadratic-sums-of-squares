# 只翻转新素根时的相对恢复与同时密度

2026 年 12 月 17 日。项目内 AI 辅助推导及有限复算，尚未作外部评审或形式化验证。[前稿](../../research/open-directions/mq-density-blocks.md) · [两支估计](../mq-density-blocks/lattice.md) · [几何计数](../mq-density-blocks/count.md) · [素数池](../mq-density-blocks/primes.md) · [程序](../../verification/mq-hereditary/relative.py) · [记录](../../verification/mq-hereditary/relative.json)

## 1. 相对密度引理

记 $\Omega=\mathbb Q(\sqrt n:n\ge1)$，$L_D=\mathbb Q(\sqrt p:p\text{ 为素数且 }p\nmid D)$。对列 $T$ 写 $T^2=T\cdot T$，输入界指每个实嵌入下的列平方范数上界。

取[素数池估计](../mq-density-blocks/primes.md)第 2 节的固定绝对常数 $L>1$，使 $[X,LX]$ 中模四余一的素数个数 $\asymp X/\log X$。有充分大的绝对常数 $c_0$，使下述结论对所有整数 $t\ge1$ 成立。设
$$
 s_t=\lceil\exp(c_0t2^t)\rceil,\qquad
 X\ge\exp(s_t^2),\qquad R=X^{1/(40s_t)},\qquad
 Q=\lfloor R\rfloor,\quad H=R^{s_t}=X^{1/40}.
$$
从池中等概率无放回取 $t$ 枚素数，记乘积为 $B$。以至少 $1-R^{-2}$ 的概率，**同一个 $B$ 对以下全部 $A$ 同时有效**。

取任意平方自由整数 $1\le A\le R$，$A\equiv1\bmod4$，置 $w=AB$。因为 $R<X$，有 $(A,B)=1$、$\sqrt A\in L_B$。令 $m$ 是严格小于 $\sqrt w$ 的最大奇数。存在 $[R,H]$ 内一段 $\lceil R\rceil$ 个连续整数 $K$，对每个这样的 $K$ 置 $n=m-2K$。则对所有等长的 $\mathcal O_{L_B}$ 上整列 $X_0,Z$，只要输入界均为 $Q$，以及任何行数的 $\mathcal O_\Omega$ 上整列 $Y'$，都有
$$
\begin{split}
 (2Y')^2=(2X_0+(n+\sqrt w)Z)^2
 \quad\Longrightarrow\quad
 &2Y'=V+(n+\sqrt w)W,\quad V,W\text{ 为 }L_B\text{ 上的列},\\
 &\operatorname{Gram}(V,W)=\operatorname{Gram}(2X_0,Z).
\end{split}                                                       \tag{1}
$$
特别地可限于 $\mathcal O_{L_w}$ 输入。位置段可以依赖 $A,B$，不依赖输入、竞争列及行数。因 $m\ge\sqrt X-2$、$R\le K\le X^{1/40}$，有 $n>0$ 且 $\sqrt w-n>2R>4\sqrt Q$。引理只给出相对域中的列和 Gram 矩阵，整数环中的恢复另需论证。末节给出 $W$ 不整的实例。

## 2. 相对分母和符号

在 $L_B$ 上只翻转 $B$ 中的 $t$ 个素根。任意有限底层在这些奇素位不分歧，非空素数子积在所含素位有奇赋值，故翻号全部独立。将 $Y'$ 唯一写为 $\sum_{d\mid B} f_d\sqrt d$。按特征投影得 $2^t f_d\sqrt d$ 整。在 $p\mid d$ 处除去根式至多损失半步，底层赋值是整数，故 $2^t f_d$ 仍整。

置 $\theta=(m+\sqrt w)/2$、$S=X_0-KZ$。列出 $1<d_j<e_j$、$d_je_j=B$ 的全部 $h=2^{t-1}-1$ 对，按 $d_j$ 递增排序。令
$$
 a_j=d_j,\qquad b_j=Ae_j,\qquad
 U=f_1-m f_B/\sqrt A,\quad W=2f_B/\sqrt A,\quad
 c_j=f_{d_j},\quad g_j=f_{e_j}/\sqrt A .
$$
于是 $a_jb_j=w$、$X\le a_j<b_j$，且
$$
             Y'=U+\theta W+\sum_j(c_j\sqrt{a_j}+g_j\sqrt{b_j}).
$$
列 $U,W,c_j,g_j$ 同乘 $2^t\sqrt A$ 后均整。相应二次量的一个公分母为 $4^t A$。即使 $A$ 有很多素因子，维数和二的幂只按 $t=\omega(B)$ 计。

固定 $L_B$ 的实嵌入 $\sigma$，置 $\epsilon_A=\sigma(\sqrt A)/\sqrt A$。在 $\sqrt w$ 取符号 $\epsilon$ 的延拓中，$B$ 的总符号为 $\chi_B=\epsilon\epsilon_A$。故 $d_j$ 和 $Ae_j$ 的符号之积为 $\chi_{d_j}\epsilon_A\chi_{e_j}=\epsilon$。在这个陪集上平均时，只有相同或互补特征的乘积保留。以下对各系数省写 $\sigma$，根号写正实值，令 $\theta_\epsilon=(m+\epsilon\sqrt w)/2$，便有
$$
 \|U+\theta_\epsilon W\|^2+
      \sum_j\|\sqrt{a_j}\,c_j+\epsilon\sqrt{b_j}\,g_j\|^2
               =\|S+\theta_\epsilon Z\|^2.                       \tag{2}
$$
尤其在 $\epsilon_A=-1$ 时也成立。若直接把 $\chi_B$ 当作 $\epsilon$，会在这类嵌入上互换两支。

为每对固定 $P_j\in\mathrm{SL}_2(\mathbb Z)$，行记作 $r_j,s_j$。对每一位置将 $(c_{j,i},g_{j,i})^{\mathsf T}$ 乘 $P_j^{-1}$，把所得列的自外积相加为 $C_j$。各实嵌入下 $C_j\succeq0$。令
$$
 \alpha=Z^2-W^2,\qquad\beta=S\cdot Z-U\cdot W,\qquad
 \gamma=S^2-U^2 .
$$
将 (2) 两支相减、相加，再展开平移，得
$$
\begin{aligned}
 m\alpha+2\beta&=4\sum_j r_j C_j s_j^{\mathsf T},\\
 \sum_j(a_j r_j C_j r_j^{\mathsf T}+b_j s_j C_j s_j^{\mathsf T})
        &=\gamma+m\beta+\frac{w+m^2}{4}\alpha,\\
 \gamma+2K\beta+K^2\alpha&=X_0^2-(U+KW)^2\le Q .
\end{aligned}                                                     \tag{3}
$$
前两式的系数不随位置 $K$ 改变。取向量 $u=(\alpha,\beta,\gamma,(C_j)_j)$，每个矩阵只保留三个独立坐标。设
$$
           M=3+3h,\qquad D=4^t A\le R^3 .
$$
则 $Du$ 的坐标为代数整数。

## 3. 所有共轭的界和相对恢复

取 $\rho=R^{-2}$。先略去某个所列互补对的面积一格
$$
 \{(u_1/\sqrt b,\sqrt a\,u_1-\sqrt b\,u_2)^{\mathsf T}:u_1,u_2\in\mathbb Z\}
$$
最短长小于 $\rho$ 的块。其余块每对选最短本原向量补基，次向量沿首向量平移约化，得到上述 $P_j$。由[两支估计](../mq-density-blocks/lattice.md)第 2 节，
$$
 M_j=\begin{pmatrix}r_j/\sqrt{b_j}\\ \sqrt{a_j}\,r_j-\sqrt{b_j}\,s_j\end{pmatrix},
 \qquad \|M_j^{-1}\|_F^2=\|M_j\|_F^2\le 2\rho^{-2}.
$$
取 $H_0=Q(K+2)^2$。因 $-1<\theta_-<0$，$0<\theta_+<\sqrt w$，(2) 右边在负支至多 $H_0$、正支至多 $wH_0$。将两个首分量相减得 $\|W\|\le2\sqrt{H_0}$，再由负支得 $\|U\|\le3\sqrt{H_0}$。其余分量在直和空间内相加后除以 $2\sqrt w$，得 $\sum_j\|c_j/\sqrt{b_j}\|^2\le H_0$。连同负支界和 $M_j^{-1}$ 的界，
$$
      \sum_j\operatorname{tr}C_j\le4\rho^{-2}H_0,\qquad
      |\alpha|\le4H_0,\quad|\beta|\le7H_0,\quad|\gamma|\le9H_0 .    \tag{4}
$$
这些估计覆盖任意共轭和行数。

由 $w\ge X^t$，有 $m\ge R^{20s_t}-2$，取 $c_0$ 足够大时，对 $0\le K\le H$ 一律有 $m>14D H_0$。若各 $C_j=0$，则 $m\alpha+2\beta=0$。非零代数整数 $D\alpha$ 必有一个共轭绝对值至少一，由 (4) 得矛盾。故 $\alpha=\beta=\gamma=0$，各混合列也全零。此时取 $V=2(U+KW)$ 即得 (1)。特别地 $t=1$ 时无互补对，上述窗口内每个位置都成功。此时还有简单的有限判据。只翻转素数 $B$，由 $Y'$ 减其像得 $\sqrt{AB}W$ 整，故 $\sqrt A W$ 整而 $A\alpha$ 整。两支估计直接给 $|\beta|\le7H_0$，故只需 $m>14 A Q(K+2)^2$ 就可推出相对恢复。[三层单素数例](../../verification/mq-hereditary/tower.py)用稍宽的常数 18。反之，失败见证必有某个非零 $C_j$，由总迹非负且乘 $D$ 后整，某个共轭满足
$$
                     \tau=\sum_j\operatorname{tr}C_j\ge1/D .      \tag{5}
$$

## 4. 前段空间与一次方向选择

以下设 $t\ge2$。令
$$
        D_0=(100M)^6,\quad b_0=20D_0,\quad
        T_i=R^{b_0^i}\quad(0\le i\le M).
$$
选 $c_0$ 使所有 $t$ 均有 $R\ge\max(8,2^t)$、$s_t\ge10D_0 b_0^{M+1}$。这是因为 $\log(10D_0 b_0^{M+1})=O(t2^t)$，且 $\log R\ge s_t/40$。从 $\lceil T_i\rceil$ 起各取 $\lceil R\rceil$ 个连续整数，末端至多 $3T_i\le H$。

若没有成功段，则每段选一个失败位置及见证。把每个见证的向量 $u$ 及全部共轭作为一组行。由 (5) 及总维数 $M$，必有 $i\ge1$，使第 $i$ 组全部落入此前各组的实张成空间 $\mathcal U$。对于当前块，$\mathcal U$ 在 (3) 前两式的核中。

记 $T=T_{i-1}$。前段各 $K\le3T$，乘 $D$ 清分母后的坐标共轭绝对值至多
$$
           9D\rho^{-2}Q(3T+2)^2\le 111 T^{10}\le T^{13}.
$$
因 $M\le T^2$，所有最大阶子式共轭至多 $M!T^{13M}\le T^{15M}$。取极大独立行组。对同一组行的两个非零同阶最大子式，商为有理数，因为在共同正规闭包中共轭只更换行基。将商写为既约分数，贝祖等式给出两个子式分别为分子、分母乘同一个非零代数整数。取共轭可知既约分子和分母绝对值都至多 $T^{15M}$。

用一组可逆列将行基归一化，余项为这些商或零。故所有 $A,B$ 对应的 $\mathcal U$ 总共至多
$$
                2^M(4T^{30M})^{M^2}\le T^{D_0}
$$
种。清分母后每个空间至多由 $M$ 条高度 $\le T^{100M^2}$ 的整数方程定义。投影到矩阵坐标为单射，否则在矩阵全零的核内用至多三阶子式可取非零整数三元组，绝对值均至多 $T^{D_0}$。由 $m>2T^{D_0}$ 和 (3) 前两式，这迫使三元组全零。因而在截面
$$
             C_j\succeq0,\qquad\sum_j\operatorname{tr}C_j=1
$$
上可用三个独立方程解出 $\alpha,\beta,\gamma$，分母为非零整数行列式。各矩阵条目至多一，故 $|\alpha|+|\beta|+|\gamma|\le T^{D_0}$，截面紧。

第 $i$ 组中取 (5) 所给共轭再除以 $\tau$，得到一个截面点。因 $K\ge T^{b_0}$，由 (3) 最后一式
$$
               \alpha\le (DQ+|\gamma|)/K^2+2|\beta|/K
                               \le T^{2D_0-b_0}.
$$
为每个可能的空间选一个使 $\alpha$ 最小的截面点。若同一空间来自多个 $w$，所选点同时满足各自的 (3) 前两式及上式中的最后一个上界。此处无需预知 $A$。在此点选定一个特征值至少 $1/(2h)$ 的矩阵 $C_j$ 和该特征值的单位特征列 $z$。由 $m\ge T^{b_0}$ 得
$$
   \frac{b_j}{2h}|s_j z|^2
       \le(1+m)T^{D_0}+wT^{2D_0-b_0}
       \le3wT^{2D_0-b_0}.
$$
因此对某一对有
$$
                |s_jz|\le\delta\sqrt{a_j},\qquad
                \delta=T^{-8D_0},                                \tag{6}
$$
因为 $6h\le T^{2D_0}$。同一个空间只用一个方向。这里的 $a_j$ 一定至少为 $X$，不要求 $w$ 的最小素因子至少为 $X$。

## 5. 同时计数和概率

在每个二倍区间 $Y\le w<2Y$，由[几何计数](../mq-density-blocks/count.md)第 2 至 4 节，短格项为 $O(\rho^2Y\log(2Y))$。对于 (6) 中固定的方向，用前稿的较粗界，条带项为
$$
                   O\big(\rho^{-7}(Y/X+\delta Y\log(2Y))\big).
$$
绝对常数与 $t,A$ 均无关。对每个 $i$ 至多 $T_{i-1}^{D_0}$ 个方向。因 $\rho^{-7}=R^{14}$、$M\le R^2$，有
$$
 \sum_{i=1}^M R^{14}T_{i-1}^{D_0}\le R^{s_t},\qquad
 \sum_{i=1}^M R^{14}T_{i-1}^{-7D_0}\le R^{16-7D_0}\le R^{-4}.
$$
故失败的 $w$ 总数在此区间内为
$$
                     O\big(Y(R^{-4}\log(2Y)+R^{s_t}/X)\big).     \tag{7}
$$
此式已同时枚举全部合格前因子 $A$ 所可能造成的失败。事实上，$w$ 中所有小于 $X$ 的素数之积恰为 $A$，故从 $w$ 可唯一恢复 $(A,B)$。由此每个坏的 $B$ 至少贡献一个不同的坏 $w$，不再把 (7) 乘以前因子的个数。

从 $X^t$ 起逐次加倍覆盖到 $R(LX)^t$，区间左端之和至多 $2R(LX)^t$。写 $v=\log X$，则 $\log(2Y)\ll tv$。池中有 $N\gg X/v$ 枚素数，故 $t$ 元集数至少 $(N/t)^t$。除以此数，使用 $R^{s_t}=X^{1/40}$，失败概率至多
$$
             (C_1tv)^t C_1 R(tvR^{-4}+X^{-39/40})
                 \le (C_2tv)^{t+1}R^{-3}.
$$
其中 $C_1,C_2$ 绝对。增大 $c_0$ 可同时保证 $X$ 超过池的起点、$N\ge t$ 以及
$$
                    (t+1)\log(C_2t s_t^2)\le s_t/40 .
$$
由 $v\ge s_t^2$ 及 $\log(C_2tv)/v$ 递减，有 $(C_2tv)^{t+1}\le R$。故失败概率至多 $R^{-2}$，也就至多 $1/R$。

## 6. 有限等式与整性边界

令 $p$ 遍历 $5,13,17,29,37$ 中前 $t$ 枚，$B$ 为其积，$1\le t\le5$。取 $A=21,33,41,77$，均与 $B$ 互素。记
$$
 y=\prod_{p\mid B}\frac{1+\sqrt p}2,\qquad
 N_0=\prod_{p\mid B}\frac{1+p}2.
$$
对新素根的全部翻号 $g$，取竞争列的行 $(1+\eta\chi_B(g)\sqrt A)g(y)$，其中 $\eta=0,\pm1$。每行均整。$\eta=0$ 时平方和为 $N_0$，输入可取 $N_0$ 个一及零列。此时每个 $g_j$ 的单个条目平方恰为 $1/(4^t A)$，故坐标平方确实能用到相对分母中的 $A$。

$\eta=\pm1$ 时，平方和为 $(1+A)N_0+2\eta\sqrt w$。再添 $w+1-(1+A)N_0$ 个单位平方，即得 $(\eta+\sqrt w)^2$，可取单行输入 $Z=2,\ X_0=2K+\eta-m$。添入数非负，因为归纳得 $N_0\le(B+1)/2$，且 $(1+A)(B+1)/2\le AB+1$。这些实例含正负两种混合内积。

另一方面，取 $A=21$、$B=29,65,1105$，分别取 $K=1,7,65$，则 $n=A$。输入 $X_0=0,\ Z=1$。竞争列由 $A$ 份 $(\sqrt A+\sqrt B)/2$ 组成，均整，且
$$
          A\left(\frac{\sqrt A+\sqrt B}{2}\right)^2
                        =\left(\frac{A+\sqrt w}{2}\right)^2 .
$$
逐行比较 (1) 给出 $V_i=0,\ W_i=1/\sqrt A$。Gram 恰好恢复，然而 $W_i^2=1/A$ 不是整数。故不能仅从相对恢复推得列的整性。

[程序](../../verification/mq-hereditary/relative.py)仅用 Python 3.10 以上标准库。无参生成[记录](../../verification/mq-hereditary/relative.json)，用 `--check` 逐字节比较，记录含脚本原始字节的 SHA-256。通过根式乘法和两陪集直接求和，核对 60 个翻号轨道、2,976 次单行投影和 312 个互补对的换基。四个偏移检验 (3) 末式，另核三份非整系数例。所用换基仅检验代数等式，不要求短基。小实例没有按渐近参数选择，不证明概率界或整性下降。
