# 奇素数块中含指定素数的根式项

2026 年 12 月 17 日。项目内 AI 辅助研究稿，待独立审读和形式化验证。[负平移稿](mq-negative-shift.md)的局部补充。本文把[实符号 Walsh 估计](mq-walsh-descent.md)延伸到任意奇平方自由字。允许模四余三的投影，并给出逐块预先列出的候选集合。[有限核验](../../verification/mq-negative-shift/pivot.py) · [结果](../../verification/mq-negative-shift/pivot.json)

## 1. 高度与秩

每块取有限奇素数集 $P$。把 $P$ 的子集与其素数积等同，空字为 $1$，对称差为 $\oplus$。令 $\mathcal C$ 为任意二元子空间，$E$ 为全实代数域，其每个有限子域均在 $P$ 的素数处不分歧。允许 $E$ 无限，也允许不同块选取不同的 $E$。对
$$
          x=\sum_{c\in\mathcal C} b_c\sqrt c,\qquad b_c\in E,
$$
记 $H(x)$ 为最大绝对共轭。所有运算只需在包含系数的某个有限子域和相应根式扩张内进行。每个非空字 $c$ 在某个 $p\in P$ 处有奇赋值，故不可能在底域为平方。独立平方类在底域上仍独立，所有翻号 $g\in G=\mathcal C^\vee$ 都存在。写 $\chi_g(c)=(-1)^{g(c)}$。

令 $h(c)$ 为 $c$ 中模四余三的素因子数，$\ell(c)=h(c)\bmod2$。考虑两个二元双线性型
$$
 B(c,f)=h(\gcd(c,f))\pmod2,\qquad
 \beta'(c,f)=B(c,f)+\ell(c)\ell(f).
$$
$B$ 对称，$\beta'$ 交替。若 $x\ne0$，记 $D=\{c:b_c\ne0\}$，取实际支撑的差空间 $V=\langle c\oplus f:c,f\in D\rangle$。令
$$
                  s=\operatorname{rank}(B|_V),\qquad
                  r=\operatorname{rank}(\beta'|_V).
$$

**高度引理。** 若 $x$ 是非零代数整数，则
$$
      \boxed{\quad H(x)\ge
           2^{-s/2}\min_{c\in D}\sqrt c
         \ \ge\ \frac{\min_{c\in D}\sqrt c}{\sqrt2\,2^{r/2}} .\quad}
\tag{1}
$$
最后一步用 $s\le r+1$。也可把限制秩换为任一包含 $V$ 的子空间上的秩。单项时 $V=0$，第一项损失为一。

## 2. 二进算子和四次单位根

先看奇素数。对所有翻号像
$$
                  x_g=\sum_c b_c\sqrt c\,\chi_g(c)
$$
作带符号平均，得 $b_c\sqrt c$ 在各奇处整，因为只除二幂。在 $p\mid c$ 处，$b_c$ 所属底域不分歧，故以 $v_p(p)=1$ 归一化的赋值为整数，不能仅靠 $\sqrt c$ 的半步抵消负值。所以 $b_c$ 在全部奇处整。

在共同辅助扩域中取 $\mathrm i^2=-1$，$\sqrt p$ 取正实根。置
$$
 u_p=\begin{cases}\sqrt p&p\equiv1\bmod4,\\
                    \mathrm i\sqrt p&p\equiv3\bmod4,\end{cases}
 \qquad T_p:\ g\longmapsto g+[p\mid\,\cdot\,].
$$
$T_p$ 也表示相应的平移算子。对列 $(x_g)$ 逐个施加
$$
           L_p=\frac{1+u_p^{-1}}2\,\mathrm{Id}
                    +\frac{1-u_p^{-1}}2\,T_p .
$$
因为 $u_p^2\equiv1\bmod4$，$(1\pm u_p)/2$ 整，$u_p$ 在二处为单位。因此该算子和把 $u_p^{-1}$ 换为 $u_p$ 得到的逆算子在二处整。各算子交换，无需不同 $p$ 的平移方向线性无关。在第 $c$ 个特征上因子是 $u_p^{-[p\mid c]}$，于是
$$
           Z_g=\sum_c(-\mathrm i)^{h(c)}b_c\chi_g(c)
\tag{2}
$$
在二处整。这里不能把模四余三的 $p$ 也直接用 $\sqrt p$ 替代 $u_p$，因为 $(1+\sqrt p)/2$ 的范数在二处不整。

要去掉 (2) 的相位，先取 $f(c)=\mathrm i^{h(c)}$。由素因子计数，
$$
          f(c\oplus e)=f(c)f(e)(-1)^{B(c,e)} .
$$
把 $f$ 限制到 $D$ 的仿射包，再沿一个到此仿射包的仿射投影拉回 $\mathcal C$，得到函数 $F$。它在 $D$ 上等于 $f$，且
$$
 F(c\oplus e)=F(c)F(e)F(1)^{-1}(-1)^{B_0(c,e)}
$$
中的 $B_0$ 秩为 $s$。具体地，取 $c_0\in D$ 和到 $V$ 的线性投影 $\pi$，用 $c\mapsto c_0\oplus\pi(c\oplus c_0)$，则 $B_0(c,e)=B(\pi c,\pi e)$。平移只多出常数和线性符号。

记 $n=\dim\mathcal C$，$k(g)=2^{-n}\sum_c F(c)\chi_g(c)$。把模平方的双和按差 $e$ 分组，得
$$
           |k(g)|^2=2^{-n}\sum_{e\in\operatorname{rad}B_0}
                  F(e)F(1)^{-1}\chi_g(e)\in\{0,2^{-s}\}.
$$
在根空间上 $F(e)/F(1)$ 为二元加法群的特征，故上式的非零值如所写。又 $2^n k(g)$ 是高斯整数，非零时其范数为 $2^{2n-s}$。高斯整数的范数若为偶数，其两坐标同奇偶，故可除以 $1+\mathrm i$，每除一次范数减半。因而 $(1+\mathrm i)^s k(g)$ 总为高斯整数。

令 $z_g=\sum_c b_c\chi_g(c)$。以 $(1+\mathrm i)^s k$ 对 $Z$ 作普通卷积，特征上正好消掉相位，得到 $(1+\mathrm i)^s z_g$ 在二处整。平方后乘以 $\mathrm i^{-s}$，再结合奇处结论，得
$$
                         2^s z_g^2\quad\text{整}.
\tag{3}
$$

### 用交替型直接去相位

也可以先用平移 $T_\ell$ 乘掉奇偶相位。算子
$$
 (1+\mathrm i)\left(\frac{1+\mathrm i}{2}\mathrm{Id}
               +\frac{1-\mathrm i}{2}T_\ell\right)
          =\mathrm i\,\mathrm{Id}+T_\ell
$$
在第 $c$ 个特征上乘 $(1+\mathrm i)\mathrm i^{\ell(c)}$。与 (2) 合并，剩下的符号为 $(-1)^{\binom{h(c)}2}$，另有共同因子 $1+\mathrm i$。指数的极化是 $\beta'$，因为不同的两枚模四余三素数给出全部交叉项。对这个实符号用同一仿射投影和 Walsh 模平方计算，归一系数为 $0,\pm2^{-r/2}$。所以可直接得到 $2^{r+1}z_g^2$ 整。当 $s=r$ 时，(3) 还省掉一个二因子。

## 3. 从整性到高度

对有限系数域的嵌入 $\sigma$ 和全部 $g$ 平均。由 (3)，每个非零的 $z_g$ 满足 $\mathbb E_\sigma|\sigma z_g|^2\ge2^{-s}$。直接取 $z_g$ 的平均平方还不够，因为它可以有许多零值。为得到 (1) 的最大共轭版本，用同步的实像
$$
 X_{\sigma,g}=\sum_c \sigma(b_c)\sqrt c\,\chi_g(c).
$$
每个都是 $x$ 的共轭。按特征正交性和 Cauchy 不等式，
$$
\begin{aligned}
 \min_{c\in D}\sqrt c\,\mathbb E_{\sigma,g}|\sigma z_g|^2
    &\le\mathbb E_{\sigma,g} X_{\sigma,g}\,\sigma z_g\\
    &\le H(x)\mathbb E_{\sigma,g}|\sigma z_g|
     \le 2^{s/2} H(x)\mathbb E_{\sigma,g}|\sigma z_g|^2 .
\end{aligned}
$$
最后一步先对每个固定 $g$ 用非零时的平均平方下界，零时两边都为零。消去正因子即得所需最大共轭估计。

这里不能把 (1) 的 $H(x)$ 改成共轭均方根。例如 $(\sqrt{37}+\sqrt{41})(\sqrt{53}+\sqrt{61})/4$ 是整元，因四枚素数均模四余一，故 $s=r=0$。其共轭平均平方为 $78\cdot114/16<37\cdot53/2$，连带有 $\sqrt2$ 损失的界也不成立。在第 4 节的整列计数中，先用最大共轭取得系数分母，再用均方比较。

## 4. 含指定素数的预定名单

考虑一族这样的块。每块指定 $p\in P$、含 $p$ 的 $w\in\mathcal C$。假定有 $\kappa>0$，对每个 $T>0$ 有与块无关的有限常数 $N(T)$，满足
$$
   p\mid c,\ c\in\mathcal C\ \Longrightarrow\ c\ge\kappa w,\qquad
   \#\{c\in\mathcal C:p\mid c,\ c\le Tw\}\le N(T).
\tag{4}
$$
假定 $\beta'$ 在 $\mathcal C_p=\{c\in\mathcal C:p\nmid c\}$ 上的秩至多 $r_0$。全块秩至多 $r_0$ 当然也够。取固定 $L>0$，令
$$
\begin{aligned}
 T_0&=32\cdot2^{r_0}L^2,\qquad
 \mathcal T=\{c\in\mathcal C:p\mid c,\ c\le T_0w\},\\
 k&=\dim\langle\mathcal T\rangle,\qquad k\le N(T_0).
\end{aligned}
\tag{5}
$$
若已知 $B|_{\mathcal C_p}$ 的秩至多 $s_0$，可改用 $T_0=16\cdot2^{s_0}L^2$。

**名单引理。** 对每个满足 $H(x)\le L\sqrt w$ 的整元，实际含 $p$ 的非零项全部在以下预先指定的名单中
$$
      \mathcal A=\{c\in\langle\mathcal T\rangle:
             p\mid c,\quad \kappa w\le c\le 4^kL^2 w\}.
\tag{6}
$$
名单与 $x$ 及其系数无关。$k=0$ 时名单为空，$k\ge1$ 时至多含 $2^{k-1}$ 个字。对所有含 $p$ 的系数有
$$
                    2^k b_c\text{ 整},\qquad
                    H(b_c)\le L\sqrt{w/c}\le L/\sqrt\kappa .
\tag{7}
$$

**证明。** 记 $\tau_p$ 为 $p$ 的关联翻号。若有实际含 $p$ 的项落在 $\langle\mathcal T\rangle$ 外，取一个线性泛函 $\lambda$ 消去此子空间且在该项上为一。对非零整元
$$
                   y=(1-\tau_\lambda)(1-\tau_p)x
$$
用 (1)。它的高度至多 $4L\sqrt w$，支撑中的每个字都含 $p$ 且严格大于 $T_0w$，支撑差空间包含于 $\mathcal C_p$。与 (5) 矛盾。故实际含 $p$ 的项都属于 $\langle\mathcal T\rangle$。其中含 $p$ 的切片正是 $\mathcal T$ 的仿射包，非空时大小为 $2^{k-1}$。

在该子空间的对偶群中，以 $\tau_p$ 配对各翻号，取每对一个代表，并任意延拓到全空间。对 $(1-\tau_p)x$ 作带符号的和。因为该列只含 $p$ 方向的项，对目标字 $c$ 乘上 $\chi_g(c)$ 后，同一对的贡献相同。取一半翻号的和恰为 $2^k b_c\sqrt c$，是整元。在二处 $\sqrt c$ 为单位，在奇处第 2 节已证 $b_c$ 整。因此 $2^k b_c$ 整。另一方面，从 $x$ 的全部翻号作平均，可得每个 $|\sigma b_c|\sqrt c\le H(x)$，证明 (7)。若 $b_c\ne0$，取范数有 $H(b_c)\ge2^{-k}$，故 $c\le4^k L^2w$，证明 (6)。

### 同时处理整列

若任意有限列 $(x_j)$ 由这类整元组成，且每个嵌入下 $\sum_j|\sigma x_j|^2\le L^2w$，则各行都适用同一名单和同一分母。写 $b_{jc}$ 为其系数。再用正交性及非零整元的平均平方下界，有
$$
 4^{-k}\sum_{\substack{j,c,\ p\mid c\\ b_{jc}\ne0}} c
       \le \sum_{j,c}c\,\mathbb E_\sigma |\sigma b_{jc}|^2
       =\mathbb E_\sigma\sum_j|\sigma x_j|^2\le L^2w .
$$
故含 $p$ 的全部非零系数总数至多为 $4^kL^2/\kappa$，与行数无关。对名单中的系数元组，(7) 使[有界线性关系引理](mq-linear-gap.md)的公共分母和高度假设均有统一界。

## 5. 适用范围

以上论证只要求底域在本块的奇素数处不分歧，不要求它在二处不分歧。若原域展开只是更大根式域的子空间，可先在该扩域内核查翻号和赋值，再将实际投影限制到 $\mathcal C$。本稿未从 (4) 单独推出秩界，也未在没有 $N(T)$ 时断言有统一长度的名单。有限核验只检验局部算子、有限交叠形式、系数分母和切片步骤。
