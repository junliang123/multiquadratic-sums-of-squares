# 从统一例外计数到相对密度与近等大素数分组

2026 年 12 月 17 日。项目内 AI 辅助推导，尚未作外部评审或形式化验证。[前稿的分裂素数估计](../mq-quadratic-factors/sieve.md) · [有限核验](../../verification/mq-density-blocks/primes.py) · [计算记录](../../verification/mq-density-blocks/primes.json)

## 1. 输入和结论的范围

以下主计数输入为主稿的统一例外估计，失败下界另直接使用可用性的定义。称一个块 $w$ 对 $(Q,B)$ 合格，若 $[0,B]$ 中有连续 $Q$ 个对输入界 $Q$ 可用的整数偏移。减小正整数 $Q$ 或增加 $B$ 均保持合格。不同块的偏移段允许不同。以 $P(w),J(w)$ 表示最小、最大素因子。记
$$
 s_t=\lceil\exp(Ct2^t)\rceil,\qquad t\ge1 ,
$$
其中 $C$ 是充分大的绝对常数。所用输入为
$$
 \begin{gathered}
 Q\ge2,\quad 0<\rho\le1/4,\quad R\ge\max(Q,1/\rho,2^t),
 \qquad U\ge R^{10s_t},\\
 \#\{U\le w<2U:\ w\equiv1\pmod4,\ w\ {\rm 平方自由},\
      \omega(w)=t,\ P(w)\ge Y,\ w\ {\rm 对}\ (Q,R^{s_t})\ {\rm 不合格}\}\\
      \ll \rho^2 U\log U+R^{s_t}U/Y .                              \tag{1}
 \end{gathered}
$$
隐常数绝对。增大 $C$ 保持这一输入，因为尺度要求变强，可用窗口和右端都变大。

下文有两种不同的取样方式。第一种在所有 $w\le W$ 中按因子个数及模四条件取样，允许素因子大小相差很大。第二种在一个固定倍数区间内选 $t$ 枚不同的模四余一素数。两种相对密度的分母不同。特别是第 5 节能处理的最大增长范围，在第 4 节只能直接用于有最小素因子下界的子集。

## 2. 所需素数估计的初等证明

以下各和中的 $p$ 只取素数。先证对 $\epsilon=1,3$ 均有
$$
 \sum_{\substack{p\le x\\p\equiv\epsilon\ (4)}}\frac{\log p}p
          =\tfrac12\log x+O(1),\quad
 \sum_{p\le x}\frac1p=\log\log x+O(1),\quad
 \sum_{p\le x}\log p\ll x .                                      \tag{2}
$$
对每个二幂 $m$，区间 $(m,2m]$ 中的素数都整除 $\binom{2m}m\le4^m$。按二幂求和即得末式。记 $\Lambda(p^j)=\log p$ 对 $j\ge1$ 成立，其他项为零。高次幂贡献至多 $O(\sqrt x\log x)$，故 $\sum_{n\le x}\Lambda(n)\ll x$，分段又得 $\sum_{n\le x}\Lambda(n)/\sqrt n\ll\sqrt x$。在
$$
    \sum_{n\le x}\log n=\sum_{d\le x}\Lambda(d)\lfloor x/d\rfloor
$$
中，左侧用积分比较为 $x\log x+O(x)$，右侧去掉取整的误差为 $O(x)$。除以 $x$，高次幂至多贡献 $\sum_p\log p/(p(p-1))<\infty$。故 $\sum_{p\le x}(\log p)/p=\log x+O(1)$。对权 $1/\log u$ 分部求和即得 (2) 的第二式。

令 $\chi$ 为模四实特征，奇数上依 $1,3$ 两类取 $1,-1$，偶数上为零。令 $a(n)=\sum_{d\mid n}\chi(d)$。由于 $\chi$ 的部分和有界且 $c=\sum_{d\ge1}\chi(d)/d>0$ 为交错级数，按 $d\le\sqrt x$ 和其余项分拆得
$$
 \sum_{n\le x}a(n)=
   \sum_{d\le\sqrt x}\chi(d)\lfloor x/d\rfloor+
   \sum_{m\le\sqrt x}\sum_{\sqrt x<d\le x/m}\chi(d)
   =cx+O(\sqrt x).
$$
将每项 $\chi(d)\log n$ 中的对数拆成 $\log d+\log(n/d)$ 再按素数幂展开，得到
$$
   a(n)\log n=\sum_{d\mid n}(1+\chi(d))\Lambda(d)a(n/d).
$$
求和至 $x$，左侧由分部求和为 $cx\log x+O(x)$。右侧将 $\sum_{m\le x/d}a(m)$ 换成 $cx/d$ 的总误差为 $O(\sqrt x\sum_{d\le x}\Lambda(d)/\sqrt d)=O(x)$。除以 $cx$ 并去掉高次幂及二处，得到 (2) 中模四余一的式子。两类之和已知，另一类随即得到。

由 (2) 可固定一个绝对常数 $L>1$，使充分大的每个 $x$ 都有
$$
             \#\{x<p\le Lx:\ p\equiv\epsilon\pmod4\}
                       \asymp x/\log x,\qquad \epsilon=1,3 .       \tag{3}
$$
事实上取 $\tfrac12\log L$ 超过两端误差上界之和再加一，区间内的加权和至少为一，而每项至多 $\log(Lx)/x$。上界由 (2) 末式得出。这里不要求 $L=2$。

## 3. 全体平方自由数的分母及小素因子

记 $\mathcal A_t(W;Y)$ 为 $1<w\le W$ 中平方自由、模四余一、$\omega(w)=t$ 且 $P(w)\ge Y$ 的整数集合，$\mathcal A_t(W)=\mathcal A_t(W;3)$。令
$$
             u=\log W,\qquad h=\log u,\qquad g=\log h.
$$
当 $W$ 充分大、$1\le t\le2g$、$3\le Y$ 且 $\log\log Y\le h/2$ 时，一致地有
$$
   |\mathcal A_t(W;Y)|\asymp
        \frac{W}{u}\frac{(h-\log\log Y)^{t-1}}{(t-1)!}.            \tag{4}
$$
特别地，去掉最小素因子限制时可把括号换成 $h$。这里和下文的零次幂为一。

**上界。** 可以忽略模四条件。先去掉 $w\le\sqrt W$，其数目可吸收。其余每个 $w$ 具有 $\log w=\sum_{p\mid w}\log p\ge u/2$。令 $r=t-1$，写 $w=pd$。用 (2) 估计 $p$ 的加权和，得
$$
 \#\{w>\sqrt W\}\le
    \frac2u\sum_d\sum_{p\le W/d}\log p
    \ll\frac W u\sum_d\frac1d
    \le\frac W{u\,r!}\,O(1)\left(\sum_{Y\le p\le W}1/p\right)^r .
$$
这里 $d$ 遍历至多 $W$、由 $r$ 枚不同的且至少为 $Y$ 的素数构成的乘积。令 $H_0=h-\log\log Y\ge h/2$，括号内为 $H_0+O(1)$，其 $r$ 次幂为 $O(H_0^r)$，常数不随 $t$ 增长。

**下界。** 先取 $r$ 枚不同的 $Y\le p\le W^{1/(4t)}$ 的素数，乘积为 $d$。它们的候选倒数和为
$$
 A=H_0-\log(4t)+O(1).
$$
在有序选法中，出现重复的总权重至多 $\binom r2 A^{r-2}\sum_p1/p^2$，$r<2$ 时取零。因 $r=O(g)$，有 $A^r\asymp H_0^r$，重复部分是 $o(A^r)$。除以 $r!$，得到这些 $d$ 的倒数和 $\gg H_0^r/r!$。对 $r=0$ 只取 $d=1$。每个 $d\le W^{1/4}$，用 (3) 在 $(W/(Ld),W/d]$ 选一枚 $p\equiv d\bmod4$，有 $\gg W/(du)$ 种选法。该素数严格大于前面所有素数，故 $w=dp$ 满足要求且没有重数。求和即证 (4)。

**小素因子的相对贡献。** 对 $t\ge2$，在 $|\mathcal A_t(W)|$ 中选定一枚 $p<Y$ 再去掉它，余下整数至多为 $W/p$。沿用上界证明，忽略模四条件，用 $\log(W/p)\asymp u$ 和 $\log\log(W/p)\le h$，得
$$
 \frac{|\mathcal A_t(W)\setminus\mathcal A_t(W;Y)|}
      {|\mathcal A_t(W)|}
   \ll\frac{t(1+\log\log Y)}h .                                   \tag{5}
$$
这里至多多次计数，且所用的加权上界只要求 $t-2\le2g$。对 $t=1$，删去的数至多 $Y$，比例为 $O(Yu/W)$。

## 4. 全体中的相对密度一

**固定 $t$ 的对数窗口和精确失败阶。** 固定 $A>0$，令 $a=\max(A,3)$，取
$$
 Q_*=\lfloor u^A\rfloor,\quad \rho=u^{-3},\quad R=u^a,\quad
 Y=u^{s_t a+5},\qquad B\ge s_t a+1 .
$$
对每个 $w$ 考察 $q(w)=\lfloor(\log w)^A\rfloor$。记 $\mathcal E$ 为 $\mathcal A_t(W)$ 中对 $(q(w),(\log w)^B)$ 不合格的块，记 $\mathcal D=\{w\in\mathcal A_t(W):P(w)\le q(w)\}$。对每个固定 $t\ge2$ 有
$$
 \mathcal D\subseteq\mathcal E,\qquad
 \frac{|\mathcal E\setminus\mathcal D|}{|\mathcal A_t(W)|}
      \ll_{A,t}\frac1h,\qquad
 \frac{|\mathcal E|}{|\mathcal A_t(W)|}
     \sim\frac{|\mathcal D|}{|\mathcal A_t(W)|}
     \asymp_{A,t}\frac gh .                                      \tag{5a}
$$
其中 $g/h=(\log\log\log W)/\log\log W$。换成任意更大的窗口仍成立。

若 $p=P(w)\le q(w)$，取 $X_0$ 为 $p$ 个一，$Z$ 为同长零列。任何偏移下都有竞争表示 $Y'=(\sqrt p)$。恢复原 Gram 矩阵会迫使 $Z'^2=0$，故 $Z'=0$，而 $X'$ 必须等于单行 $\sqrt p$。旧域由不整除 $w$ 的素数平方根生成，翻转 $\sqrt p$ 的符号固定这个域，矛盾。这是每个位置都失败的直接障碍。

在 $\sqrt W<w\le W$ 中按二幂区间 $[U,2U)$ 分段。此处 $U\ge\sqrt W/2$，充分大时均有 $U\ge R^{10s_t}$。由 (1)，在 $P(w)\ge Y$ 中对 $(Q_*,R^{s_t})$ 不合格的总数为 $O(W/u^5)$，因为各段的 $U$ 之和至多 $2W$。$Q_*\ge q(w)$，且 $R^{s_t}\le(\log w)^B$，后者用 $(u/2)^{s_ta+1}\ge u^{s_ta}$。因此除这些例外及 $w\le\sqrt W$ 外，额外失败只能出现在 $q(w)<P(w)<Y$。此时 $P(w)>(u/2)^A$，由 (2)
$$
             \sum_{(u/2)^A<p<Y}\frac1p=O_{A,t}(1).
$$
将 (5) 的删点证明限制在这些素数上，得 (5a) 中的 $O_{A,t}(1/h)$。用 (5) 取 $Y=u^A+1$ 又有 $|\mathcal D|/|\mathcal A_t(W)|\ll_{A,t}g/h$。

为得下界，先取一枚奇素数 $p\le u^A/2$，再取 $t-2$ 枚互异的 $u^A<p'\le W^{1/(4t)}$ 的素数，乘积连同 $p$ 记为 $d$。第一组的倒数和为 $g+O_A(1)$，中间候选的倒数和为 $h-g+O_{A,t}(1)$。像第 3 节那样扣除重复、除以 $(t-2)!$，所得 $d$ 的倒数和 $\gg_{A,t} gh^{t-2}$。当 $t=2$ 时中间组为空，乘积取一。$d\le W^{1/4}$，按 (3) 取最后一枚素数 $\ell\equiv d\bmod4$ 落在 $(W/(Ld),W/d]$。所得 $w=d\ell$ 的最小素数和最大素数分别是 $p,\ell$，计数无重复。因 $w>W/L$，充分大时 $p\le q(w)$。于是 $|\mathcal D|\gg_{A,t} (W/u)gh^{t-2}$，结合 (4) 即证 (5a)。当 $t=1$ 时 $P(w)=w$，同样的区间上界仍给出相对密度一，未断言 (5a) 的双边阶。

该论证还有一个较小的增长范围。若 $t\ge2$ 且 $t2^t=o(g)$，保留上述随 $t$ 变化的 $B$ 下界，则 $s_t=\exp(o(g))=h^{o(1)}$，仍有 $(u/2)^{s_ta+1}\ge u^{s_ta}$。中间候选的倒数和为 $h-g-O_A(1+\log t)$，其 $t-2$ 次幂与 $h^{t-2}$ 同阶。保留 $(t-2)!$ 后，障碍比例为 $\asymp_A tg/h$。额外区间内的素数倒数和为 $O_A(1+\log s_t)$，故额外失败比例为 $O_A(t^2 2^t/h)=o(tg/h)$。

**随最小素因子而变的输入界。** 固定 $A>0$，置 $B=\max(3,A+1)$，
$$
 Y_0=u^{20Bs_t},\qquad Q(w)=\left\lfloor P(w)^{1/(20s_t)}\right\rfloor .
$$
当 $1\le t\le2g$ 且 $\log\log Y_0\le h/2$ 时，在 $\mathcal A_t(W;Y_0)$ 中，除相对比例 $o(1)$ 以外均有
$$
             Q(w)\ge u^A,\qquad
             w\ {\rm 对}\ \big(Q(w),(2P(w))^{1/20}\big)\ {\rm 合格}.  \tag{6}
$$
为证此式，仍去掉 $w\le\sqrt W$，同时对 $w\in[U,2U)$ 和 $P(w)\in[Y,2Y)$ 作二幂分段。在非空的段中取
$$
 R=(2Y)^{1/(20s_t)},\qquad Q=\lfloor R\rfloor,\qquad\rho=1/R .
$$
有 $R\ge u^B\ge2^t$，$R^{10s_t}=\sqrt{2Y}\le2\sqrt U\le U$。按桶上端取 $R$ 确保 $Q\ge Q(w)$ 且 $R^{s_t}\le(2P(w))^{1/20}$。由 (1)，每个双重分段的例外个数至多
$$
              O\big(U(u^{1-2B}+u^{-19Bs_t})\big).
$$
对每个 $U$ 至多有 $O(u)$ 个 $Y$。求和得 $O(Wu^{2-2B})$，相对于 (4) 为 $o(1)$。最后 $\lfloor u^B\rfloor\ge u^A$。

若
$$
                         t^2 2^t=o(h),                            \tag{7}
$$
则 $t\le2g$，$\log\log Y_0=O_A(t2^t+g)$，由 (5) 可去掉 $P(w)\ge Y_0$ 的限制。于是 (6) 在整个 $\mathcal A_t(W)$ 中的相对密度为一。固定 $t$ 时可与前一个对数窗口结论取交集。条件 (7) 包含任意固定 $0<c<1/\log2$ 时的 $t=\lfloor cg\rfloor$，也包含正整数 $t\le(g-2\log g-\lambda(W))/\log2$ 且 $\lambda(W)\to\infty$ 的情形。

**两种端点不同。** 取充分大的绝对常数 $B_0$，若
$$
               1\le t\le (g-\log g-B_0)/\log2,                    \tag{8}
$$
则 $s_t\le u^{1/4}$。这是因为 $t2^t\le h e^{-B_0}/\log2$，可用严格余量吸收取整。此时仍有 $\log\log Y_0\le h/2$。若 $t$ 恰取 (8) 右侧的整数部分，则 $t2^t\asymp h$，故 $\log\log Y_0\asymp h$。由 (4)，保留的 $\mathcal A_t(W;Y_0)$ 在全体中只占 $O((1-c_0)^{t-1})=o(1)$，其中 $c_0>0$ 固定。这里的 (6) 只证明了截断子集内部的密度一。这一限制来自当前删去小素因子的方法。

## 5. 同量级素数的统一例外比例

取 (3) 的绝对常数 $L$。令 $\mathcal P$ 为 $X<p\le LX$ 中模四余一的所有素数，$M=|\mathcal P|\asymp X/\log X$。从 $\mathcal P$ 取 $t$ 元子集，其乘积为 $w$。这些乘积互异，模四余一，平方自由，且
$$
          w^{1/t}\le J(w)\le Lw^{1/t}.
$$

**统一形式。** 增大 (1) 中的绝对常数 $C$ 后，对一切 $t\ge1$ 和 $X\ge\exp(s_t^2)$，置
$$
            R=X^{1/(20s_t)},\qquad \rho=1/R,\qquad Q=\lfloor R\rfloor.
$$
不满足 $(Q,X^{1/20})$ 合格条件的 $t$ 元子集在全部 $\binom Mt$ 个子集中所占比例 $\eta$ 满足
$$
                             \eta\le R^{-1}.                       \tag{9}
$$
特别地，固定 $t$ 时有幂次节省。改为有序且不重复的 $t$ 元组不改变比例。

证明时记 $v=\log X\ge s_t^2$。从 $U=X^t$ 起逐次加倍，覆盖到 $(LX)^t$ 为止。这些区间的左端之和至多 $2(LX)^t$，并有 $U\ge R^{10s_t}$，$R\ge2^t$，$\log U\ll tv$。在 (1) 中取 $Y=X$，利用 $\binom Mt\ge(M/t)^t$，得到
$$
            \eta\le (C_1tv)^t C_1(tvR^{-2}+X^{-19/20})            \tag{10}
$$
且 $C_1$ 绝对。用 $X^{-19/20}\le R^{-2}$，将其右侧放大到 $(C_2tv)^{t+1}R^{-2}$。取 $C$ 大到对所有 $t\ge1$ 有
$$
              (t+1)\log(C_2t s_t^2)\le s_t/20.
$$
这是可行的，因为 $\log s_t=Ct2^t+O(1)$，而 $s_t\ge\exp(Ct2^t)$。再用 $\log(C_2tv)/v$ 递减，得到 $(t+1)\log(C_2tv)\le v/(20s_t)=\log R$，即证 (9)。以上参数下 $M\ge t$ 以及 (3) 的起点也由增大同一个 $C$ 保证。

**增长 $t$ 时的短窗口。** 将 (8) 中的 $W$ 换成 $X$。因 $s_t\le v^{1/4}$，有 $X\ge\exp(s_t^2)$。若希望窗口为 $X^{o(1)}$，可另取
$$
        R=\exp(\sqrt v),\qquad Q=\lfloor R\rfloor,\qquad\rho=1/R.
$$
此时 $R^{10s_t}\le X$ 对充分大 $X$ 成立。重复 (10) 的证明，把第二项 $X^{-19/20}$ 换成 $R^{s_t}/X\le\exp(-v+v^{3/4})$，得到
$$
             \eta\le\exp(-(2-o(1))\sqrt v),\qquad
             R^{s_t}\le\exp(v^{3/4}).
$$
在这个范围内若 $t\to\infty$，包括 $t=\lfloor c\log\log\log X\rfloor$，$0<c<1/\log2$，则 $J(w)=w^{o(1)}$。这个最大素因子界对池内所有乘积都成立。

## 6. 把几乎全部候选素数分成近等大的好块

若只要求合格块互不重叠，将 $M$ 枚素数均匀随机排列后按 $t$ 个一组切开。每个完整组在全体 $t$ 元子集中均匀分布。删去不合格组和不足一组的尾部，期望未用数至多 $\eta M+t$，故至少一种排列满足此界。

还可令组内各素数的比值一致趋于一。对 (9) 取
$$
                 H=\lfloor X^{1/(40t s_t)}\rfloor .
$$
将 $(X,LX]$ 切成 $H$ 个等长区间。在第 $i$ 段内设有 $m_i$ 枚素数，$b_i$ 个不合格的 $t$ 元子集。若 $m_i\ge t$，段内随机分组的期望未用数至多
$$
       t+\frac{m_i b_i}{\binom{m_i}t}\le t+t b_i^{1/t}.
$$
因为 $b_i/\binom{m_i}t\le1$，可先把此比例换成它的 $1/t$ 次幂，再用 $\binom{m_i}t\ge(m_i/t)^t$。若 $m_i<t$，直接全舍也满足右端。记 $B_*=\eta\binom Mt$，则 $\sum b_i\le B_*$。用 $x^{1/t}$ 的凹性，存在分组使未用素数总数至多
$$
           Ht+tH^{1-1/t}B_*^{1/t}
        \le Ht+eMH^{1-1/t}\eta^{1/t}.
$$
最后用 $t!\ge(t/e)^t$。由 $H^{2t}\le R$，第二项至多 $eM/H$。又 $H^2t\ll M$，因为 $H^2\le X^{1/20}$，$M\gg X/\log X$，且 $\log X\ge s_t^2$。故只损失 $O(M/H)$ 枚素数，常数绝对。每组的最大素数和最小素数相差至多 $(L-1)X/H$，从而
$$
                  1\le J(w)/w^{1/t}\le 1+(L-1)/H .               \tag{11}
$$
固定 $t$ 时，未用比例与 (11) 的相对误差都有幂次节省。在第 5 节的短窗口版本中，改取 $H=\lfloor\exp(\sqrt v/(2t))\rfloor$ 仍有 $H^{2t}\eta\le1$，同一证明成立。上述分段从未要求每个小区间有素数。

在互不相交的池上重复分组给出无限个两两互素块。还可在基准尺度 $X,LX,L^2X,\ldots$ 相接的池内同时分组。只要每池的条件都适用且 $H\to\infty$，未用素数在所有模四余一素数中的相对比例也趋零。事实上各完整池的未用数是各池大小的 $o(1)$ 倍，最后一个不完整池的全部未用数仍是 $o(X'/\log X')$，其中 $X'$ 是该池左端，而紧邻的前池已有 $\gg X'/\log X'$ 枚候选素数。

## 7. 联合尺度和判别式

这里只核对选取尺度的代价。代数恢复和初始矩阵分别沿用主稿的合并步骤及[上一版第 8 节](../../research/open-directions/mq-quadratic-factors.md)。固定 $t\ge1$，取 $D=2^d\ge2$。设初始矩阵的列平方范数上界 $N_0$ 满足 $\log(2+N_0)=O(D^2)$。每轮至多 $D/2$ 对，旧界为整数 $N\ge1$。取
$$
      X_i=\max\{\exp(s_t^2),\ (8D(N+1))^{20s_t},\ 2LX_{i-1}\},
                \qquad X_0=1.
$$
可将 $X_i$ 向上取整。由 (9) 选一个好块，支撑与前面不交。$Q$ 至少为 $8D(N+1)$，足够容纳步长 $2N+1$ 的全部位置。因 $w\ge X_i^t$，偏移至多 $X_i^{1/20}$，相对 $\sqrt w$ 可忽略。对共轭绝对值为 $O(\sqrt w)$ 的合并乘子，下一轮的列平方范数上界可取为 $N_i\ll N(LX_i)^t$。置
$$
    B_i=\log(2+D+N_i+X_i),\qquad
    B_i\ll t s_t^2 B_{i-1}.
$$
迭代 $d$ 轮并用 $\log s_t=O(t2^t)$，有 $B_d\le D^{O(t2^t)}$。对各块 $w_i$ 生成的域，根式乘积构成由整元组成的有理基，迹配对行列式为 $D^D\prod_i w_i^{D/2}$。除以相应格指数的平方即得域判别式，故
$$
         \log|\operatorname{disc} F|+
         \log\!\left(2+\max_{j,\sigma}|\sigma y_j|\right)
                         \le D^{O(t2^t)} .
$$
这里 $y_j$ 为最后一列的条目。界用于按上述尺度选出的域，未给出任意稀疏子列的同一上界。

## 8. 有限核验范围

[程序](../../verification/mq-density-blocks/primes.py) 只用 Python 3.10 以上标准库。无参数时重建[记录](../../verification/mq-density-blocks/primes.json)，带 `--check` 时逐字节比较。记录包含程序 SHA-256。有限核验只检查计数、取整及分组的组合步骤，不把小样本当作 (1) 的证据。

* 取 $W=2^{18}$，一遍按整数分解，另一遍按前 $t-1$ 枚递增素数和末枚模四类计数。核对五个最小素因子下界及 $A=1$ 的显然障碍。$\lfloor\log w\rfloor$ 用 $e^j$ 的上下有理界判定。下表最后一列只记录被障碍直接排除的块。

| $t$ | $\#\mathcal A_t(W)$ | $P(w)\ge13$ | $P(w)\le\lfloor\log w\rfloor$ |
|---:|---:|---:|---:|
| 1 | 11472 | 11471 | 0 |
| 2 | 23095 | 12865 | 9847 |
| 3 | 14885 | 2236 | 12451 |
| 4 | 3450 | 14 | 3434 |
| 5 | 214 | 0 | 214 |

* 用四个小整数替代 $s_t$，对 $1360$ 个桶内位置核对上端取整。对五组 $(m,t)$ 遍历全部 $2145$ 个坏子集族，逐排列核对期望和分段损失不等式。
* 以 $(211,844]$ 中 $49$ 枚模四余一素数为池，分成两个等长区间。仅为测试分组算法，人工把乘积模 $307$ 余一的组排除。分别取 $t=2,3,4$ 得到 $24,16,12$ 个互不重叠组，每次余一枚素数。此排除规则与实际可用偏移无关。
