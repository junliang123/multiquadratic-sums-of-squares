# 合数模二次同余在整数盒与短区间中的根数

2026 年 12 月 17 日。项目内 AI 辅助推导，待独立审读和形式化验证。[主稿](mq-cubic-screen.md) · [前一版筛选](mq-gram-descent.md) · [有限核验](../../verification/mq-cubic-screen/composite.py) · [记录](../../verification/mq-cubic-screen/composite.json)

## 1. 只给一个二次同余时的结论

取奇平方自由数 $L\ge1$，$H\ge1$。考虑非零整数三元组 $(a,b,c)$ 满足 $\max(|a|,|b|,|c|)\le H$。给定长为 $T\ge1$ 的实区间，记 $N_L(H,T)$ 为三元组与区间内整数 $t$ 的配对数，其中
$$
                     4a+4tb+t^2c\equiv0\pmod L .
\tag{1}
$$
下文对区间位置完全一致。按整数 $t$ 去重后的数量也受同一上界控制。只用 (1)，无需判别式符号、半正定性或第二个模数上的附加同余。

**定理。** 对每个 $0<\alpha<1$，有
$$
 \boxed{\displaystyle
  N_L(H,T)\ \ll_\alpha
   H^3(1+T/L)\max\{1,\min(T,L)/H^3\}^{1-\alpha}.}
\tag{2}
$$
特别地，若 $T/H^3$ 和 $L/H^3$ 都趋于无穷，则坏点比例趋于零。对一个完整剩余系，只需 $L/H^3$ 趋于无穷。没有关于 $L$ 的素因子个数或最大素因子的假设。

这里的三次尺度有两个边界。

* 若 $(\lfloor H\rfloor+1)^3>L$，则每个 $t$ 都有非零见证。对固定 $t$ 把三个坐标都在 $[0,H]$ 的整数点按左端剩余类分组，取两个同组点之差即可。这个观察针对无符号限制的整数盒。
* 对所有 $L$ 统一删掉 (2) 中最后的幂一般不可行。取 $H=1$ 和 $(a,b,c)=(1,0,1)$。逐次取新奇素数 $p$ 使 $-1$ 为模 $p$ 平方，只要让 $p$ 整除 $(2n)^2+1$ 且 $n$ 含全部旧素数即可。模这些素数的积 $L$，$t^2+4$ 有 $2^{\omega(L)}$ 个不同的根。这里 $\omega$ 计不同素因子个数。

证明先处理不超过 $H^3$ 的模数，在此范围内连同零三元组按重数计根也只需 $O(H^3)$。其余部分通过删去素因子、按内容分组和区间内的提升次数处理。

## 2. 一条带互素条件的平均根数界

记 $\tau(m)$ 为正因子数，$\varphi$ 为欧拉函数。下文使用 $\tau(m)\ll_\delta m^\delta$ 对每个 $\delta>0$ 成立。逐个素幂 $p^e$ 看，充分大素数满足 $e+1\le2^e\le p^{\delta e}$，其余有限个素数各有一致的补偿常数。还用到 $m/\varphi(m)\le2^{\omega(m)}\le\tau(m)$。

设 $Y\ge2$，$U\ge Y^{1/3}$，$q$ 是正整数且 $q\le Y^{5/3}$。记 $\rho_A(m)$ 为 $z^2\equiv m\bmod A$ 的实际剩余类数，$\rho_1(m)=1$。证明
$$
 \sum_{\substack{1\le A\le Y\\(A,q)=1}}\sqrt{Y/A}
          \sum_{1\le |n|\le U}\rho_A(-nq)
       \ll Y U\frac{\varphi(q)}q .
\tag{3}
$$
特别排除了 $n=0$，它将在第 3 节单算。$\varphi(q)/q$ 使所有频率层之和保持绝对常数。

**带权倍数。** 若正整数 $r\le Y^{1/6}$，则
$$
 \sum_{\substack{A\le Y,\ r\mid A\\(A,q)=1}}\sqrt{Y/A}
       \ll \frac Yr\,\frac{\varphi(q)}q .
\tag{4}
$$
若 $(r,q)>1$ 左端为空。否则置 $Z=Y/r$。对 $A/r$ 用互素容斥，并用 $\sum_{j\le x} j^{-1/2}=2\sqrt x+O(1)$，得左端为
$$
           2Z\,\frac{\varphi(q)}q+O(\sqrt Z\,\tau(q)).
$$
由 $Z\ge Y^{5/6}$、$q\le Y^{5/3}$ 及上述因子数界，误差可吸收。

**高次素幂。** 写 $A=vu$，其中 $v$ 包含 $A$ 中指数至少为二的全部素幂，$u$ 平方自由且 $(u,v)=1$。在 $(A,q)=1$ 时
$$
        \rho_A(-nq)\le 2\tau(A)\sqrt{(A,|n|)} .
$$
事实上，对 $p^e\parallel A$，若 $p^e\mid n$，根数为 $p^{\lfloor e/2\rfloor}$。否则非空时 $v_p(n)=2j<e$，除去 $p^{2j}$ 后的单位平方根有至多两个，二处至多四个，再乘 $p^j$ 个提升。单位情形可将两个根相除，利用 $(z-1)(z+1)\equiv0\bmod p^{e-2j}$，两因子的公因子整除二。乘遍各素数即得。于是
$$
 \sum_{1\le |n|\le U}\rho_A(-nq)
 \le4U\tau(A)\sum_{d\mid A}d^{-1/2}
 \le4U\tau(A)^2 .
\tag{5}
$$
对每个 $v$，其倍数的权和至多 $2Y/v$。仅含指数至少为二的素幂的数满足
$$
        \sum_v v^{-3/4}
         =\prod_p\left(1+\sum_{j\ge2}p^{-3j/4}\right)<\infty .
$$
故 $v>Y^{1/6}$ 的总权至多 $O(Y^{1-1/24})$。乘上 (5) 后由 $\tau(A)^2\tau(q)\ll Y^{1/24}$ 可知这部分满足 (3)。

**平方自由部分。** 下设 $v\le Y^{1/6}$。把 $u$ 的素因子从小到大相乘，取积不超过 $Y^{1/6}$ 的最长初段 $u_0$，可为空。记余下素数个数为 $\ell$。于是 $v u_0\le Y^{1/3}\le U$。在模 $v u_0$ 的完整一周期内，
$$
      \sum_{n\bmod vu_0}\rho_{vu_0}(-nq)=vu_0 ,
$$
因为每个 $z$ 恰好决定一个 $n$。余下每枚素数至多有两个根，所以 (3) 的内和至多 $4U\,2^\ell$。只须证明
$$
           \sum_{\substack{A\le Y,\ (A,q)=1\\v\le Y^{1/6}}}
              \sqrt{Y/A}\,2^\ell\ll Y\,\frac{\varphi(q)}q .
\tag{6}
$$

对整数 $k\ge12$，考虑 $\ell\ge k$ 的 $A$。余下的最小素数 $p$ 满足 $p^k\le Y$。置 $z=Y^{1/k}$，若 $z<2$ 则这一类为空。由前缀最大性，
$$
       u_0>Y^{1/6}/p\ge Y^{1/12},\qquad
       r\mid u_0\ \Longrightarrow\ r\le Y^{1/6}
         \text{ 且其素因子均不超过 }z .
$$
取 $\theta=12\log4/\log z$，在平方自由数上置 $c(r)=\prod_{p\mid r}(p^\theta-1)$，包括 $c(1)=1$。则
$$
                    4^k<u_0^\theta=\sum_{r\mid u_0}c(r).
$$
按 (4) 对每个 $r$ 计算倍数权和，得 $\ell\ge k$ 的总权至多
$$
          O\left(4^{-k}Y\,\frac{\varphi(q)}q
            \prod_{p\le z}\left(1+\frac{p^\theta-1}p\right)\right).
$$
乘积有绝对上界。由凸性，$p^\theta-1\le (4^{12}-1)\log p/\log z$。又 $\sum_{p\le z}(\log p)/p\ll\log z$，这是因为 $m=\lfloor z\rfloor$ 时
$$
          \log(m!)\ge\sum_{p\le m}\lfloor m/p\rfloor\log p
                    \ge \tfrac m2\sum_{p\le m}(\log p)/p .
$$
故可对 $k\ge12$ 求和，因 $\sum 2^k4^{-k}<\infty$。其余用 (4) 中 $r=1$ 的情形即得 (6)，也就证明了 (3)。这里只需绝对常数，没有追求小参数下的数值效果。

## 3. 模数不超过盒体积时的完整计数

对正奇数 $d$ 记 $R_d(a,b,c)$ 为 (1) 以 $d$ 代 $L$ 的模 $d$ 根数。本节不要求 $d$ 平方自由。证明
$$
  \boxed{\displaystyle d\le H^3
      \quad\Longrightarrow\quad
       \sum_{|a|,|b|,|c|\le H}R_d(a,b,c)\ll H^3.}
\tag{7}
$$
这次包括 $(0,0,0)$。在 $d\le8H$ 时，固定 $t,b,c$ 后 $a$ 属于唯一剩余类，故总数至多 $d(2H+1)^2(1+2H/d)$。以下设 $d>8H$。

**频率的精确公式。** 记 $\mathrm e_d(x)=\exp(2\pi\mathrm i x/d)$，取 $R=\lfloor d/(4H)\rfloor$，令
$$
 F(a)=\frac1{R^2}\left|\sum_{j=0}^{R-1}\mathrm e_d(ja)\right|^2
     =\sum_{|y|<R}\frac{R-|y|}{R^2}\mathrm e_d(ya).
$$
在 $|a|\le H$ 时各相位落在长度至多 $\pi/2$ 的弧内，故 $F(a)\ge1/2$。将 (7) 左端放大到 $8\sum_{a,b,c\bmod d}R_d(a,b,c)F(a)F(b)F(c)$。展开时对固定 $t,b,c$ 先消去 $a$，再对 $b,c$ 用等比数列求和，得
$$
 \sum_{a,b,c\bmod d} R_d(a,b,c)\,
         \mathrm e_d(y_1a+y_2b+y_3c)
   = d^2\#\{t\bmod d\mid y_2\equiv t y_1,\ 4y_3\equiv t^2 y_1\bmod d\}.
\tag{8}
$$
若 $y_1=0$，仅零频率有贡献，至多 $8d^3/R^3\ll H^3$。否则令 $g=(|y_1|,d)$、$q=d/g$。非零贡献要求 $g$ 整除 $y_2,y_3$，令 $y=g z$。因 $(z_1,q)=1$，第一式确定 $t\bmod q$，第二式恰要求
$$
                    4z_1z_3-z_2^2\equiv0\pmod q .
\tag{9}
$$
满足时 (8) 中的根数恰为 $g$。特别地，若 $y_2=0$ 则 $q\mid z_3$，由 $|z_3|<q$ 得 $z_3=0$，这一情形没有漏计或另付大因子。

用 $Y=q/H$，记 $D_q$ 为满足 (9)、$(z_1,q)=1$、$z_1\ne0$、$|z_j|\le Y$ 的整数三元组数。因实际范围 $|z_j|<q/(4H)$，只需考虑 $q>4H$。各频率权至多 $R^{-3}$，所以足以证明
$$
                \sum_{\substack{q\mid d\\q>4H}}D_q/q\ll1 .
\tag{10}
$$

**小模数和等式为零的部分。** 写 $4z_1z_3=z_2^2+nq$，则 $|n|\le5q/H^2$。当 $n=0$ 时，若 $z_2=0$，已知 $z_3=0$，只有 $O(Y)$ 种。否则先枚举 $z_2$，再按 $z_1\mid z_2^2$ 枚举，得 $O_\delta(Y^{1+\delta})$ 种。对 $q\le H^{5/2}$ 的所有 $n$，同样做法得
$$
                  D_q\ll_\delta(1+q/H^2)Y^{1+\delta}.
$$
其中 $z_2^2+nq=0$ 时每个 $n$ 至多两个 $z_2$，必须 $z_3=0$，仍只费 $O(Y)$。以上两部分对 (10) 的贡献均有绝对上界。例如取 $\delta=1/32$，用 $d\le H^3$、$Y\le H^2$、$\tau(d)\ll d^{1/32}$，两部分之和至多为 $O(H^{3/32+2/32}(1+H^{1/2})/H)$。

**大模数且 $n\ne0$。** 此时 $q>H^{5/2}$，故 $q\le Y^{5/3}$，$U=5q/H^2\ge Y^{1/3}$。固定 $A=|z_1|$、符号和 $n$。由
$$
                    |z_2^2+nq|\le4AY
$$
可知 $z_2$ 在正负两侧各落入长度至多 $\sqrt{8AY}$ 的区间，因为同号两数之差的平方不超过其平方之差的绝对值。还须 $z_2^2\equiv-nq\bmod A$，每个根类在这些区间内至多给出 $O(\sqrt{Y/A})$ 个整数，每个整数至多给出一个 $z_3$。现在 (3) 给出
$$
  \frac{D_q\text{ 中 }n\ne0\text{ 的项数}}q
       \ll \frac{Y U}q\frac{\varphi(q)}q
       \ll\frac{\varphi(q)}{H^3}.
$$
由 $\sum_{q\mid d}\varphi(q)=d$ 及 $d\le H^3$，得 (10) 和 (7)。

## 4. 内容、公因子与短区间

回到奇平方自由模数 $L$。对每个非零三元组取
$$
               f=(a,b,c,L),\qquad Q=L/f,\qquad h=H/f\ge1 .
$$
除去 $f$ 后得到高度至多 $h$ 的整数三元组，其三个坐标在 $Q$ 的任何素因子处不会同时为零。原条件等价于除后的同余模 $Q$。在任意 $p\mid Q$ 处，多项式非零且次数至多二，故最多两个根，包括降次和重根的情形。对 $p\mid f$ 不作这个断言。

先估计这样的三元组在模 $d\mid Q$ 完整剩余系中的根数之和。若 $d\le h^3$，直接用 (7)。若 $d>h^3$，逐枚删去素因子，首次使余下的 $d'\le h^3$ 即停。最后一次删除之前，已删素数的积严格小于 $d/h^3$。故对任意 $\eta>0$，被删素数的根数乘积至多 $O_\eta((d/h^3)^\eta)$，因为最后一枚只费二，其余用 $2^{\omega(m)}\le\tau(m)\ll_\eta m^\eta$。由中国剩余定理及 (7)，完整计数至多
$$
                O_\eta\big(h^3\max(1,d/h^3)^\eta\big).
\tag{11}
$$
只在处理完被删素数后，才对留下的模数放宽三元组范围并计入零三元组。

若 $Q\le T$，取 $d=Q$，每个根类在给定区间内至多出现 $1+T/Q$ 次。若 $Q>T$，从 $1$ 开始逐枚乘上 $Q$ 的素因子，取首次超过 $T$ 的乘积 $dp$，最后乘上的素数为 $p$。于是 $d\le T$ 且 $(d,p)=1$。每个模 $d$ 根类最多提升为两个模 $dp$ 根类，每个提升在区间内至多出现一次。在两种情形中 $d\le Z=\min(T,L)$，于是 (11) 给出的第 $f$ 组贡献至多
$$
        O_\eta\left(
         \frac{H^3}{f^3}\left(1+\frac{Tf}L\right)
         f^{3\eta}\max(1,Z/H^3)^\eta\right).
$$
取 $0<\eta\le\min(1-\alpha,1/4)$，则 $\sum_{f\ge1}f^{-2+3\eta}$ 收敛。合计即得 (2)。这也覆盖 $Q=1$ 的情形。

## 5. 在筛选中的含义

设某一步的每个坏位置都推出 (1) 中的一个非零三元组，$H\le C B$，$B\ge1$。例如[密度稿](mq-cubic-density.md)第 3 节对同一形式的全实见证可取 $H=3M$。将[主稿](mq-cubic-screen.md)式 (3) 中的整数参数改记为 $x$，取本文 $t=2x$ 和 $L=A$ 即从首个同余得到 (1)。若实际位置只用固定间距的子格，可先对全体整数计数。

由 (2)，在长为 $T$ 的区间内，将不同坏位置去重并除以 $T$，比例至多
$$
          O_{\alpha,C}\big((B^3/T)^\alpha+(B^3/L)^\alpha\big).
\tag{12}
$$
当 $\min(T,L)<H^3$ 时直接用整数点数至多 $T+1$，其余情形用 (2)。[主稿](mq-cubic-screen.md)式 (7) 的短区间项为 $O(\sqrt{M/T})$，还允许一般奇模数。这里限于奇平方自由模数，完整周期的密度上界可取 $O_\alpha((M^3/L)^\alpha)$。

反向用[密度稿](mq-cubic-density.md)第 4 节。$L=1$ 时直接用 $(1,0,1)$。$L>1$ 且缺少正定整数见证时，必有 (1) 的非零三元组，高度小于 $\sqrt{10L/(3M)}$。若此界小于一则没有遗漏，否则由 (12) 得遗漏比例至多
$$
            O_\alpha\left(
             \left(\frac{(L/M)^{3/2}}T\right)^\alpha
                        +(L/M^3)^{\alpha/2}\right).
$$
因此在任意奇平方自由模数上，若 $L=o(M^3)$，完整周期中的正定整数可行密度趋于一。

多步时，对只使用这个同余的一组筛选步 $\rho$，可令
$$
 E=1+\left(\sum_\rho B_\rho^{3\alpha}\right)^{1/\alpha},
 \qquad
                 \sum_\rho(B_\rho^3/L_\rho)^\alpha\longrightarrow0 .
$$
在 $T=C_0E$ 的区间上用 (12) 并合，先固定充分大的 $C_0$，再推后块，就能让坏点数小于任一预先固定正密度的格点数。若用于[前一版的逆合并](mq-gram-descent.md)，主方向恢复和预处理仍需另行核对这个 $E$ 所允许的平移幅度。附加同余能给出的判据另见主稿。

## 6. 有限核验

[脚本](../../verification/mq-cubic-screen/composite.py)及[记录](../../verification/mq-cubic-screen/composite.json)按整数等式检查 1,282,855 个频率，其中 448 个有贡献的非零频率满足 $y_2=0$。另核验 965 个根数整周期、348,516 个非零 $n$ 及余部有 22 和 31 枚素数的前缀分组。五个区间共枚举 70,062 个非零三元组，直接按位置求解及按内容提升均得 109,788 个配对。十个分裂素数的例子有 1,024 个不同根。有限样本不证明各绝对常数、全部区间上的渐近估计或数域中的 Gram 转移。
