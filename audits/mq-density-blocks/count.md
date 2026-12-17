# 互补因子对的两类几何例外

2026 年 12 月 17 日。项目内 AI 辅助推导与有限复算，尚未作外部评审或形式化验证。[前稿的有限表](../../research/open-directions/mq-quadratic-factors.md) · [前稿的约化型审读](../mq-quadratic-factors/forms.md) · [核验程序](../../verification/mq-density-blocks/count.py) · [运行记录](../../verification/mq-density-blocks/count.json)

前稿固定了正定二元型的行列式，先由一个本原整行和约化型恢复因子。本篇允许行列式参数改变，直接数整数对。证明只需面积一格、幺模条件与一条近似正交约束。任一块只要有一对触发几何条件，就可计入上界。反过来，触发条件不推出平方和表示恢复失败。

## 1. 设定和结论

设 $W\ge2$，$W\le w<2W$ 为奇平方自由整数，$1<a<b$，$ab=w$。取二幂 $A,B$，使
$$
               A\le a<2A,\qquad B\le b<2B,\qquad A\le B .
$$
称上式确定的范围为一个盒。给定 $0<\rho\le1/4$，考虑面积一的格
$$
 \Lambda_{a,b}=\left\{\left(\frac{u}{\sqrt b},
              \sqrt a\,u-\sqrt b\,v\right)\ \middle|\ u,v\in\mathbb Z\right\}.
$$

* 若最短非零向量长小于 $\rho$，则每盒至多有 $40\rho^2 AB$ 对，全段共 $O(\rho^2W\log(2W))$ 对。
* 给定单位实列 $z$、$H\ge0$、$0\le\delta\le1$、$R\ge1$。考虑存在两条整数行 $r,s$ 满足
$$
\begin{split}
 |\det(r,s)|&=1,\qquad \|s\|\le R\sqrt A,\qquad
                \|\sqrt a\,r-\sqrt b\,s\|\le R,\\
 |sz|&\le H/\sqrt b+\delta\sqrt a .
\end{split}                                                       \tag{1}
$$
  对每个方向、每个盒，满足条件的整数对个数至多
$$
 140 R^2 B+
 560 R(1+2\log R)\big(H\sqrt{AB}+\sqrt2\,\delta AB\big).            \tag{2}
$$
  进一步限制 $a\ge Y\ge1$，对同一方向全段至多
$$
 O\!\left((R^2+RH\log(2R))\,\frac W Y
             +R\log(2R)\,\delta W\log(2W)\right).                 \tag{3}
$$

两个上界都适用于不同 $w$ 的个数。式 (3) 只对当前计入的互补对要求 $a\ge Y$，允许同一 $w$ 有其他更小的因数，因而不要求最小素因子达到 $Y$。对预先给定的一张有限方向表可将 (3) 直接乘表长。取 $R\ll1/\rho$、$H\ge1$ 就有每方向 $O((H/\rho)^2(W/Y+\delta W\log(2W)))$，隐常数可依赖 $R\rho$ 的固定上界。式 (1) 至 (3) 也允许 $H=0$ 或 $\delta=0$。没有要求 $z$ 有理，方向可依赖尺度，但每次计数时须先固定。

## 2. 由短向量数非零整数差

取最短向量对应的本原整数对 $(u,v)$。若 $u=0$，长度至少为 $\sqrt b$。同时换号使 $u>0$ 后，若 $v\le0$，长度至少为 $\sqrt a$。因此 $u,v$ 都为正。由
$$
 u<\rho\sqrt b,\qquad |\sqrt a\,u-\sqrt b\,v|<\rho
$$
得 $b>16$，且
$$
 v<\rho(\sqrt a+1/\sqrt b)<2\rho\sqrt A,\qquad
 \tfrac12\sqrt{B/A}\,v<u<2\sqrt{B/A}\,v .
$$
第二个区间用到 $\rho/(\sqrt b\,v)<1/16$。令 $\Delta=au^2-bv^2$。因 $ab$ 非平方，$\Delta\ne0$，从而
$$
             1\le|\Delta|<\rho(2\sqrt b\,v+\rho)<4\rho\sqrt B\,v .
$$
固定 $u,v,\Delta$ 后，$au^2\equiv\Delta\bmod v^2$ 唯一确定 $a$ 的同余类，随后 $b$ 唯一。$v=1$ 时只有一个模一的类。因 $v^2<4\rho^2 A\le A/4$，每类至多有 $1+A/v^2\le5A/(4v^2)$ 个候选。固定 $v$ 时的上界为
$$
 (2\sqrt{B/A}\,v)(8\rho\sqrt B\,v)\frac{5A}{4v^2}
                   =20\rho B\sqrt A .
$$
再计入 $v<2\rho\sqrt A$ 即得所述常数。非零差使第二因子无须加一。若去掉非平方假设，例如 $(a,b,u,v)=(25,225,3,1)$，差为零而向量长 $1/5<1/4$，这一步须另作处理。

全段有 $W/4<AB<2W$。每个 $A$ 至多配三个二幂 $B$，且 $A<\sqrt{2W}$，求和给出第一项。还可用 $A>1/(4\rho^2)$ 缩短求和范围。

## 3. 非短格的基与本原行计数

若最短长度 $\lambda\ge\rho$，取最短本原格向量，补成格基并沿第一向量作整数平移，使第二向量在第一方向上的投影绝对值至多 $\lambda/2$。垂直分量绝对值为 $1/\lambda$，故
$$
                \lambda^2\le\lambda^2/4+1/\lambda^2,\qquad
                \lambda^2\le2/\sqrt3 .
$$
记对应的整数基矩阵行向量为 $r,s$。以两个格基向量为列的矩阵为
$$
                  \begin{pmatrix}r/\sqrt b\\ \sqrt a\,r-\sqrt b\,s\end{pmatrix}.
$$
其 Frobenius 范数不超过 $2/\rho$。故 $\|r\|\le 2\sqrt b/\rho$，$\|s\|\le2(\sqrt a+1/\sqrt b)/\rho$。取 $R=5/\rho$ 可满足 (1) 第一行。第二行的条带约束需要另外给出。

以下只假设 (1)。将误差行与 $s$ 取行列式得
$$
         \sqrt a=|\det(\sqrt a\,r-\sqrt b\,s,s)|
                        \le R\|s\| .
$$
因此 $s$ 本原，$\sqrt A/R\le\|s\|\le R\sqrt A$。写
$$
        D_0=H/\sqrt B+\delta\sqrt{2A},\qquad
        l=\sqrt A/R,\qquad L=R\sqrt A .
$$
在 $l\le\|s\|\le T\le L$、$|sz|\le D_0$ 内，记所有本原整行数为 $N(T)$。若集合非空，选其中最长的 $s_0$。在 $z$ 及其垂线方向展开行列式，得
$$
                  |\det(s_0,s)|\le 2T D_0 .
$$
同一整数值对应的行之差是 $s_0$ 的整数倍，因 $s_0$ 本原。每个值至多对应两行。若有三行，首尾相距至少 $2\|s_0\|$，只能是所处闭圆盘的一对直径端点，中间行必为零，矛盾。故
$$
       N(T)\le 2+8T D_0,\qquad
       N(L)\ll1+R(H\sqrt{A/B}+\delta A).                          \tag{4}
$$
此处只对一个行列式计数。若用两条独立参考行并分别数两个行列式，粗乘会产生宽度的平方。

再用 $1/x=1/L+\int_x^L t^{-2}\,dt$ 得
$$
 \sum_s\frac1{\|s\|}=\frac{N(L)}{L}+\int_l^L\frac{N(t)}{t^2}\,dt
 \le\frac{2R}{\sqrt A}+8D_0(1+2\log R).                          \tag{5}
$$

## 4. 补行和区间的计数

若 $R>\sqrt A$，每盒至多 $AB\le R^2B$ 对，以下设 $R\le\sqrt A$。固定 $a,s$，把 $\det(r,s)$ 的正负两种符号分开。各自全部整数解为 $r_0+ns$，$n\in\mathbb Z$。令 $x=r\cdot s/\|s\|^2$，每一符号下 $x$ 按间距一步变化。误差投影给出
$$
                       |\sqrt a\,x-\sqrt b|\le R/\|s\| .
$$
让 $b$ 遍历整盒，$x$ 可用区间长度至多 $\sqrt{2B/A}+2R/(\sqrt A\|s\|)$。因 $\|s\|\ge1$，两种符号共至多 $10\sqrt{B/A}$ 个 $r$。再固定 $r$，$\sqrt b$ 落在长度至多 $2R/\|s\|$ 的区间内。两端都限制在 $[\sqrt B,\sqrt{2B}]$ 后，可用的整数 $b$ 至多
$$
              1+4\sqrt{2B}R/\|s\|\le 7R\sqrt B/\|s\|
$$
个，这里用 $\|s\|\le R\sqrt A\le R\sqrt B$。计入 $a$ 的 $A$ 个位置，固定 $s$ 的代价至多 $70 RB\sqrt A/\|s\|$。代入 (5) 得 (2)。直接用 (4) 和 $\|s\|\ge\sqrt A/R$ 也能得到较粗的 $O(R^2B(1+RH+R\delta A))$。

若 $Y\ge\sqrt{2W}$ 则无候选。否则 $Y/2<A<\sqrt{2W}$，每个 $A$ 只配至多三个 $B$，故
$$
 \sum B\ll W/Y,\qquad
 \sum\sqrt{AB}\ll \sqrt W(1+\log(2W/Y^2))\ll W/Y,\qquad
 \sum AB\ll W(1+\log(2W/Y^2)).
$$
将 (2) 按盒相加即得 (3)。当 $Y$ 接近 $\sqrt W$ 时，最后一项的对数可以保留这里的较短形式。

## 5. 几何估计的边界

下列构造均只核对指定互补对。不要求同块的其余互补对都满足非短条件，亦不要求该方向被实际的表示恢复论证选中。它们检验的是上述绝对计数的量级。

### 5.1. 短向量的平方因子

令 $A=B=k^2$，$k$ 为充分大的二幂，$W=A^2$。取 $\rho=3/k$，$A\le a<4A/3$ 为奇数，$b=a+4$。则 $a,b$ 互素，$W\le ab<2W$，$ab\equiv1\bmod4$。向量 $(u,v)=(1,1)$ 的格长平方为
$$
                   1/b+\frac{16}{(\sqrt a+\sqrt b)^2}<5/A<\rho^2 .
$$
以 $L_0=A/3$ 记区间长度。对每个奇素数 $p\le\sqrt{2A}$，去掉 $p^2\mid a$ 或 $p^2\mid b$ 至多损失 $L_0/p^2+O(1)$ 个奇数。由
$$
        \sum_{p\ {\rm 奇素数}}\frac1{p^2}
        \le\sum_{m\ge1}\frac1{(2m+1)^2}
        <\sum_{m\ge1}\frac1{4m(m+1)}=\frac14
$$
可知仍有 $\gg A$ 个选择。乘积随 $a$ 严格增加，因此有 $\gg\rho^2 AB$ 个不同的奇平方自由块。不能把每盒的 $\rho^2$ 一致换为 $\rho^{2+\varepsilon}$。

### 5.2. 宽度为零时的 $W/Y$

仍取 $A=B=k^2$，$W=A^2$，令 $Y=A$、$\rho=1/4$。在整个盒中固定
$$
 r=(k+1,1),\qquad s=(k,1),\qquad z=(1,-k)^{\mathsf T}/\sqrt{1+k^2}.
$$
有 $\det(r,s)=1$ 且 $sz=0$。各取 $1\le t,c\le k/4$ 内的奇整数，令
$$
             a=k^2+kt+c,\qquad b=(k+1)^2+(k+2)t+c+1 .
$$
当 $k\ge64$ 时，$A\le a<b<4A/3$，$b-a=2(k+1+t)$ 是四的倍数。两数均奇且 $ab\equiv1\bmod4$。按 $(t,c)$ 的字典序，$a,b$ 都严格增加，故所有乘积不同且都在 $[W,2W)$。

由
$$
 |(k+1)^2a-k^2b|=|kt+(2k+1)c-k^2|<k^2
$$
可知误差行的第一坐标绝对值小于 $1/2$。第二坐标绝对值为 $(b-a)/(\sqrt b+\sqrt a)<13/10$。又 $\|r\|/\sqrt b<3/2$，所以第 3 节所示格基矩阵的 Frobenius 范数小于三。面积为一，其逆矩阵的 Frobenius 范数与原矩阵相同，故最短长度大于 $1/3$。取 $R=4$ 即可满足 (1)，甚至可令 $H=\delta=0$。

尚需保证 $ab$ 平方自由。对每个固定奇素数 $p$，仿射映射 $(t,c)\mapsto(a,b)$ 的行列式为 $-2$，故模 $p^2$ 可逆。在奇数网格上，$p^2\mid a$、$p^2\mid b$ 或 $p\mid a,b$ 的总比例至多 $3/p^2+o(1)$。先对固定 $M$ 以内的奇素数求和，总损失比例小于 $3/4+o(1)$。对 $p>M$，由 $a,b$ 分别单射，前两项合计至多
$$
                O\!\left(\sum_{M<p<2k}(k^2/p^2+1)\right)
                     =O(k^2/M+k).
$$
最后一项需 $p\mid k+1+t$ 且 $p\mid k^2+kt+c$。先限制 $t$ 再限制 $c$，总数至多
$$
                 O\!\left(\sum_{M<p<2k}(k/p+1)^2\right)
                       =O(k^2/M+k\log k).
$$
先取 $M$ 足够大，再令 $k$ 增长，余下 $\gg k^2$ 个不同的奇平方自由块，达到 $W/Y$ 量级。这里每个尺度都允许重新指定一个方向。

### 5.3. $\delta$ 的一次幂

再取 $A=B$ 为大二幂、$W=A^2$ 和 $Y=A$。取 $A\le a<4A/3$、$4A/3\le b<3A/2$，两数均模四余一。满足 $ab$ 平方自由的整数对有 $\gg A^2$ 个。事实上对每个固定奇素数，三种坏条件的比例仍至多 $3/p^2+o(1)$。对 $p>M$，前两种的合计为 $O(A^2/M+A^{3/2})$，由固定一项后对另一项数平方倍数得到。公因子的损失至多 $O(\sum_{M<p<2A}(A/p+1)^2)=O(A^2/M+A\log A)$。仍先固定大 $M$。

将 $\rho$ 固定得足够小，第 2 节至多删去 $40\rho^2 A^2$ 对，尚有 $\gg A^2$ 对。各自按第 3 节选一个基，固定 $R=5/\rho$。在单位圆上均匀取 $z$。每一对满足 $|sz|\le\delta\sqrt a$ 的概率为
$$
 \frac2\pi\arcsin\!\left(\min(1,\delta\sqrt a/\|s\|)\right)
                       \ge\frac{2\delta}{\pi R}.
$$
故有一个方向同时覆盖 $\gg_R\delta A^2$ 对。任取 $\eta>0$，每个 $w$ 对应的因子对个数至多 $O_\eta(w^\eta)$。为见此，若 $p\ge2^{1/\eta}$，则 $e+1\le2^e\le p^{\eta e}$，其余有限个素数各自的 $(e+1)p^{-\eta e}$ 有界，逐素相乘即可。故不同 $w$ 至少有 $\gg_{R,\eta}\delta A^{2-2\eta}$ 个。

取 $\delta=A^{-1/2}$ 和 $0<\eta<\min(1/4,\varepsilon/4)$，这已排除在 (3) 中把 $\delta$ 一致替换为 $\delta^{1+\varepsilon}$。以上没有证明对数损失必需，也没有在素因子数受限或限定方向来源的子族中证明同样的最优性。

## 6. 有限核验及范围

[程序](../../verification/mq-density-blocks/count.py)只用 Python 3.10 以上标准库。无参数重建[记录](../../verification/mq-density-blocks/count.json)，传入 `--check` 逐字节比较。记录内有脚本原始字节的 SHA-256。比较根式时先判断符号再平方，使用整数与有理数。

* 六个盒中共检查 100,944 个奇平方自由乘积的因子对。直接遍历 $0<v\le u<\rho\sqrt b$ 内的本原对，另一路从 $v,u,\Delta$ 出发遍历 47,054 条同余进程。两路所得 $(a,b,u,v)$ 集合相同，共 4,452 项。$v>u$ 时第二坐标绝对值至少为 $\sqrt b$，无需检查。
* 五个条带盒取 $R=4$，另施加 $\|r\|\le R\sqrt B$，逐一检验本原行、行列式、投影、误差与 $b$ 区间。共得到 16,556 组 $(a,b,r,s)$。一个轴方向虽有两条候选本原行，却没有通过误差检验的对。最大纤维大小为二。
* 第 5.1、5.2 节的两族按下表复算。第二族同时检查所有参数的严格递增、行列式和误差。表项是各族不同奇平方自由乘积的个数。

| $k$ | 短向量族 | 零宽条带族 |
|---:|---:|---:|
| 64 | 439 | 33 |
| 128 | 1,766 | 149 |
| 256 | 7,014 | 584 |
| 512 | 28,226 | 2,359 |
| 1024 | 112,761 | 9,398 |

这些有限计算未检查每个 $w$ 的其他全部互补对，也不涉及实际竞争表示、统一恢复窗口或第 5.3 节的渐近平均。
