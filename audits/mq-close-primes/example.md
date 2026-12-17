# 同一对素数、三行和全部整数偏移的精确分类

2026 年 12 月 17 日。项目内 AI 辅助推导与有限核验。[主稿](../../research/open-directions/mq-close-primes.md) · [一般负平移](pair.md) · [程序](../../verification/mq-close-primes/example.py) · [精确记录](../../verification/mq-close-primes/example.json)。未作外部同行评审或形式化验证。

## 1. 结论与一组素数证书

在 $\Omega=\mathbb Q(\sqrt d:d\ge1)$ 中取素数 $p<q$。要求
$$
 p\equiv q\equiv1\pmod4,\qquad p\equiv q\pmod8,\qquad
 s=(q-p)/4\ge8,\qquad p>65536s^2 .
 \tag{1}
$$
写
$$
 h=(p+q)/2,\qquad w=pq,\qquad F=\mathbb Q(\sqrt w),\qquad
 L=\frac{\sqrt p+\sqrt q}{2},\qquad \theta=L^2=\frac{h+\sqrt w}{2}.
$$
此时 $s$ 偶，$h\equiv1\bmod4$，$\theta^2=h\theta-s^2$。取
$$
 X=(0,1,1)^{\mathsf T},\quad Z=(1,3,4)^{\mathsf T},\qquad
 Y_k=X+(\theta+k)Z\in\mathcal O_F^3,\qquad k\in\mathbb Z.
$$
称 $k$ 合格，若三行的任意子集所给的平方和在 $\mathcal O_\Omega$ 中都只有规定表示，允许任意有限行数，表示只差换序、逐行变号及零行。

**精确分界。** 令
$$
 M_\varepsilon=
 \left\lfloor\frac{\lfloor\sqrt{13s^2-4}\rfloor+7\varepsilon}{26}\right\rfloor
 \qquad (\varepsilon=\pm1).
$$
全部合格的整数恰为
$$
          [-M_+,-1]\ \cup\ [-h,-h+M_-] .                         \tag{2}
$$
对这些 $k$，每个子集的长度在 $\mathcal O_F$ 和 $\mathcal O_\Omega$ 中都等于子集大小，故三行同时给出长度三。八个和的绝对迹互异，任意非空有限个非零差的乘积都完全正规，允许重复。对区间外的 $k$，下文指出至少一个破坏唯一性的子集，不断言其余子集的长度。

**大素数对。** 取
$$
 c_0=324518553658426726783156129855071,\quad
 p=1+c_0\,2^{96},\qquad q=p+2^{96}.
$$
于是 $s=2^{94}$，且
$$
             M_+=2746742330826673146322703041,\qquad M_-=M_+-1 .
$$
两段各含 $M_+$ 个整数，合计 $5493484661653346292645406082$ 个。对 $(u,d,b)=(p,101,5),(q,103,3)$，[记录](../../verification/mq-close-primes/example.json)给出了以下运算的精确余数。
$$
  2^{96}d\mid u-1,\qquad (2^{96}d)^2>u,\qquad
  b^{(u-1)/2}\equiv-1\bmod u,\qquad
  \gcd(b^{(u-1)/d}-1,u)=1 .
$$
这里 $d$ 由试除判素。对任一素因子 $l\mid u$，$b$ 模 $l$ 的阶整除 $u-1$，却不能整除 $(u-1)/2$ 或 $(u-1)/d$。因此 $2^{96}d\mid l-1$，每个素因子都大于 $\sqrt u$，证明 $u$ 为素数。条件 (1) 直接由 $c_0>2^{108}$ 得到。

## 2. 两支统一记号

$h$ 奇，故 $h+2k$ 不可能为零。定义
$$
 (\varepsilon,m)=
 \begin{cases}
 (1,-k),&h+2k>0,\\
 (-1,h+k),&h+2k<0 .
 \end{cases}
$$
两支都有 $h-2m=|h+2k|>0$。后一支先把 $\theta$ 换成 $h-\theta$，再将整列取负，所得为
$$
                   \varepsilon X+(\theta-m)Z .                    \tag{3}
$$
前一支本来就是 (3)。该共轭可由翻转 $\sqrt p$ 在 $\Omega$ 上实现，故两种写法的表示问题等价。对任意行子集沿用 $X,Z$ 表示其限制，记 $P=\varepsilon X-mZ$。列的自内积记作 $P^2$，实嵌入下的欧氏范数记为 $\|P\|$。全三行时
$$
 X^2=2,\quad Z^2=26,\quad X\cdot Z=7,\qquad
 B_\varepsilon(m)=P^2=26m^2-14\varepsilon m+2 .
$$
对其他子集有 $P^2\le B_\varepsilon(m)$。本例的核心阈值是
$$
 B_\varepsilon(m)<s^2/2
       \quad\Longleftrightarrow\quad
              (26m-7\varepsilon)^2<13s^2-3 .                      \tag{4}
$$
当 $m\ge1$ 或 $(\varepsilon,m)=(-1,0)$ 时，(4) 恰为 $m\le M_\varepsilon$，且 $M_\varepsilon<s$。以下先在 $0\le m\le s$ 内作估计。

## 3. 取整与两支估计

令 $E$ 为 $\Omega$ 内由除 $p,q$ 外的所有素根生成的域。其有限子域在 $p,q$ 处不分歧，因为逐次添加单位的平方根在这些奇素位不分歧。两枚素数各自在相应素位赋值为一，故在 $E$ 上有独立翻号。任取与 (3) 同平方范数的整列，唯一展开为
$$
                  Y'=A+B\sqrt w+c\sqrt p+d\sqrt q,
                  \qquad A,B,c,d\text{ 在 }E\text{ 中}.
$$
各次计算可放在有限数域内。四种翻号带符号相加得到 $4A,4B\sqrt w,4c\sqrt p,4d\sqrt q$ 都整。除根式时只在相应奇素位损失半步，不分歧性给出 $4A,4B,4c,4d$ 都整。

记 $\theta_\pm=(h\pm\sqrt w)/2$ 为两实值。由 $\theta_+>p$ 及 $\theta_-\theta_+=s^2$ 得 $0<\theta_-<1$。在 $E$ 的任意实嵌入上选相同符号和相反符号两组扩张，令
$$
          N_\pm=\|\varepsilon X+(\theta_\pm-m)Z\| .
$$
由 $0\le m\le s$ 及 (1)，有 $N_+\le2+6h\le7p$ 和 $N_-\le2+6(s+1)\le7s$。各组内两个竞争列的半和与半差范数均至多 $N_\pm$。特别地 $\|c\sqrt p\pm d\sqrt q\|\le N_\pm$，平方根取正。于是
$$
 \begin{aligned}
 \|c-d\|
 &\le \tfrac12(p^{-1/2}-q^{-1/2})N_+
          +\tfrac12(p^{-1/2}+q^{-1/2})N_-\\
 &\le sN_+/p^{3/2}+N_-/\sqrt p
 \le14s/\sqrt p<1/4 .
 \end{aligned}
$$
每个坐标用 $4(c-d)$ 的整元范数即得 $c=d=C$。置
$$
 U=A-hB,\qquad V=2B,\qquad Y'=U+\theta V+2CL .
$$
半和给出 $\|U+\theta_\pm V\|\le N_\pm$。故所有嵌入下
$$
          \|V\|\le(N_++N_-)/\sqrt w\le8,\qquad
          \|U\|\le N_-+\theta_-\|V\|\le8s .                        \tag{5}
$$

**二处分母。** 已知 $2V$ 整。对翻转 $\sqrt p$ 的 $\sigma_p$，
$$
           (Y'-\sigma_pY')/\sqrt p=2C+V\sqrt q
$$
在除 $p$ 外各处整。在 $p$ 处可由 $4C,2V$ 整直接看出也整。减去 $2V(\sqrt q-1)/2$ 得 $b=2C+V$ 整。又 $L$ 整且
$$
        (\theta-L)/2=
        \frac{(\sqrt p-1)(\sqrt q-1)}4+\frac{h-1}{4}
$$
整，故 $U=Y'-bL-V(\theta-L)$ 整。这些整性使用了 (1) 的同余条件。

## 4. 阈值内的唯一性

将 $Y'$ 与同时翻转 $\sqrt p,\sqrt q$ 的像所给的平方和平均，得到
$$
         (U+\theta V)^2+4\theta C^2=(P+\theta Z)^2 .
$$
用 $\theta^2=h\theta-s^2$ 并比较 $E$ 上的系数，记 $\Delta=V^2-Z^2$，有
$$
      U^2=P^2+s^2\Delta,\qquad
      2U\cdot V+h\Delta+4C^2=2P\cdot Z .                          \tag{6}
$$
将 $4C^2=(b-V)^2$ 代入第二式。因 $U,b,2V$ 都整，故 $(h+1)V^2$ 整。又 $4V^2$ 整，而 $\gcd(h+1,4)=2$，遂知 **$2\Delta$ 整**。

在 (4) 内第一式给每个共轭 $2\Delta\ge-2P^2/s^2>-1$。第二式中 $4C^2$ 非负，结合 (5) 和 $\|P\|\le7s$ 得
$$
              2\Delta\le 4(7s\cdot6+8s\cdot8)/h=424s/h<1 .
$$
取范数即 $\Delta=0$。此时由 (6) 可知 $4C^2$ 也是整元。令 $\lambda=-m+\varepsilon/4$。对各子集均有
$$
 \|U-\lambda V\|^2=\|P-\lambda Z\|^2+4\lambda C^2
        \le 1/8+4\lambda C^2 ,
$$
因为全三行的 $X-Z/4=(-1/4,1/4,0)^{\mathsf T}$。若 $m\ge1$ 或 $(\varepsilon,m)=(-1,0)$，则 $\lambda\le-1/4$。若 $C\ne0$，全正整元 $4C^2$ 有一个共轭至少为一，右侧至多 $1/8-1/4<0$，矛盾。因此 $C=0$。

由 $b=2C+V$ 整得 $V$ 整。(6) 现在给
$$
             \operatorname{Gram}(U+mV,V)
                          =\operatorname{Gram}(\varepsilon X,Z).
$$
右侧输入的前两行组成行列式为 $\pm1$ 的矩阵，第三行是它们的和。经整幺模换列变成 $(1,0),(0,1),(1,1)$。任取其中一行或两行，可再换列化为单位行，整平方范数为一的列只能有一个非零条目 $\pm1$。这是因为非零全实整元的平方共轭平均至少一，等号只可为 $\pm1$。全三行时两列平方范数均为二、内积为一。若一列仅一个非零条目，则它为 $\pm\sqrt2$，另一列对应条目 $\pm1/\sqrt2$ 不整。故两列各有两个有符号单位，恰共用一行，且该行两符号相同。于是所有子集均只给原有行，允许逐行变号、换序与零行。重新合并即得标量唯一性。

为检查迹及完全正规性，按行权 $1,2,4$ 的掩码从零至七排列。$Z^2$ 的子集值严格递增，$X\cdot Z$ 的子集值介于零和七。式 (3) 的子集平方和为
$$
         P^2-s^2 Z^2+\theta\big((h-2m)Z^2+2\varepsilon X\cdot Z\big).
$$
两掩码从小到大作差时，$\theta$ 的系数增加至少 $h-2s-14>0$，其余部分变化的绝对值至多 $52s^2+14s+2<h/2$。因此改写在 $1,\sqrt w$ 上后两个坐标均严格递增。每个非零差的两坐标同号，任意非空差积也如此。两坐标非零即保证其与二次共轭线性独立。对负分支还原共轭只会整体翻转根式坐标的符号，故迹区分和完全正规性仍成立。

## 5. 区间外的显式表示

以下仍用 (3)。写 $b$ 份 $x^2$ 表示把同一个平方重复 $b$ 次，$b$ 为非负整数。

* 若 $m<0$，令 $j=-m$。首行有 $(j+\theta)^2=(j-\theta)^2+4jL^2$。
* 若 $(\varepsilon,m)=(1,0)$，第三行有 $(1+4\theta)^2=(1-4\theta)^2+(4L)^2$。这给出 $k=-1$ 唯一而 $k=0$ 破坏唯一性的相邻分界。
* 若 $M_\varepsilon<m<s$，全三行的平方和有下列另一表示。
$$
 25\theta^2+
 \left(\frac{\theta+L}{2}\right)^2+
 \left(\frac{\theta-L}{2}\right)^2+
 \left(B_\varepsilon(m)-\frac{s^2}2\right)1^2+
 \left(\frac{h-1}{2}+14\varepsilon-52m\right)L^2 .
 \tag{7}
$$
  两个半和均整。末两项的重数为非负整数，因为 (4) 已失败、$s$ 偶且 $h>104s+29$。中间两个平方之和为 $(\theta^2+\theta)/2$，展开即得 (7)。这说明 (4) 首次失败时就有实际的额外表示。
* 若 $m\ge s$，首行有 $(\theta-m)^2=(m^2-s^2)1^2+(h-2m)L^2$。第二项的重数为正。若第一项为零，则第二项重数为 $p>1$。特别地，在 $k\le-s$ 且 $h+2k>0$ 的整段都有此额外表示。

各式都给出不同的非零项数，故确实破坏唯一性。对负分支逆用共轭即可。这穷尽所有整数 $k$，证明 (2)。

## 6. 可复核范围与无穷性

[程序](../../verification/mq-close-primes/example.py)只用 Python 3.10 以上标准库，无参数生成[记录](../../verification/mq-close-primes/example.json)，带 `--check` 复算并逐字节比较。记录含脚本原字节的 SHA-256。除大素数对外，另以试除判定 $p=67109573,\ q=67109701$ 为素数。此时 $s=32$，两个区间分别是 $[-4,-1]$ 和 $[-67109637,-67109633]$，合计九个位置。

程序在大素数对每个分支选十二个位置，小素数对每支选三十七个位置，后者包含全部 $0\le m\le s$。共核对 784 次子集共轭恒等式，并检查统一数值界、阈值两侧、迹排序和显式额外表示。大区间内的全称结论依靠上面的证明，未逐点穷举，也未枚举任意竞争表示。

最后，(1) 允许无穷多个两两不交的素数对，且 $s\to\infty$。给一个初等理由。对实数 $\sigma>1$，将 $\zeta(\sigma)$ 乘以交错奇数级数 $1-3^{-\sigma}+5^{-\sigma}-\cdots$。后者至少为 $1-3^{-\sigma}$，所以乘积在 $\sigma\downarrow1$ 时发散。按绝对收敛展开欧拉乘积，二处因子有界，模四余三素数处各为 $(1-p^{-2\sigma})^{-1}$，乘积有界。模四余一素数处各为 $(1-p^{-\sigma})^{-2}$，故这些素数的倒数和发散。因此无穷多个二幂区间 $[x,2x)$ 至少含 $x^{3/4}$ 枚模四余一素数，否则尾部倒数和收敛。保留模八较多的一类，再分成长至多 $x^{3/8}$ 的小段，某段内有 $\gg x^{1/8}$ 枚。取其中首尾两枚得 $s\to\infty$ 且 $s^2/p\to0$，故最终满足 (1)。
