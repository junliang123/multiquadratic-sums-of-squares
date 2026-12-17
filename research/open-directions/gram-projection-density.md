# 所有非零投影都保留正比例原行的短整数 Gram 表示

第三篇研究补记。本文分析[单对数上界稿第 5 节](gram-adaptive-upper.md)中的投影计数和[高度熵稿定理二](gram-height-entropy.md)中的行列式项，兼顾[数位归约稿](gram-digit-reduction.md)提出的高度范围。以下为项目内推导，尚待独立审读。

## 1. 要区分的两个量

取整矩阵 $A\in\mathbb Z^{N\times m}$，写 $G=A^{\mathsf T}A$，设 $G$ 正定。记

$$
 H(G)=\max_iG_{ii}=\max_{i,j}|G_{ij}|,\qquad
 \ell(G)=\min\{l\mid G=Y^{\mathsf T}Y,\ Y\in\mathbb Z^{l\times m}\}.
$$

对可逆实矩阵 $R$ 满足 $G=R^{\mathsf T}R$，记 $A$ 的行是 $b_i$，归一化行向量的转置为 $v_i=R^{-\mathsf T}b_i^{\mathsf T}$。有 $\sum_i v_i v_i^{\mathsf T}=I_m$。给定正交投影 $\Pi$，若要求原样保留所有 $\Pi v_i\ne0$ 的行，费用由给定表示决定。$\ell(G)$ 则允许把全部行改写。

**命题。** 对充分大的 $m=3h$，存在上述 $A,G$，使

$$
 N\asymp m^2\ln m,\qquad
 \max_{i,j}|A_{ij}|\ll(\ln m)^2,\qquad
 H(G)\ll m^2(\ln m)^3. \tag{1}
$$

各行本原且模正负两两不同。任意非零实线性映射 $F$ 从 $\mathbb R^m$ 到任意有限维实空间，都有

$$
 \#\{i\mid F v_i\ne0\}\ge N/512. \tag{2}
$$

同时，置 $D_0=65536m\lceil\log_2(2m)\rceil$，有

$$
 a_1^2=\min_{0\ne z\in\mathbb Z^m} z^{\mathsf T}G^{-1}z
 \asymp m/N,\qquad a_1^2>1/D_0,\qquad
 (\det G)^{1/m}\asymp N. \tag{3}
$$

然而 $m\le\ell(G)\le4225m$。正文给出具体的换表示办法。

**二次高度版本。** 仍令 $m=3h$，还可以同时得到 (2)、(3)、相同的行条目界、本原性、互异性和长度界，改取

$$
 H(G)\le m^2,\qquad N\asymp m^2/(\ln m)^2. \tag{4}
$$

第一版给出投影计数的单对数量级障碍。第二版在严格二次高度下仍有很大的原行数与最少行数之比，但原行数已是 $o(m^2)$。本文不主张二次高度下也保有第一版的原行数。全文 $\ln$ 表示自然对数，未标参数的常数均为绝对常数。

## 2. 稀疏同余条件下的立方体顶点

以下向量作行向量，测试方向作列向量。取 $h$ 充分大，由伯特兰定理取 $h\le p\le 2h$ 的奇素数。置

$$
 c_0=2^{-20},\qquad r=\left\lfloor\frac{h}{16\ln p}\right\rfloor,\qquad
 n=h-r,\qquad w=\lceil4096(\ln h)^2\rceil .
$$

构造 $n\times r$ 随机矩阵 $P$。每列在 $\mathbb F_p^n$ 中独立地取 $w$ 项之和，每项为均匀随机坐标的单位向量乘独立均匀的域元素，坐标抽取允许重复。合并后每项取绝对值最小的整数代表。每列至多 $w$ 个非零元，各元绝对值至多 $p/2$。定义

$$
 \Lambda=\{(x,y)\in\mathbb Z^n\times\mathbb Z^r\mid y\equiv xP\pmod p\},
 \qquad B=\begin{pmatrix} I_n&P\\0&pI_r\end{pmatrix},
 \qquad \mathcal V=\Lambda\cap\{-1,1\}^h .
$$

$B$ 的行是 $\Lambda$ 的整基。我们将同时实现

$$
 \lambda_1(\Lambda)^2\ge c_0 h,\qquad
 |\mathcal V|\ge 2^{h-1}e^{-h/16}, \tag{5}
$$

以及对 $\mathcal V$ 中均匀的 $v$ 和每个实单位列向量 $\theta$ 实现

$$
 3/4\le\mathbb E|v\theta|^2\le2,\qquad
 \mathbb E|v\theta|^4\le4. \tag{6}
$$

### 2.1 排除短向量

非零向量 $(x,y)$ 若平方长小于 $c_0h$ 且属于 $\Lambda$，则 $x\ne0$，因为 $p>\sqrt h$。设 $x$ 的支撑大小为 $k$，支撑上的坐标模 $p$ 均非零。令 $z=kw/n$。每个同余条件抽取的坐标都错过此支撑的概率至多 $e^{-z}$。一旦击中，输出模 $p$ 均匀，而允许的 $y$ 单个坐标的绝对值小于 $\sqrt h$。故每列存在相应短代表的概率至多

$$
 q_z=e^{-z}+(1-e^{-z})\,3/\sqrt h
 \le\exp\big(-\min(z,\ln h)/8\big).
$$

最后一步对充分大的 $h$ 成立。$0\le z\le1$ 时用 $1-e^{-z}\ge z/2$。$1\le z\le(\ln h)/4$ 时用 $q_z\le2e^{-z}\le e^{-z/4}$。更大时用 $q_z\le2h^{-1/4}\le h^{-1/8}$。

由 $r\ge h/(64\ln h)$ 和各列独立性，在 $z\le\ln h$ 时，给定 $x$ 的成功概率至多 $e^{-rz/8}\le h^{-8k}$。给定 $k$ 的 $x$ 至多 $h^{2k}$ 个，故总概率为 $o(1)$。在 $z>\ln h$ 时，成功概率至多 $e^{-h/512}$。所有候选 $x$ 的个数至多

$$
 e^{16c_0h}\left(\sum_{a\in\mathbb Z}e^{-16a^2}\right)^n
 \le\exp\big((16c_0+3e^{-16})h\big)\le e^{h/4096},
$$

其中正下标尾和用等比级数控制。两处概率都已计入某个可用的 $y$ 存在这一条件。故第一条失败的概率趋零。

### 2.2 矩估计

对任一固定符号行 $v$，每列输出模 $p$ 均匀，故 $\Pr(v\in\Lambda)=\rho=p^{-r}\ge e^{-h/16}$。对两个符号行，先设其前 $n$ 位不同的比例在 $[1/4,3/4]$ 中。每列抽取同时见到相同位和相异位的概率至少 $1-2(3/4)^w$。此时两个输出独立均匀，因为 $p$ 为奇数且两个方向 $(1,1),(1,-1)$ 线性无关。否则两个输出同时满足要求的概率至多 $1/p$。故对这样的两行 $v,v'$，

$$
 \left|\frac{\Pr(v,v'\in\Lambda)}{\rho^2}-1\right|
 \le (1+2p(3/4)^w)^r-1.
$$

独立均匀符号行对中不满足比例要求的占比至多 $2e^{-n/8}$。实际上把前缀逐位乘积求和，所得独立符号和在参数 $1/2$ 的指数矩为 $(\cosh(1/2))^n\le e^{n/8}$，对阈值 $n/2$ 用双侧指数界即可。对例外行对上面的相对误差至多 $1/\rho$。

因此对任意固定的 $|f|\le1$，随机变量

$$
 T_f=\frac{1}{2^h\rho}\sum_{v\in\{-1,1\}^h} f(v)\mathbf 1_{v\in\Lambda}
$$

的期望为整个立方体上的均值，方差至多

$$
 (1+2p(3/4)^w)^r-1+2e^{-n/8+h/16}=o(h^{-a})
$$

对每个固定 $a>0$ 成立。取 $f=1$ 和所有至多四个坐标的乘积，允许重复。由切比雪夫不等式与 $O(h^4)$ 项并合，所有误差同时至多 $h^{-7}$ 的概率趋一。这可与第 2.1 节同时成立，以下固定这样一个 $P$。取 $f=1$ 得 (5) 第二条。再除以 $T_1$，上述每个坐标矩与立方体上的坐标矩相差至多 $h^{-6}$。二阶、四阶展开中的误差至多 $h^{-6}\|\theta\|_1^j$，$j=2,4$，而 $\|\theta\|_1\le\sqrt h$。独立符号的对应二阶矩为 1，四阶矩为 $3-2\sum_i\theta_i^4\le3$，故 (6) 成立。

## 3. 线性个样本同时控制所有方向

令 $M=\lceil64\sqrt h\rceil^2$，于是 $4096h\le M\le4225h$。可以在 $\mathcal V$ 中选出模正负互异的 $u_1,\ldots,u_M$，使

$$
 \frac M{2048}I_h\preceq S_M=\sum_{\nu=1}^M u_\nu^{\mathsf T}u_\nu
 \preceq8192M I_h,\qquad
 \#\{\nu\mid |u_\nu\theta|\ge1/4\}\ge M/128 \tag{7}
$$

对每个实单位列向量 $\theta$ 都成立。为只用线性个样本，下面在每次抽样时限制最大特征值，随后只需固定精度的球面网。

### 3.1 逐次选点

设已取 $l$ 行，记其 Gram 为 $S_l$。初始 $S_0=0$。令 $b_l=4096(h+l)$，保持

$$
 S_l\prec b_l I,\qquad \operatorname{tr}(b_l I-S_l)^{-1}\le1/4096 .
$$

这在 $l=0$ 成立。取 $W=(b_{l+1}I-S_l)^{-1}$ 及

$$
 d=\operatorname{tr}(b_l I-S_l)^{-1}-\operatorname{tr}W
 \ge4096\operatorname{tr}W^2>0 .
$$

不等式逐特征值验证。由 (6)，若 $v$ 在整个 $\mathcal V$ 上均匀，则

$$
 \mathbb E\big(vWv^{\mathsf T}+d^{-1}vW^2v^{\mathsf T}\big)
 \le2\operatorname{tr}W+2d^{-1}\operatorname{tr}W^2\le1/1024 .
$$

只接收括号内至多 1 且不与已选行相等或相反的 $v$。排除的比例至多 $1/1024+2M/|\mathcal V|\le1/512$。对接收的 $v$ 有 $vWv^{\mathsf T}<1$，因为 $vW^2v^{\mathsf T}>0$。于是 $W^{-1}-v^{\mathsf T}v$ 正定，逆矩阵的迹为

$$
 \operatorname{tr}W+
 \frac{vW^2v^{\mathsf T}}{1-vWv^{\mathsf T}}\le\operatorname{tr}W+d .
$$

此式可由把 $W+Wv^{\mathsf T}vW/(1-vWv^{\mathsf T})$ 乘回原矩阵验证。故保持两条不等式。每次从可接收的顶点中均匀选取，最终必有 $S_M\preceq8192M I$。

### 3.2 固定精度球面网

对固定单位方向 $\theta$，由 (6) 与柯西不等式，

$$
 3/4\le\mathbb E|v\theta|^2\le
 1/4+2\sqrt{\Pr(|v\theta|\ge1/2)}.
$$

故原概率至少 $1/16$。在第 3.1 节每步给定过去后，条件概率仍至少 $1/32$。写 $J$ 为达到此阈值的次数，逐步取条件期望给出

$$
 \mathbb E 2^{-J}\le(1-1/64)^M,\qquad
 \Pr(J<M/64)\le e^{-(1-\ln 2)M/64}.
$$

半径 $\eta=2^{-13}$ 的单位球面网可取至多 $(1+2/\eta)^h=16385^h$ 个点。在极大 $\eta$ 分离集各点放置半径 $\eta/2$ 的球并比较体积即可。由于 $4096(1-\ln2)/64>\ln16385$，存在样本使每个网点至少命中 $M/64$ 次。

对任一单位 $\theta$ 取距它至多 $\eta$ 的网点 $\theta_0$，满足 $|u_\nu(\theta-\theta_0)|>1/4$ 的行至多

$$
 16(\theta-\theta_0)^{\mathsf T}S_M(\theta-\theta_0)
 \le16\cdot8192M\eta^2=M/512.
$$

于是至少 $M/128$ 个样本在 $\theta$ 上达到 $1/4$。平方求和得 (7) 的下界。这一步只用条件概率，选点之间无须独立。

## 4. 由三份相同样本构造 Gram

将样本下标改为 $\mathbb Z/M\mathbb Z$。先取任意一个三元组集合 $\mathcal T\subseteq(\mathbb Z/M\mathbb Z)^3$，要求每个下标在每个位置恰好出现 $d$ 次，且 $d$ 为正平方数。第 5 节给出两种具体选法。对每个 $(i,j,k)\in\mathcal T$ 用下列四行构成矩阵 $X$ 的一部分，

$$
 (u_i,\sigma u_j,\tau u_k),\qquad \sigma,\tau\in\{-1,1\}.
$$

定义 $N=4Md$、$\mathcal B=\operatorname{diag}(B,B,B)$ 以及 $A=X\mathcal B^{-1}$。这里真正使用的整数模同构是

$$
 \Lambda\longrightarrow\mathbb Z^h,\qquad
 (x,y)\longmapsto(x,y)B^{-1}=(x,(y-xP)/p).
$$

逆映射为右乘 $B$。它在 $\Lambda$ 上是整坐标的换取，不能将 $B$ 当作 $\mathbb Z^h$ 上的整幺模矩阵。因顶点属于 $\Lambda$，$A$ 确为整数矩阵，每个条目绝对值至多 $\max(1,1/p+w/2)$。首块前 $n$ 位为符号，故各行本原。由首块样本互不相反，后两块样本模正负互异且 $\mathcal T$ 没有重复三元组，$X$ 的行模正负互异，故 $A$ 也如此。

### 4.1 短表示

四种符号求和后所有交叉块消去，有

$$
 X^{\mathsf T}X=4d\operatorname{diag}(S_M,S_M,S_M),\qquad
 \frac N{2048}I_m\preceq X^{\mathsf T}X\preceq8192N I_m. \tag{8}
$$

令 $U$ 的各行为样本 $u_i$。取

$$
 Y=2\sqrt d\,\operatorname{diag}(U,U,U)\mathcal B^{-1}.
$$

它的行均为整行，且 $Y^{\mathsf T}Y=A^{\mathsf T}A=G$。由秩和 $M$ 的选择，

$$
 m\le\ell(G)\le3M\le4225m. \tag{9}
$$

明确地，$Y$ 的条目至多 $2\sqrt d\,\max(1,1/p+w/2)$，总列平方长仍由同一个 $G$ 给出。我们只要求同 Gram 的整数表示，未要求每个旧行恰出现一次或已指定的旧行留在某个新组中。

### 4.2 对任意非零映射的原行数

给定非零列向量 $\theta=(\theta_1,\theta_2,\theta_3)$，至少一个块非零。由 (7) 归一化此块，至少 $M/128$ 个下标在该方向上非零。至少 $Md/128$ 个三元组在相应位置取到这样的下标。对每个这样的三元组，

$$
 \sum_{\sigma,\tau=\pm1}(u_i\theta_1+\sigma u_j\theta_2+\tau u_k\theta_3)^2
 =4\big((u_i\theta_1)^2+(u_j\theta_2)^2+(u_k\theta_3)^2\big)>0 .
$$

因而 $X\theta$ 至少有 $N/512$ 个非零坐标。$\mathcal B^{-1}$ 可逆，所以 $A\theta$ 对任意非零 $\theta$ 也有同一下界。给 $F$ 的目标空间取一组坐标。因 $F$ 非零，可选 $\xi$ 使 $F^{\mathsf T}\xi\ne0$。取 $\theta=R^{-1}F^{\mathsf T}\xi$，则 $(A\theta)_i=\xi^{\mathsf T}Fv_i$，便得 (2)。同理任何整幺模列换基后此结论仍成立。

### 4.3 对偶、行列式与高度

由 $G=\mathcal B^{-\mathsf T}(X^{\mathsf T}X)\mathcal B^{-1}$ 及 (5)、(8)，任意非零整数列 $z$ 满足

$$
 z^{\mathsf T}G^{-1}z\ge\frac{\|\mathcal B^{\mathsf T}z\|^2}{8192N}
 \ge\frac{c_0h}{8192N}=\frac{c_0m}{24576N}.
$$

反向可取 $z=b_i^{\mathsf T}$，此时 $\mathcal B^{\mathsf T}z$ 恰为一个符号行的转置，故

$$
 \frac m{8192N}\ \le\ \|v_i\|^2\ \le\ \frac{2048m}N.
$$

$\det\mathcal B=p^{3r}$，且 $p^r\le e^{h/16}$，所以

$$
 \frac N{2048e^{1/8}}\le(\det G)^{1/m}\le8192N. \tag{10}
$$

最后 $B^{-1}$ 的前 $n$ 列平方长为 1，其余各列平方长至多 $w/4+1/p^2$。由 (8) 得

$$
 H(G)\le8192N(1+w/4). \tag{11}
$$

这里用的是列的平方长。若直接对 $A$ 的条目界平方再乘 $N$，会多损失两个对数因子。

## 5. 两种高度和投影费用

第一版取

$$
 q=\left\lfloor\sqrt{\frac{c_0m^2\ln m}{4M^2}}\right\rfloor^2,\qquad
 \mathcal T=\{(i,j,i+j+s)\mid i,j\in\mathbb Z/M\mathbb Z,\ 0\le s<q\}.
$$

这里及以下 $s$ 均取整数。对充分大的 $m$，有 $1\le q\le M$，故三元组互异。任意位置固定下标，都有 $Mq$ 个三元组，即 $d=Mq$ 为正平方数。于是 $N=4M^2q\sim c_0m^2\ln m$，且 $N\le c_0m^2\ln m$。由 (11) 得 (1)。

第二版取

$$
 d=\left\lfloor\sqrt{\frac{m^2}{4M\cdot8192(1+w/4)}}\right\rfloor^2,\qquad
 \mathcal T=\{(i,i+s,i+2s)\mid i\in\mathbb Z/M\mathbb Z,\ 0\le s<d\}.
$$

对充分大的 $m$，有 $1\le d\le M$，前两位置已确定 $i,s$。每个固定 $s$ 对应的三份下标都是 $i$ 的平移，各自遍历全部下标，故每个位置恰有重数 $d$。得 $N=4Md\asymp m^2/(\ln m)^2$，由 (11) 得 (4)。

两版均有 $N\le c_0m^2\ln m$，故第 4.3 节给出的

$$
 a_1^2\ge\frac{1}{24576m\ln m}>\frac{1}{D_0}
$$

与其余估计一起证明 (3)。两版的短表示条目界也可分别写成 $O(\sqrt m(\ln m)^{5/2})$ 和 $O(\sqrt m\ln m)$。如果只关心原行给出的输入，则两版原行均只有 $O((\ln m)^2)$ 的条目高度。

## 6. 结论的边界

[单对数稿 B+](gram-adaptive-upper.md)在某个秩为 $q$ 的投影空间中，若投影对偶格的最短平方长大于 $1/D_0$，便由 $\sum_i\|\Pi v_i\|^2=q$ 得到原样保留行数至多 $qD_0$。第一版在第一步已经达到该阈值，且 $N\asymp mD_0$。即使换基或推迟到任意另一个满足阈值的非零投影空间，(2) 仍迫使 $qD_0\ge N/512$，从而 $q\gg m$。这堵住了仅靠改选投影空间并保留全部非零投影原行来获得一般二次界的办法。

[高度熵稿式 (2)](gram-height-entropy.md)的满秩项满足

$$
 \Delta_m(G)=\log_2^+\!\frac{\det G}{m^m}
 =m\big(\log_2(N/m)+O(1)\big).
$$

等号使用满秩方阵的整数行列式绝对值至少 1，单位阵可取到 1。两版均有 $\Delta_m(G)=\Theta(m\log_2 m)$，所以该稿式 (3) 中对所有秩取最大值的上界含有 $\Theta(m^2\log_2 m)$ 的满秩项。若要求验证另一个方向的量级，可由 $\lambda_{\max}(G)\le mH(G)$ 及任意整满行秩 $C$ 满足 $\det(CC^{\mathsf T})\ge1$ 得 $\Delta_q(G)\le q\log_2^+(mH(G)/q)$。这些估计只针对该上界的数值，不能断言每次实际递推都要支付满秩项。

另外，任何 $H(G)\le m^2$ 的输入都有 $(\det G)^{1/m}\le m^2$，故若同时要求 (10)，就不能把第一版的 $N\asymp m^2\ln m$ 原封不动搬到严格二次高度。即使放弃 (10)，只要保留 (2)，对每个标准列 $e_j$ 取非零线性泛函 $F=e_j^{\mathsf T}R^{\mathsf T}$ 就有 $Fv_i=A_{ij}$。因此每列至少有 $N/512$ 个非零整数，$N/512\le G_{jj}\le m^2$，同样排除了第一版的行数。

第二版的行数与这个必要上界相差两个对数因子。本文没有排除把非零投影原行另行重组、先改写表示、重新配对或使用其他长度归约。式 (9) 说明此族的真实长度只有线性量级，不给一般整数 Gram 长度带来超线性下界。
