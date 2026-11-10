# Mathematical justification of the certificates

This note is in Chinese. It states the mathematical obligations used by the checker; it is not a substitute for the paper’s LP matching theorem. Code uses `L` for the paper’s lambda.

## 单阈值：目标与分段

当前论文与 J 检查器均取精确常数

$$\Gamma=0.72228181114,\quad d=1/\Gamma-1,\quad s=-\log c,$$

并由

$$d(e^y-1)=(s-y)e^{-s},\qquad 0<y<s$$

确定唯一根。唯一性来自左侧递增、右侧递减以及两端异号。共同目标为

$$\mathcal J(e^{-s})=
\int_0^s\frac{dw}{1+w+de^w}-1+
\frac1s\log\frac{(1+s)e^{y(s)}-1-y(s)}s<0.$$

源码 `consts` 从精确 Gamma 重算 d 的上下界，不把 JSON 的 d 近似值直接当真值。各根盒需验证残差符号，积分需加余项；七段端点必须无缝覆盖整个正半轴。实际七段为 (0,.01]、[.01,.43056]、[.43056,.43057]、[.43057,.7]、[.7,4]、[4,12]、[12,无穷)。左紧区间使用解析范数与导数尾界，具体义务见下表。

| 区间 | 有限检查及其作用 |
|---|---|
| (0,.01] | 稳定变量 y/s、log(1+x)<=x 给严格负界 |
| [.01,.43056] | 解析收缩与Cauchy尾界证明 J'''≥0、J''≤-mu；右端值和斜率给全段负界 |
| [.43056,.43057] | 根盒、Simpson余项、三阶导数及严格正mu给强凹性上界 |
| [.43057,.7] | J''<0与相接端点的负斜率保证递减 |
| [.7,4] | 每格J'<0与已负的起点保证递减 |
| [4,12] | 整格函数值上界 |
| [12,∞) | 单调积分及解析尾界 |

左段在加权绝对系数范数的解析函数空间使用 u=y/s 的固定点映射
$$\Phi(u)=\frac1{1+d e^s E_1(su)},\qquad E_1(x)=(e^x-1)/x.$$
程序验证Neumann逆的分母为正、收缩常数K<1，以及精确多项式p的残差delta满足
$$\|p\|+\frac{\delta}{1-K}\le U.$$
因此以p为中心、半径delta/(1-K)的球在范数球U内且映回自身，得到真实解析解及范数界。辅助半径R的加权绝对系数和控制残差高阶项；J的解析范数再经Cauchy估计控制二、三阶导数尾项。加上精确重算的有限多项式，便得到上述导数符号。这里每个范数上界、收缩不等式和尾项几何比值都由检查器验证，不以数值解的形状代替。

强凹性修正形如 J(B)+max(-J'(B),0)^2/(2mu)，必须验证mu>0、端点确为B。Simpson的F4界由程序重算，并检查适用区间包含全部积分域。三阶界与积分余项均非负。完整检查最后核对七段无缝覆盖，不能用孤立的导数负号推出函数值负号。

## 双阈值：坐标转换消除符号歧义

代码的 `L` 是当前附录的 **lambda**，不是正文 bounded-sparse 假设中的 L。代码的 s 是高值到低值的归一化秩，不是上一节的 -log c：

$$\lambda=L_{\rm code},\qquad q=e^{-\lambda s},\quad0\le s\le1,
\qquad f(s)=v(e^{-\lambda s})/a.$$

先取 a>0 并缩放为1。a=0 通过同时给特殊值加eta、普通值加2eta后令eta趋零处理，期望收益与先知改变至多2eta。转换后 f>=1 非增，强度变成 lambda dt ds，先知为

$$P=e^{-\lambda}+\lambda\int_0^1e^{-\lambda s}f(s)ds.$$

这与当前 `ca+integral v(q)dq` 在 a=1 时完全相同；dynamic program 的两积分也由 dq/q 转为 lambda ds。因此检查器的最坏最优比值与论文 G(lambda) 定义一致。

代码用剩余时间 tau=1-t，`t0,t1` 实际保存剩余时间阈值：

$$T_i(q)=1-t_i(-\log q/\lambda),\qquad
\widetilde T_*=1-\tau_*.$$

`t0>=t1` 因而对应 `T0<=T1`：特殊物品被拒绝后更早开启。特殊物品在 tau<=tau_* 接受。曲线在切换点使用严格或非严格比较仅影响零概率到达时刻。

## 为什么同一流仍覆盖全部价值层

固定策略与到达过程，令 b 是选择任何物品的概率，r(s) 是插入一个独立均匀到达的秩 s 候选被接受的概率。特殊接受概率记 S。则

$$b=S+\lambda\int_0^1r(s)ds,\qquad
\operatorname{ALG}(f)=S+\lambda\int_0^1r(s)f(s)ds.$$

对每个 y>=0，集合 {s:f(s)>1+y} 是前缀 [0,z(y)]（端点不影响积分）。按价值层积分得到

$$\operatorname{ALG}(f)=b+\lambda\int_0^\infty\int_0^{z(y)}r(s)ds\,dy,$$
$$P(f)=1+\int_0^\infty(1-e^{-\lambda z(y)})dy.$$

所以同一固定策略对所有 f 保证 ratio>=g，当且仅当

$$b\ge g,\qquad
\int_0^z[r(s)-ge^{-\lambda s}]ds\ge0\quad(0<z\le1).$$

充分性由上述非负积分；必要性取 f=1 以及 f=1+H 1_[0,z]，再令 H->infinity。Tonelli 与截断保证无界可积 f 同样成立。注意检查器没有逐层换策略。

这正是当前附录累计价值层证书在另一坐标中的表达。程序中的 prefix/J 不是单阈值的函数 J，公开文稿应避免复用该字母造成歧义。

## 有限曲线如何认证连续前缀

下界的两个状态概率为 p0(tau) 与 tau p1(tau)。`continuous_kernel` 向外包围状态方程及接受系数积分；状态方程、分段条件和有限余项证明统一见后文“状态积分的有限余项”。以下说明如何从这些包围认证整个秩区间。

在秩格 [u,v]，写 h=v-u，phi=r-g exp(-lambda s)。曲线斜率 d0,d1 给出 phi''<=M 的解析上界。若严格端点下界为 A<=phi(u)、B<=phi(v)，以及前缀累计下界 J_u，则

$$J(u+x)\ge J_u+Ax+\frac{B-A}{2h}x^2-\frac{Mh}{4}x^2+\frac M6x^3.$$

理由：phi(u+x)-Mx²/2 为凹函数，不低于端点连线，再积分。将该三次式写为 Bernstein 形式，只需四个系数比较就能保证整个格 J(z)>=eta z。首格 z=0 系数精确为零，不做除零。这是连续区间证明，不是仅检查采样点。

## 全参数覆盖

这里的参数导数始终冻结曲线。令 $a_i(\tau)=|\{s:\tau<t_i(s)\}|$，
$$A_1(\tau)=\int_\tau^1a_1(u)du,\qquad
M(\tau,u)=\int_u^1a_1(v)dv+\int_\tau^u a_0(v)dv.$$
积分因子给出
$$p_{1,\lambda}(\tau)=e^{-\lambda A_1(\tau)},\qquad
p_{0,\lambda}(\tau)=\int_\tau^1\beta(u)e^{-\lambda M(\tau,u)}du.$$
其中 $0\le A_1,M\le1-\tau$。r 的正指数积分总质量等于 lambda=0 时插入候选的接受概率，故不超过1。

固定一套曲线后，其 r_lambda 是正测度的指数积分；这给每个前缀平均残差的二阶导数上界1，以及基线残差的二阶导数上界0。

相邻参数 lambda_-、lambda_+ 的曲线距离定义为

$$d=\|t_0^--t_0^+\|_\infty+\|t_1^--t_1^+\|_\infty+|\tau_*^--\tau_*^+|.$$

若两曲线的 sup 距离为 eps0、eps1，特殊阈值距离为 delta，则 Fubini 给 $\int|a_i^A-a_i^B|\le\mathrm{eps}_i$，从而 $|M_A-M_B|\le\mathrm{eps}_0+\mathrm{eps}_1$；beta 的积分差至多delta。比较 r 的参数导数还须计入候选接受时间窗的变化，额外贡献至多 eps0+eps1/4，因为 $|\partial_\lambda p_0|\le(1-\tau)^2$、$\tau|\partial_\lambda p_1|\le\tau(1-\tau)\le1/4$。

由积分表达及 x exp(-lambda x) 在非负轴上1-Lipschitz，基线和前缀平均残差的一阶导数差至多2d。令 h=lambda_+-lambda_-，在中间参数用线性权重**开局随机选择整套策略**，残差二阶导数至多1+4d/h。因此，只要两端残差余量满足

$$\min(\eta_-,\eta_+)\ge h^2/8+dh/2,$$

全参数格内的基线与全部前缀条件就成立。程序以精确有理数重算曲线距离和全部204个区间；不能用历史节点松弛量替代重算。

混合策略证明的是 G(lambda)>=g；当前论文 LP 理论再保证同一个极限常数能由连续双阈值逼近。这里不宣称两条曲线的混合仍然等于单套确定双阈值。

## 外围参数：程序外的理论前提

小参数 0<=lambda<=1/10：取两条 t_i=1，tau_*=11/15-lambda/3。直接积分及 exp(-x)>=1-x 给 b>=1457/2000、r(s)>=43427/60000。二者均严格高于当前目标。

大参数 lambda>=7/2：引用 IID stopping 的保守保证 alpha=37/50。设有限模型中特殊值 a，截去普通值<=a，M 为剩下普通最大值期望，c=e^-lambda。则 P=M+ac。选择忽略特殊物品的 IID 算法或只等特殊物品，最优在线收益至少 max(a,alpha M)，故

$$\operatorname{ONL}/P\ge\frac{\alpha}{1+\alpha c}.$$

对每个有界辅助输入，用当前论文的固定参数有限模型逼近，再取极限；一般可积输入由截断处理，得到同一 G(lambda) 下界。这不依赖欲认证的0.722635小数，因此没有用数值结论证明自身的循环。

利用 exp(7/2)>32，得到外围有理界1184/1637。**Python 只比较这些常数；它没有证明外部 IID 定理和有限到辅助模型的桥接。**

外部文献：Correa, Foncea, Hoeksma, Oosterwijk, Vredeveld, *Posted Price Mechanisms and Optimal Threshold Strategies for Random Arrivals*, Mathematics of Operations Research 46(4),1452–1478,2021，[作者公开稿](https://www.dii.uchile.cl/~jcorrea/papers/Journals/2021CFHOV.pdf)。Theorem 2（期刊页1456，证明见1464–1465）：非负 IID 变量、每个有限 n，最优停止至少达到1/beta_*，beta_*由式(2)定义。证明还明确处理分布原子，不仅限于连续分布。

为不把近似小数0.745作为严谨比较的唯一依据，`two/verify_lower.py` 的 `iid_bound` 验证根定义在 beta=50/37 时的积分严格小于1。变量替换后该积分为

$$\int_0^\infty\frac{ds}{1+s+(13/37)e^s}.$$

用步长1/100的左矩形界覆盖[0,12]，尾部由 exp(-12)/(13/37) 控制。积分关于beta严格递减，检查通过即给 beta_*<50/37，从而1/beta_*>37/50。该程序仍不证明文献定理本身，只核实所用保守常数的后果。

## 上界确实控制最优在线收益

固定有界输入 f 和日程，记执行该策略的继续收益 v,w；最优 dynamic program 的收益记 V,W。定义非负逐时决策损失 d0,d1。比较两组方程，使用正部关于继续收益非增及 max(1,x) 为1-Lipschitz，得到

$$V(\tau)-v(\tau)\le\int_0^\tau d_0(u)du,$$
$$W(1)\le w(1)+\int_0^1[(1-\tau)d_0(\tau)+d_1(\tau)]d\tau.$$

检查器对右侧和先知 P 做严格包围，最后用分子上界除以正的分母下界。不要求日程的切换点恰为最优根。其 `upper_interval` 包围的是这个**修正上界表达式**，不是 Gopt 的双侧包围；绝不能把其中的 lower 字段当成全局下界。

证人只有513个有限价值块。其原模型逼近可直接取第j档概率

$$e^{-\lambda s_{j-1}/n}-e^{-\lambda s_j/n},$$

零值概率 exp(-lambda/n)，特殊值1。无需引入“逃逸质量”才能解释这份上界证人。


## Arithmetic and integration bounds

## 算术层

### 双阈值整数区间

`two/dyadic.py` 将区间端点存为整数除以 $2^{120}$。加减精确；乘除对四个端点组合取极值，再分别向下和向上取整；除数含零时拒绝。输出的小数也使用有方向的有理舍入。

对 $0\le x,y\le1$，程序计算至 32 次的级数，剩余绝对值用 $2/33!$ 包围。三个函数的数学定义为

$$E(x)=e^{-x},\qquad
\phi(r,h)=\int_0^he^{-ru}du,$$
$$\psi(r_0,r_1,h)=\int_0^h e^{-r_1(h-u)}\phi(r_0,u)du.$$

对应系数分别为 $(-x)^k/k!$、$(-x)^k/(k+1)!$ 及

$$\frac{(-1)^k}{(k+2)!}\sum_{j=0}^k x^j y^{k-j}.$$

第三个分子绝对值至多 $k+1$。三种尾和均由阶乘级数的几何上界控制，故共同的 $2/33!$ 是保守界。乘回 $h$ 或 $h^2$ 后才得到相应积分误差。零速率和相等速率直接用级数，避免不稳定的除差。

一般 $e^{-x}$ 通过正整数分段后连乘获得；每一步仍是区间运算。这里没有以普通浮点 `exp` 的近似结果代替包含性证明。

### 单阈值 Decimal 区间

`single/checker/interval_decimal.py` 的四则运算分别向下、向上舍入。指数先缩小自变量，再用正项 Taylor 和显式尾界；对数使用区间化的 atanh 级数和范围缩减。负号使用精确符号翻转，不能依赖默认 Decimal 精度。额外 padding 只扩大区间，不替代余项证明。

检查器的有理级数系数用 `Fraction` 精确重算。三项加速的恒等推导见 [series.md](series.md)。统计测试能发现实现错误，但不能证明所有输入的包含性；人工仍需核对每条舍入方向和公式。

## 状态积分的有限余项

固定曲线后，概率状态满足

$$p_1'=\lambda_1p_1,\quad p_0'=\lambda_0p_0-\beta p_1,
\qquad p_1(1)=1,\quad p_0(1)=0.$$

其中 beta 是特殊物品拒绝指示，lambda_i 是当前可接受秩的强度。

`continuous_kernel.py` 在全部开启时刻和特殊切换时刻处分段，因此每段 hazard 仿射，beta 常数。将反向步长归一到 $u\in[0,1]$，得到 $p'=(A+uB)p$。

系数绝对值的行和有上界 $m=h(1+\max\lambda_i)\le1/2$，初始状态的无穷范数不超过 1。第 j 阶 Picard 项至多 $m^j/j!$；至 K 阶的各项次数不超过 2K。因此 Taylor 递推截到 2K 次时，所有被丢弃系数的绝对和不超过

$$\sum_{j>K}\frac{m^j}{j!}\le\frac{2m^{K+1}}{(K+1)!}.$$

状态积分误差再乘 $h$；带权积分的权重 tau 位于 [0,1]，同一界仍适用。只有在这一包围之后，才与理论概率范围 $0\le p_0\le1-\tau$、$0\le p_1\le1$ 相交。概率范围来自积分因子公式，并非根据数值观察猜测。

## 固定输入上界的充分条件

对某时间段 [a,b]，固定接受集合与特殊决策，控制收益满足

$$v'=A_0-\ell_0v,\qquad
w'=1-\beta+\beta v+\tau A_1-\ell_1w.$$

程序用上述 phi、psi 精确公式的区间包围推进。为以端点包围决策损失，还验证 v 和 $q=w/\tau$ 在每段非减。后者不是任意控制都满足的自动性质。

令 $c=1-\beta+\beta v$，则

$$\tau q'=c+\tau A_1-(1+\tau\ell_1)q.$$

先取上界 $U=\max\{q(a),\max(1,v(b))+bA_1\}$。在 q=U 的边界，右侧非正，故 q 不会超过 U。程序验证 $v'\ge0$、$A_1-\ell_1U\ge0$ 和 $q'(a)\ge0$。微分得

$$\tau q''=c'+A_1-\ell_1q-(2+\tau\ell_1)q'.$$

前三项非负，所以 q' 不会由非负穿到负值。首段 a=0 时，特殊物品被接受，$q(0+)=1$、$q'(0+)=(A_1-\ell_1)/2$，由局部展开处理；代码要求特殊剩余时间阈值严格大于零。

单调性允许用段端点对误接收、误拒绝的正部损失作保守包围。再由 dynamic program 与控制方程之差得到

$$W(1)\le w(1)+\int_0^1[(1-\tau)d_0(\tau)+d_1(\tau)]d\tau.$$

这解释了为什么当前证书不要求切换时刻是最优方程的精确根。某个充分条件失败时，仅表示该证书未建立上界；不能改用候选策略收益继续声称成功。
