# Exact series recurrences

这些递推用于 `single/checker/check_certificate.py`，系数均用有理数精确计算。

## 等价递推

将原方程乘以 exp(s)：

$$d e^s(e^y-1)=s-y,\qquad y(0)=0.$$

求导并代入原等式，得

$$\bigl(1+d e^s+s-y\bigr)y'=1-s+y.$$

设 y=sum y_k s^k。记 A_0=1+d，A_i=d/i!+1_{i=1}-y_i（i>=1），B_0=1，B_k=y_k-1_{k=1}（k>=1）。则

$$y_{k+1}=\frac{B_k-\sum_{i=1}^k A_i(k-i+1)y_{k-i+1}}{(1+d)(k+1)}.$$

右侧只涉及已有系数，全部计算仍为精确 Fraction；没有增加数值近似或放松原余项。

反向等价也成立。定义 H=d exp(s)(exp(y)-1)-s+y，则上述微分方程给 H'=(1+y')H，且H(0)=0，所以H恒零。形式幂级数也由同一递推唯一确定。

## 另外两个精确级数组合

E1(x)=(exp(x)-1)/x 和 log(1+u) 使用以下形式幂级数恒等式：

- x 的首个非零项为 x_m s^m 时，把 x E1(x)=exp(x)-1 中的 s^m 约去，再作三角系数递推。指数要额外计算 m 阶，输入多项式的缺失高阶系数补零；因为 E1 的前 n 项只依赖 x 的前 n 项，这不改变目标。x 恒零时直接返回1。
- 使用 (1+u)(log(1+u))'=u' 得对数系数 b_k=u_k-(1/k)sum_{j=1}^{k-1}j b_j u_{k-j}，其中u_0=b_0=0。

两者仍是精确有理运算，不改原级数余项。
