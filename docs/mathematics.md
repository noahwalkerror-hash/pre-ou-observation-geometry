# 模型、约定与数值方法

## 1. 固定单浴与常角旋转

给定

```math
L=\frac12(\dot X^2+\dot Y^2)-\frac12X^2-Y\dot X-U_{\rm th}(S),\quad
\mathcal R=\frac12\dot Y^2,
```

以及单一随机力 $\mathbf f=(0,\sigma\xi)^T$。机械方程为

```math
\ddot X+X-\dot Y=0,\qquad \ddot Y+\dot Y+\dot X=\sigma\xi.
```

原始 L 单独给出保守机械项；耗散由固定单浴的 Rayleigh 项补充。这里不指定熵方程和 $U_{\rm th}(S)$，只计算题设机械块的响应。

记 $c=\cos\theta,s=\sin\theta$，

```math
\binom QH=R_\theta\binom XY,\quad
R_\theta=\begin{pmatrix}c&s\\-s&c\end{pmatrix},\quad
X=cQ-sH,\quad Y=sQ+cH.
```

θ 是固定坐标参数。若 θ=θ(t)，会出现额外的时间导数项，本应用不表示那种动力学。

旋转后的完整 L 为

```math
L_\theta=\frac12(\dot Q^2+\dot H^2)-\frac12(cQ-sH)^2
-(sQ+cH)(c\dot Q-s\dot H)-U_{\rm th}(S).
```

展开相互作用项：

```math
-scQ\dot Q+s^2Q\dot H-c^2H\dot Q+scH\dot H.
```

选取对称的陀螺项代表元

```math
L_{\rm sym}=\frac12(\dot Q^2+\dot H^2)-\frac12(cQ-sH)^2
+\frac12(Q\dot H-H\dot Q)-U_{\rm th}(S),
```

则

```math
L_\theta=L_{\rm sym}+\frac{dF_\theta}{dt},\qquad
F_\theta=\frac{sc}{2}(H^2-Q^2)+\frac{s^2-c^2}{2}QH.
```

固定 θ 时两者有相同 Euler–Lagrange 方程。另一常用代表元将陀螺项写作 $-H\dot Q$；此时边界函数应改为 $s^2QH+sc(H^2-Q^2)/2$。不能混用两个不同代表元的边界函数。

原来的耗散与噪声也一起旋转：

```math
\mathcal R_\theta=\frac12(s\dot Q+c\dot H)^2,\qquad
\mathbf f_\theta=\sigma\binom sc\xi.
```

摩擦矩阵和噪声协方差（除去 σ²）分别为

```math
C_\theta=\begin{pmatrix}s^2&sc\\sc&c^2\end{pmatrix},\qquad
\langle\mathbf f_\theta(t)\mathbf f_\theta(t')^T\rangle
=\sigma^2 C_\theta\delta(t-t').
```

$C_\theta$ 秩一。两个分量共享同一个标量源，含交叉相关，不是两个独立热浴。

## 2. 算符、隐藏极点与完整特征谱

令 z 是 Laplace 变量，默认单边变换、零初始数据。旋转是相似变换：

```math
D_\theta=R_\theta D R_\theta^T=
\begin{pmatrix}
z^2+s^2z+c^2&(sc-1)z-sc\\
(sc+1)z-sc&z^2+c^2z+s^2
\end{pmatrix}.
```

写 $h(z)=D_{HH}=z^2+\gamma z+\kappa$，其中 $\gamma=c^2,\kappa=s^2$。

```math
\alpha=\gamma/2,\qquad \Delta=\gamma^2-4\kappa=c^4-4s^2,
\qquad p_\pm=-\alpha\pm\frac12\sqrt\Delta.
```

当 $0<\theta<90^\circ$，阻尼比为 $\zeta=\gamma/(2\sqrt\kappa)$；分类完全由 Δ 决定。0° 时 κ=0，通常的有限频率阻尼比未定义，是带零极点的非振荡边界；90° 时 γ=0，是无阻尼边界。

由 $\Delta=0$，

```math
s^4-6s^2+1=0,\quad s=\sqrt2-1,\quad
\theta_c=24.4698005207022^\circ.
```

24.27° 时 $\Delta\simeq0.0148356576232>0$，隐藏极点约为 −0.35462340 和 −0.47642511，仍属过阻尼。24.47° 也只是四舍五入值，不用于精确临界预设。

完整机械特征行列式不依赖 θ：

```math
\det D_\theta=z(z^3+z^2+2z+1).
```

其根为 0、−0.569840290998053，以及 −0.215079854500973±1.30714127868205i。隐藏块的消元极点随观察角变化，不意味着完整系统出现或失去这些模态；单个投影传递函数还可能有抵消。此处保留零模，不宣称整个坐标过程存在平稳分布。

## 3. 因果 Green's function 与稳定实现

```math
G_\theta=\mathcal L^{-1}[1/h],\quad G(t<0)=0,\quad
G(0)=0,\quad G'(0^+)=1.
```

当 t≥0：

```math
G(t)=\begin{cases}
\dfrac{e^{p_+t}-e^{p_-t}}{p_+-p_-},&\Delta>0,\\
t e^{-\alpha t},&\Delta=0,\\
e^{-\alpha t}\dfrac{\sin(\beta t)}{\beta},\quad\beta=\sqrt{-\Delta}/2,&\Delta<0.
\end{cases}
```

临界时 $\alpha=\sqrt2-1$。端点为 $G_0=1-e^{-t}$、$G_{90}=\sin t$。**90° 的余弦不是 G，而是 G′ 或下节约定的速度记忆核。**

直接相减在临界附近会损失精度；直接计算 $e^{-\alpha t}\sinh(\sqrt\Delta t/2)$ 在长时间可能先溢出。本实现对 Δ>0 取

```math
d=\sqrt\Delta,\quad r_-=-\frac{\gamma+d}{2},\quad
r_+=-\frac\kappa{-r_-},
```
```math
G=e^{r_+t}t\,\operatorname{exprel}(-dt),\qquad
G'=r_+G+e^{r_-t},
```

其中 $\operatorname{exprel}(x)=(e^x-1)/x$ 在零点按连续极限计算。对 Δ<0 使用 NumPy 归一化的 sinc：

```math
G=t e^{-\alpha t}\operatorname{sinc}(\beta t/\pi),\quad
G'=e^{-\alpha t}\cos\beta t-\alpha G.
```

仅将绝对值不超过 $8\epsilon_{\rm float64}$ 的 Δ 视为舍入误差并置零。这个阈值约为 1.78×10⁻¹⁵，不是人为扩大临界角区间。0° 和90° 的三角系数显式取精确端点。函数接受有限标量或数组，负时间返回零，非有限时间和越界角度报错。

## 4. Green's function、坐标记忆核与速度记忆核

Schur 消元的明确对象是

```math
D_{\rm eff}=D_{QQ}-\frac{D_{QH}D_{HQ}}h=\frac{\det D}{h}.
```

记 $u=sc$，反馈项分子为

```math
-D_{QH}D_{HQ}=(1-u^2)z^2+2u^2z-u^2.
```

为了画普通函数而不把 δ 当成有限曲线，作多项式长除：

```math
m=1-u^2,\quad A=2u^2-mc^2,\quad B=-u^2-ms^2,
```
```math
D_{\rm eff}=z^2+s^2z+c^2+m+\frac{Az+B}h.
```

这里 $m$ 是局域接触项；坐标卷积的严格真分式部分为

```math
K_{Q,\rm reg}(t)=A G'(t)+B G(t),\quad t\ge0.
```

该核作用于 Q，不是标准速度摩擦核，也不是 G 本身。例如45°：

```math
K_{Q,\rm reg}(t)=\frac18 e^{-t/4}
\left[\cos\left(\frac{\sqrt7t}{4}\right)-3\sqrt7\sin\left(\frac{\sqrt7t}{4}\right)\right].
```

若要连接 OU 与 cosine 的端点，选定另一明确约定：保留裸刚度 $c^2Q$ 和局域阻尼 $s^2\dot Q$，定义反馈速度记忆核

```math
D_{\rm eff}=z^2+s^2z+c^2+z\widehat\Gamma_{\rm fb}(z),\qquad
\widehat\Gamma_{\rm fb}=-\frac{D_{QH}D_{HQ}}{zh}.
```

其普通因果部分为

```math
\Gamma_{\rm fb}(t)=-c^2+(1+c^4)G'(t)+c^2(1+s^2)G(t).
```

因此 $\Gamma_{{\rm fb},0}=e^{-t}$、$\Gamma_{{\rm fb},90}=\cos t$。内部角度下不可遗漏常数 −c²；这对应额外的零 Laplace 极点。总速度核还含局域项 $s^2\delta(t)$。内角的反馈核无需非负或衰减到零，这与保留裸刚度和采用该分解约定有关，不能据此判断完整系统不稳定。

这些传递函数等式采用零初值。非零 Q(0) 时 $z\widetilde Q=\widetilde{\dot Q}+Q(0)$，将 $z\widehat\Gamma\widetilde Q$ 写成速度卷积需要相应的初始滑移项 $\Gamma(t)Q(0)$。隐藏初值也产生额外的齐次瞬态驱动。这里不把这些项自动当成平稳噪声，也不声称任意初值下 FDR 已成立。

## 5. 同一源的有效噪声

消去 H 后，对同一标量源的过滤器为

```math
\widetilde\eta_\theta=\sigma\left(s-c\frac{D_{QH}}h\right)\widetilde\xi
=\sigma\frac{s z^2+c z+s}h\widetilde\xi.
```

一般高频极限为 s，因此滤波器包含 $s\delta(t)$ 的直接白噪声项。direct 与 filtered 部分相关，不能把它们作为独立源相加。噪声幅度 σ 未在本确定性响应展示中另行拟合。

## 6. 测试的含义

测试把解析实现与独立的二阶状态矩阵指数比较，并检查数值 Laplace 积分，而不只是将同一个公式复制到断言中。符号与数值的边界恒等式支持 Lagrangian/算符的一致性。Streamlit AppTest 运行实际 app 文件并改变控件，检验端点与精确临界预设。它不替代浏览器像素检查；仓库图形是可重现的科学图，不声称来自截图。
