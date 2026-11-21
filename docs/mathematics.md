# From the OU reference to the observed-coordinate GLE

## 1. Total Lagrangian in x and y

The reference is the OU benchmark at $\theta=0$, where $q=x$ and $h=y$. All quantities are dimensionless. The masses, $x$ spring constant, gyroscopic coupling strength, $y$ friction coefficient and noise amplitude are each one. This fixes the original model for every angle.

```math
L_0=\tfrac12(\dot x^2+\dot y^2)-\tfrac12x^2-y\dot x-U_{\rm th}(S),\qquad
p=\frac{\partial L_0}{\partial\dot x}=\dot x-y,\qquad
\pi=\frac{\partial L_0}{\partial\dot y}=\dot y.
```

The Rayleigh dissipation function is $\mathcal R_0=\dot y^2/2$. The random force $(0,\xi)^T$ comes from a single white noise with $\langle\xi(t)\xi(t')\rangle=\delta(t-t')$. The benchmark describes the mechanical response with $U_{\rm th}(S)$ left unspecified.

## 2. Observation Lagrangian in q and h

With $c=\cos\theta$ and $s=\sin\theta$, a fixed rotation gives $q=cx+sy$ and $h=-sx+cy$. Its inverse gives $x=cq-sh$ and $y=sq+ch$. Substitution in the original Lagrangian gives

```math
\begin{aligned}
L_\theta&=\tfrac12(\dot q^2+\dot h^2)-\tfrac12(cq-sh)^2
-(sq+ch)(c\dot q-s\dot h)-U_{\rm th}(S),\\
\rho_q&=\partial_{\dot q}L_\theta=\dot q-c(sq+ch)=cp+s\pi,\\
\rho_h&=\partial_{\dot h}L_\theta=\dot h+s(sq+ch)=-sp+c\pi .
\end{aligned}
```

The symmetric form isolates the gyroscopic coupling. The canonical momenta above refer to $L_\theta$ as written.

```math
\begin{aligned}
L_{\rm sym}&=\tfrac12(\dot q^2+\dot h^2)-\tfrac12(cq-sh)^2
+\tfrac12(q\dot h-h\dot q)-U_{\rm th}(S),\\
L_\theta&=L_{\rm sym}+\frac{dF_\theta}{dt},\qquad
F_\theta=-\tfrac12xy=\tfrac{sc}{2}(h^2-q^2)+\tfrac{s^2-c^2}{2}qh .
\end{aligned}
```

For fixed endpoints the two forms give the same equations of motion. The slider compares different fixed angles.

## 3. Equations of motion for q and h

The rotated dissipation and forcing are $\mathcal R_\theta=(s\dot q+c\dot h)^2/2$ and $\mathbf f_\theta=\mathbf b\xi$ with $\mathbf b=(s,c)^T$. The spatial damping and noise covariance matrices are both $\mathbf b\mathbf b^T$ in the chosen units. Each has rank one at every angle.

For $a=q,h$ the forced Euler–Lagrange equation is $d(\partial_{\dot a}L_\theta)/dt-\partial_a L_\theta+\partial_{\dot a}\mathcal R_\theta=f_a$. Its two components are

```math
\begin{aligned}
\ddot q +s^2\dot q+(sc-1)\dot h+c^2q-sc\,h &= s\xi,\\
\ddot h +(sc+1)\dot q+c^2\dot h-sc\,q+s^2h &= c\xi .
\end{aligned}
```

## 4. Laplace operator, memory kernel and GLE

Take a unilateral Laplace transform of each equation. Set both initial positions and velocities to zero. Then $\mathcal L[\dot a]=z\widetilde a$ and $\mathcal L[\ddot a]=z^2\widetilde a$.

```math
D_\theta(z)\binom{\widetilde q}{\widetilde h}=\binom{s}{c}\widetilde\xi,\qquad
D_\theta=R_\theta D_0 R_\theta^T,\quad
R_\theta=\begin{pmatrix}c&s\\-s&c\end{pmatrix},\quad
D_0=\begin{pmatrix}z^2+1&-z\\z&z^2+z\end{pmatrix}.
```

```math
D_\theta(z)=\begin{pmatrix}D_{qq}&D_{qh}\\D_{hq}&D_{hh}\end{pmatrix}
=\begin{pmatrix}z^2+s^2z+c^2&(sc-1)z-sc\\(sc+1)z-sc&z^2+c^2z+s^2\end{pmatrix}.
```

The diagonal difference is $D_{qq}-D_{hh}=(c^2-s^2)(1-z)$. The full determinant is $z(z^3+z^2+2z+1)$ at every angle. Solving the second row for $\widetilde h=(c\widetilde\xi-D_{hq}\widetilde q)/D_{hh}$ and substituting into the first gives $D_{\rm eff}\widetilde q=\widetilde\eta_\theta$, where

```math
D_{\rm eff}=D_{qq}-D_{qh}D_{hh}^{-1}D_{hq}=\frac{\det D_\theta}{D_{hh}},\qquad
\widetilde\eta_\theta
=\left(s-c\frac{D_{qh}}{D_{hh}}\right)\widetilde\xi
=\frac{sz^2+cz+s}{D_{hh}}\,\widetilde\xi .
```

The plotted velocity feedback kernel, denoted by $\Gamma_\theta=\Gamma_{\rm fb}$, retains the original $q$ stiffness $c^2$ and instantaneous damping $s^2$. The inverse transform $\mathcal L^{-1}[\widetilde\Gamma_\theta(z)\,z\widetilde q(z)]=\Gamma_\theta*\dot q$ gives the convolution with the velocity.

```math
\begin{aligned}
D_{\rm eff}&=z^2+s^2z+c^2+z\widetilde\Gamma_\theta,\qquad
\widetilde\Gamma_\theta=-\frac{D_{qh}D_{hq}}{zD_{hh}},\\
\ddot q(t)&+s^2\dot q(t)+c^2q(t)+\int_0^t\Gamma_\theta(t-u)\dot q(u)\,du
=\eta_\theta(t),\\
\Gamma_\theta(t)&=-c^2+(1+c^4)G_\theta'(t)+c^2(1+s^2)G_\theta(t),\quad t\ge0 .
\end{aligned}
```

In time, the effective force is $\eta_\theta=s\xi+[c(1-sc)G_\theta'+sc^2G_\theta]*\xi$, where $*$ denotes causal convolution. Both terms use the same noise source. If instantaneous damping is included in a single total velocity kernel, it contributes $s^2\delta(t)$ in addition to $\Gamma_\theta$. At interior angles the tail of $\Gamma_\theta$ tends to $-c^2$ with this stiffness convention.

### Hidden response and limits

The causal hidden impulse response has transform $\widetilde G_\theta=1/D_{hh}$. It vanishes for $t<0$ and satisfies $G_\theta(0)=0$, $G'_\theta(0^+)=1$. Define $\alpha=c^2/2$, $\Delta=c^4-4s^2$ and $p_\pm=-\alpha\pm\sqrt{\Delta}/2$. For $t\ge0$,

```math
G_\theta(t)=\begin{cases}
(e^{p_+t}-e^{p_-t})/(p_+-p_-), & \Delta>0,\\
t e^{-\alpha t}, & \Delta=0,\\
e^{-\alpha t}\sin(\beta t)/\beta,\quad\beta=\sqrt{-\Delta}/2, & \Delta<0 .
\end{cases}
```

At $\theta_c=\arcsin(\sqrt2-1)\approx24.46980052^\circ$ the poles coincide and $\alpha=\sqrt2-1$. At $0^\circ$ the poles are $0,-1$, the hidden response is $1-e^{-t}$ and the velocity kernel is $e^{-t}$. At $90^\circ$ the poles are $\pm i$, the hidden response is $\sin t$ and the velocity kernel is $\cos t$. At both endpoints $\Gamma_\theta=G'_\theta$. The two curves generally differ at interior angles.

For stable evaluation near the double root, the code uses $te^{p_+t}\operatorname{exprel}(-\sqrt{\Delta}\,t)$ on the overdamped side, with $\operatorname{exprel}(x)=(e^x-1)/x$ and limit one. On the underdamped side it uses a normalized sinc. The endpoint coefficients are exact, and discriminants within eight double-precision machine epsilons of zero are treated as roundoff.

### Coordinate memory and initial data

The CSV also includes the regular part of the kernel acting on $q$. Write $u=sc$, $m=1-u^2$, $A=2u^2-mc^2$ and $B=-u^2-ms^2$. Polynomial division gives

```math
D_{\rm eff}=z^2+s^2z+c^2+m+\frac{Az+B}{D_{hh}},\qquad
K_{q,\rm reg}(t)=A G_\theta'(t)+B G_\theta(t).
```

The constant $m$ gives the local term $mq$.

For arbitrary initial data write $\mathbf v=(q,h)^T$ and $D_\theta=z^2 I+zC_\theta+K_\theta$. Transforming the coupled equations adds $\mathbf J=(zI+C_\theta)\mathbf v(0)+\dot{\mathbf v}(0)$ to the right-hand side. After eliminating $h$, the time-domain GLE has the same left-hand side as above and total force $\eta_\theta+f_{\rm prep}$, with

```math
\widetilde f_{\rm prep}
=J_q-\frac{D_{qh}}{D_{hh}}J_h
-\bigl(z+s^2+\widetilde\Gamma_\theta\bigr)q(0)-\dot q(0).
```

The last two terms account for the initial values when transforming the acceleration, local damping and velocity convolution in the GLE. Setting all four initial values to zero recovers the force used in the app.
