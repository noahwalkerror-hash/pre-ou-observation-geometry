# Model and response functions

All quantities are dimensionless. The observation angle is fixed during each calculation. We use the unilateral Laplace transform with zero initial data.

## Dynamics in the rotated coordinates

The original Lagrangian, Rayleigh dissipation function and random force are

```math
L=\tfrac12(\dot X^2+\dot Y^2)-\tfrac12 X^2-Y\dot X-U_{\rm th}(S),\qquad
\mathcal R=\tfrac12\dot Y^2,\qquad
\mathbf f=(0,\sigma\xi)^T.
```

Write $c=\cos\theta$, $s=\sin\theta$, $Q=cX+sY$ and $H=-sX+cY$. Substituting $X=cQ-sH$ and $Y=sQ+cH$ gives

```math
L_\theta=\tfrac12(\dot Q^2+\dot H^2)-\tfrac12(cQ-sH)^2
-(sQ+cH)(c\dot Q-s\dot H)-U_{\rm th}(S).
```

The equivalent symmetric form isolates the gyroscopic coupling. The total derivative leaves the equations of motion unchanged for fixed endpoints.

```math
\begin{aligned}
L_{\rm sym}&=\tfrac12(\dot Q^2+\dot H^2)-\tfrac12(cQ-sH)^2
+\tfrac12(Q\dot H-H\dot Q)-U_{\rm th}(S),\\
L_\theta&=L_{\rm sym}+\frac{dF_\theta}{dt},\qquad
F_\theta=-\tfrac12 XY=\tfrac{sc}{2}(H^2-Q^2)+\tfrac{s^2-c^2}{2}QH .
\end{aligned}
```

The same rotation gives $\mathcal R_\theta=(s\dot Q+c\dot H)^2/2$ and $\mathbf f_\theta=\sigma(s,c)^T\xi$. Both components share one scalar noise source. For unit white noise, the rank-one spatial covariance gives $\sigma^2\mathbf b\mathbf b^T\delta(t-t')$ with $\mathbf b=(s,c)^T$.

## Rotated operator

Rows and columns follow the order $(Q,H)$. The entries $D_{ij}$ below all refer to the rotated basis.

```math
D_\theta(z)=R_\theta
\begin{pmatrix}z^2+1&-z\\z&z^2+z\end{pmatrix} R_\theta^T
=\begin{pmatrix}D_{QQ}&D_{QH}\\D_{HQ}&D_{HH}\end{pmatrix}
=\begin{pmatrix}
z^2+s^2z+c^2 & (sc-1)z-sc\\
(sc+1)z-sc & z^2+c^2z+s^2
\end{pmatrix}.
```

The diagonal difference is $D_{QQ}-D_{HH}=(c^2-s^2)(1-z)$. Eliminating $H$ gives the scalar Schur complement acting on $Q$,

```math
D_{\rm eff}=D_{QQ}-D_{QH}D_{HH}^{-1}D_{HQ}
=\frac{\det D_\theta}{D_{HH}}.
```

## Poles and the hidden impulse response

The hidden block is $h(z)=D_{HH}=z^2+c^2z+s^2$. The poles of $1/h$ are $p_\pm=-\alpha\pm\sqrt{\Delta}/2$, with $\alpha=c^2/2$ and $\Delta=c^4-4s^2$. The full system has the same four characteristic roots at every angle because $\det D_\theta=z(z^3+z^2+2z+1)$.

The causal response $G_\theta=\mathcal L^{-1}[1/h]$ vanishes for $t<0$ and satisfies $G(0)=0$, $G'(0^+)=1$. For $t\geq0$,

```math
G_\theta(t)=\begin{cases}
(e^{p_+t}-e^{p_-t})/(p_+-p_-), & \Delta>0,\\
t e^{-\alpha t}, & \Delta=0,\\
e^{-\alpha t}\sin(\beta t)/\beta,\quad \beta=\sqrt{-\Delta}/2, & \Delta<0 .
\end{cases}
```

The exact critical angle is $\theta_c=\arcsin(\sqrt 2-1)\approx24.46980052^\circ$ and $\alpha=\sqrt 2-1$ there. At $0^\circ$ the poles are $0,-1$ and $G(t)=1-e^{-t}$. At $90^\circ$ they are $\pm i$ and $G(t)=\sin t$.

For stable evaluation near the double pole, the code uses $t e^{p_+t}\operatorname{exprel}(-\sqrt{\Delta}\,t)$ on the overdamped side, where $\operatorname{exprel}(x)=(e^x-1)/x$ with limit 1. On the underdamped side it evaluates $\sin(\beta t)/\beta$ with a normalized sinc. The implementation sets the endpoint coefficients exactly and treats discriminants within eight double-precision machine epsilons of zero as roundoff.

## Memory after eliminating the hidden coordinate

The memory plot shows the velocity feedback kernel $\Gamma_{\rm fb}$. The form of the Schur complement depends on whether the convolution acts on $Q$ or $\dot Q$.

**Coordinate memory.** Let $u=sc$, $m=1-u^2$, $A=2u^2-mc^2$ and $B=-u^2-ms^2$. Polynomial division gives

```math
D_{\rm eff}=z^2+s^2z+c^2+m+\frac{Az+B}{h}.
```

The regular part of the kernel acting on $Q$ is $K_{Q,\rm reg}=A G'+B G$. The constant $m$ contributes a separate local term $mQ$.

**Velocity memory.** Retain the bare stiffness $c^2$ and local damping $s^2$, and define $D_{\rm eff}=z^2+s^2 z+c^2+z\widehat\Gamma_{\rm fb}$. The remaining feedback acts on $\dot Q$ with

```math
\widehat\Gamma_{\rm fb}=-\frac{D_{QH}D_{HQ}}{zh},\qquad
\Gamma_{\rm fb}(t)=-c^2+(1+c^4)G'(t)+c^2(1+s^2)G(t),\quad t\ge0 .
```

This convention gives $\Gamma_{\rm fb}=e^{-t}$ at $0^\circ$ and $\Gamma_{\rm fb}=\cos t$ at $90^\circ$. At interior angles the constant term remains at long times. The local damping contributes a further $s^2\delta(t)$ if included in the total velocity kernel. For nonzero initial displacement, rewriting $z\widehat\Gamma_{\rm fb}\widetilde Q$ as a velocity convolution adds the initial term $\Gamma_{\rm fb}(t)Q(0)$. Hidden initial conditions can also contribute transient forcing.

With zero initial data, the effective forcing is $\widetilde\eta_\theta=\sigma(s z^2+c z+s)\widetilde\xi/h$. The direct and filtered contributions depend on the same source. The benchmark computes mechanical linear response with $U_{\rm th}(S)$ left unspecified.
