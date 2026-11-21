"""Four steps from the fixed OU benchmark to the observed-coordinate GLE."""

import streamlit as st

from pre_ou.model import parameters


def render_derivation(angle: float) -> None:
    """Show the variational and Laplace reductions at a fixed observation angle."""
    coeff = parameters(angle)

    with st.expander("1. Total Lagrangian in x and y"):
        st.write(
            "The reference is the dimensionless OU Lagrangian at 0°, where q = x and h = y. "
            "Both masses, the x spring constant, the gyroscopic coupling strength, the y friction "
            "coefficient and the noise amplitude are set to one."
        )
        st.latex(r"L_0=\tfrac12(\dot x^2+\dot y^2)-\tfrac12 x^2-y\dot x-U_{\rm th}(S).")
        st.latex(r"p=\frac{\partial L_0}{\partial\dot x}=\dot x-y,\qquad "
                 r"\pi=\frac{\partial L_0}{\partial\dot y}=\dot y.")
        st.write("The bath acts along y through Rayleigh dissipation and a single unit white-noise source.")
        st.latex(r"\mathcal R_0=\tfrac12\dot y^2,\quad "
                 r"\mathbf f_0=\binom{0}{\xi},\quad "
                 r"\langle\xi(t)\xi(t')\rangle=\delta(t-t').")
        st.caption("The thermal energy function is left unspecified. The slider changes only the observation angle.")

    with st.expander("2. Observation Lagrangian in q and h"):
        st.write("Rotate to the observed coordinate q and its orthogonal hidden coordinate h. "
                 "The observation angle is constant during each trajectory.")
        st.latex(r"\binom{q}{h}=R_\theta\binom{x}{y},\qquad "
                 r"R_\theta=\begin{pmatrix}c&s\\-s&c\end{pmatrix}.")
        st.caption(f"Substitution at θ = {angle:.8f}°, with c = cos θ and s = sin θ. Coefficients below are rounded.")
        st.latex(r"\begin{aligned}"
                 rf"x&=cq-sh\approx {coeff.c:.6f}\,q-{coeff.s:.6f}\,h,\\"
                 rf"y&=sq+ch\approx {coeff.s:.6f}\,q+{coeff.c:.6f}\,h."
                 r"\end{aligned}")
        st.latex(r"\begin{aligned}L_\theta={}&\tfrac12(\dot q^2+\dot h^2)-\tfrac12(cq-sh)^2\\"
                 r"&-(sq+ch)(c\dot q-s\dot h)-U_{\rm th}(S).\end{aligned}")
        st.write("Differentiating this Lagrangian with respect to the two velocities gives the canonical momenta.")
        st.latex(r"\begin{aligned}\rho_q&=\dot q-c(sq+ch)=cp+s\pi,\\"
                 r"\rho_h&=\dot h+s(sq+ch)=-sp+c\pi.\end{aligned}")
        st.write("Removing a total time derivative gives an equivalent action for fixed endpoints.")
        st.latex(r"\begin{aligned} L_{\rm sym}={}&\tfrac12(\dot q^2+\dot h^2)-\tfrac12(cq-sh)^2\\"
                 r"&+\tfrac12(q\dot h-h\dot q)-U_{\rm th}(S),\\"
                 r"L_\theta={}&L_{\rm sym}+\frac{dF_\theta}{dt},\qquad F_\theta=-\tfrac12(cq-sh)(sq+ch)."
                 r"\end{aligned}")

    with st.expander("3. Equations of motion for q and h"):
        st.write("The rotation projects the same bath onto both coordinates. "
                 "The two force components therefore share the same noise sample.")
        st.latex(r"\mathcal R_\theta=\tfrac12(s\dot q+c\dot h)^2,\qquad "
                 r"\mathbf f_\theta=\binom{s}{c}\xi.")
        st.write("Use the forced Euler–Lagrange equations with the Rayleigh dissipation function.")
        st.latex(r"\frac{d}{dt}\frac{\partial L_\theta}{\partial\dot a}"
                 r"-\frac{\partial L_\theta}{\partial a}"
                 r"+\frac{\partial\mathcal R_\theta}{\partial\dot a}=f_a,"
                 r"\qquad a\in\{q,h\}.")
        st.latex(r"\begin{aligned}"
                 r"\ddot q+s^2\dot q+(sc-1)\dot h+c^2q-sc\,h &=s\xi,\\"
                 r"\ddot h+(sc+1)\dot q+c^2\dot h-sc\,q+s^2h &=c\xi."
                 r"\end{aligned}")

    with st.expander("4. Laplace operator, memory kernel and GLE"):
        st.write("Take a unilateral Laplace transform of each equation with zero initial positions and "
                 "velocities. First and second time derivatives then give factors of z and z².")
        st.latex(r"D_\theta(z)\binom{\widetilde q}{\widetilde h}=\binom{s}{c}\widetilde\xi,\qquad "
                 r"D_\theta=R_\theta D_0 R_\theta^T.")
        st.latex(r"D_0(z)=\begin{pmatrix}z^2+1&-z\\z&z^2+z\end{pmatrix}.")
        st.latex(r"\begin{aligned}"
                 r"D_\theta(z)&=\begin{pmatrix}D_{qq}&D_{qh}\\D_{hq}&D_{hh}\end{pmatrix}\\"
                 r"&=\begin{pmatrix}z^2+s^2z+c^2&(sc-1)z-sc\\"
                 r"(sc+1)z-sc&z^2+c^2z+s^2\end{pmatrix}."
                 r"\end{aligned}")
        st.latex(r"D_{qq}-D_{hh}=(c^2-s^2)(1-z),\quad "
                 r"\det D_\theta=z(z^3+z^2+2z+1).")
        st.markdown(r"The hidden response has transform $1/D_{hh}$. Solve the hidden row for "
                    r"$\widetilde h$ and substitute it into the observed row to obtain the reduced "
                    r"operator and the filtered force.")
        st.latex(r"\widetilde h=\frac{c\widetilde\xi-D_{hq}\widetilde q}{D_{hh}},\qquad "
                 r"D_{\rm eff}\widetilde q=\widetilde\eta_\theta.")
        st.latex(r"D_{\rm eff}=D_{qq}-D_{qh}D_{hh}^{-1}D_{hq}"
                 r"=\frac{\det D_\theta}{D_{hh}}.")
        st.latex(r"\widetilde\eta_\theta=\left(s-c\frac{D_{qh}}{D_{hh}}\right)\widetilde\xi"
                 r"=\frac{s z^2+c z+s}{D_{hh}}\widetilde\xi.")
        st.write("Keep the bare stiffness and the instantaneous damping explicit. "
                 "The remaining feedback multiplies the transformed velocity.")
        st.latex(r"D_{\rm eff}=z^2+s^2z+c^2+z\widetilde\Gamma_\theta,\qquad "
                 r"\widetilde\Gamma_\theta=-\frac{D_{qh}D_{hq}}{zD_{hh}}.")
        st.write("The inverse Laplace transform turns this product into a causal convolution.")
        st.latex(r"\mathcal L^{-1}\!\left[\widetilde\Gamma_\theta(z)\,z\widetilde q(z)\right](t)"
                 r"=(\Gamma_\theta*\dot q)(t).")
        st.markdown("**Generalised Langevin equation**")
        st.latex(r"\ddot q(t)+s^2\dot q(t)+c^2q(t)"
                 r"+\int_0^t\Gamma_\theta(t-u)\dot q(u)\,du=\eta_\theta(t).")
        st.latex(r"\Gamma_\theta(t)=-c^2+(1+c^4)G'_\theta(t)+c^2(1+s^2)G_\theta(t),\quad t\ge0.")
        st.caption("Γθ is the plotted velocity feedback kernel Γfb. Its causal convolution weights "
                   "the past velocities of q. The effective force comes entirely from the original bath.")
