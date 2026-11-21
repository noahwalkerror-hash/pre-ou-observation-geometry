"""Interactive, single-bath PRE/OU observation-geometry explorer.

Run from this directory with ``streamlit run app.py``.
"""
from __future__ import annotations

import csv
import io

import numpy as np
import streamlit as st

from pre_ou.figures import green_figure, memory_figure, pole_figure
from pre_ou.model import (
    CRITICAL_DEG, coordinate_memory, green, green_derivative, hidden_poles,
    memory_coefficients, parameters, velocity_memory,
)

st.set_page_config(page_title="PRE / OU · Observation Geometry", page_icon="∠", layout="wide")
st.markdown("""
<style>
.block-container {padding-top: 2rem; padding-bottom: 2rem; max-width: 1540px;}
h1 {font-size: 2.25rem !important; letter-spacing: -.03em;}
h2 {font-size: 1.35rem !important;}
h3 {font-size: 1.08rem !important;}
[data-testid="stMetric"] {background: #f3f6fa; border: 1px solid #e4ebf3;
 padding: .8rem 1rem; border-radius: .6rem;}
[data-testid="stMetricValue"] {font-size: 1.3rem;}
[data-testid="stSidebar"] h2 {font-size: 1.2rem !important;}
</style>
""", unsafe_allow_html=True)

REGIME_LABELS = {
    "overdamped": "Overdamped · 过阻尼",
    "critical": "Critical · 临界阻尼",
    "underdamped": "Underdamped · 欠阻尼",
    "marginal": "Marginal · 零刚度边界",
    "undamped": "Undamped · 无阻尼边界",
}


def set_angle(value: float) -> None:
    st.session_state["theta_deg"] = float(value)


st.session_state.setdefault("theta_deg", 45.0)
with st.sidebar:
    st.markdown("### OBSERVATION ANGLE")
    st.caption("旋转观察方向，保持同一个系统、同一个热浴。")
    presets = st.columns(3)
    for col, value in zip(presets, [0.0, 45.0, 90.0]):
        col.button(f"{value:g}°", key=f"preset_{int(value)}", on_click=set_angle, args=(value,), use_container_width=True)
    st.button("精确临界 θc", key="critical_preset", on_click=set_angle, args=(CRITICAL_DEG,), use_container_width=True)
    st.button("近临界 24.27°", key="nearcritical_preset", on_click=set_angle, args=(24.27,), use_container_width=True)
    angle = st.slider("θ / degrees", 0.0, 90.0, step=0.01, format="%.6f°", key="theta_deg")
    st.caption(f"当前计算角度：{angle:.12f}°")
    st.divider()
    tmax = st.slider("时间窗口 tmax", 5, 100, 20, step=5, key="tmax")
    show_derivative = st.checkbox("叠加 dG/dt", key="show_derivative")
    st.caption("全部变量与时间均无量纲。")
    st.latex(r"\theta_c=\arcsin(\sqrt2-1)")
    st.caption(f"θc = {CRITICAL_DEG:.10f}°；24.27° 相差 {CRITICAL_DEG - 24.27:.7f}°，仍属过阻尼。")

p = parameters(angle)
times = np.linspace(0, float(tmax), 1801)

st.caption("SINGLE-BATH PRE / OU BENCHMARK")
st.title("观察几何：从弛豫到振荡")
st.markdown("同一组扩展动力学，在不同观察角下呈现不同的隐藏响应。**蓝色极点随投影移动；完整系统谱保持不变。**")
coefficient_cols = st.columns(3)
coefficient_cols[0].metric("sin θ", f"{p.s:.6f}")
coefficient_cols[1].metric("cos θ", f"{p.c:.6f}")
coefficient_cols[2].metric("γθ = cos² θ", f"{p.gamma:.6f}")
classification_cols = st.columns([1, 1.8])
classification_cols[0].metric("Δ = cos⁴ θ − 4 sin² θ", f"{p.discriminant:+.6g}")
classification_cols[1].metric("Hidden-block damping", REGIME_LABELS[p.regime])
st.caption(f"ω₀ = sin θ = {p.s:.8f}，α = γθ/2 = {p.alpha:.8f}。分类仅针对隐藏块；0° 含零极点，90° 为无阻尼端点。")

st.latex(r"D_{HH}^{\theta}(z)=z^2+\cos^2\theta\,z+\sin^2\theta,\qquad \widetilde G_\theta(z)=\frac{1}{D_{HH}^{\theta}(z)}")
left, right = st.columns(2, gap="large")
with left:
    st.subheader("01 / Laplace poles")
    st.plotly_chart(pole_figure(angle), use_container_width=True, key="poles_plot")
    roots = hidden_poles(angle)
    st.caption("当前隐藏极点：" + "；".join(f"{r.real:+.8f} {r.imag:+.8f}i" for r in roots))
with right:
    st.subheader("02 / Causal Green’s function")
    st.plotly_chart(green_figure(angle, times, show_derivative=show_derivative), use_container_width=True, key="green_plot")
    st.caption("Gθ(t<0)=0；Gθ(0)=0，G′θ(0⁺)=1。曲线为单位脉冲的位移响应。")

if p.regime == "critical":
    st.success("精确临界角：两个隐藏极点重合。使用连续的重根极限计算，不相减两个接近的指数。")
    st.latex(r"G_{\theta_c}(t)=t\,e^{-(\sqrt2-1)t}\,\Theta(t)")
elif angle == 0.0:
    st.info("0°：隐藏块 z(z+1) 含零极点，G₀(t)=1−e⁻ᵗ；速度记忆核 Kᵥ,₀(t)=e⁻ᵗ。")
elif angle == 90.0:
    st.info("90°：G₉₀(t)=sin t；无阻尼余弦极限属于速度记忆核 Kᵥ,₉₀(t)=cos t，也是 t>0 时的 G′₉₀(t)。")
elif abs(angle - 24.27) < 1e-9:
    st.info(f"24.27° 是近临界过阻尼点，距精确临界角仍有 {CRITICAL_DEG - angle:.7f}°；两个极点尚未重合。")

lagrangian_tab, operator_tab, memory_tab, bath_tab = st.tabs([
    "Lagrangian 与边界项", "旋转算符与完整系统", "Green’s function ≠ memory kernel", "固定单浴与导出",
])
with lagrangian_tab:
    st.markdown("**原模型与观察旋转**")
    st.latex(r"L=\frac12(\dot X^2+\dot Y^2)-\frac12X^2-Y\dot X-U_{\rm th}(S)")
    st.latex(r"Q=cX+sY,\quad H=-sX+cY,\quad X=cQ-sH,\quad Y=sQ+cH,\quad c=\cos\theta,\ s=\sin\theta")
    st.markdown("**完整的 θ-dependent Lagrangian**（保留全部速度交叉项）")
    st.latex(r"L_\theta=\frac12(\dot Q^2+\dot H^2)-\frac12(cQ-sH)^2-(sQ+cH)(c\dot Q-s\dot H)-U_{\rm th}(S)")
    st.latex(r"=\frac12(\dot Q^2+\dot H^2)-\frac12c^2Q^2+csQH-\frac12s^2H^2-csQ\dot Q+s^2Q\dot H-c^2H\dot Q+csH\dot H-U_{\rm th}(S)")
    st.markdown("**等价的 total derivative 简化形式**")
    st.latex(r"L_\theta=L_\theta^{\rm sym}+\frac{dF_\theta}{dt}")
    st.latex(r"L_\theta^{\rm sym}=\frac12(\dot Q^2+\dot H^2)-\frac12(cQ-sH)^2+\frac12(Q\dot H-H\dot Q)-U_{\rm th}(S)")
    st.latex(r"F_\theta=-\frac{cs}{2}Q^2+\frac{cs}{2}H^2+\frac{s^2-c^2}{2}QH")
    st.caption("θ 是固定观察参数。滑块比较不同固定角度的模型；若令 θ 随物理时间变化，还会出现额外惯性项。")
    st.latex(rf"c={p.c:.10f},\quad s={p.s:.10f},\quad cs={p.c*p.s:.10f},\quad c^2={p.c**2:.10f},\quad s^2={p.s**2:.10f}")
    st.markdown("**当前角度的完整 Lagrangian**")
    st.latex(rf"L_{{{angle:.8f}^\circ}}=\frac12(\dot Q^2+\dot H^2)-\frac12({p.c:.8f}Q-{p.s:.8f}H)^2-({p.s:.8f}Q+{p.c:.8f}H)({p.c:.8f}\dot Q-{p.s:.8f}\dot H)-U_{{\rm th}}(S)")
    st.caption("耗散与噪声由固定的单浴提供，不由这个机械 Lagrangian 单独生成。对应 Rayleigh 函数为 ℛθ=½(s Q̇+c Ḣ)²。")
with operator_tab:
    st.latex(r"R_\theta=\begin{pmatrix}c&s\\-s&c\end{pmatrix},\qquad D^\theta=R_\theta D R_\theta^{T}")
    st.latex(r"D^\theta(z)=\begin{pmatrix}z^2+s^2z+c^2&(cs-1)z-cs\\(cs+1)z-cs&z^2+c^2z+s^2\end{pmatrix}")
    st.latex(r"\det D^\theta(z)=\det D(z)=z\,(z^3+z^2+2z+1)")
    st.markdown("红色 × 为完整系统的四个极点，包含一个零极点。蓝色点仅是隐藏块逆算符的极点；它们也支配约化核的指数模态，但不等于完整系统的极点。")
    st.latex(r"D_{\rm eff}^\theta=D_{QQ}^\theta-D_{QH}^\theta(D_{HH}^\theta)^{-1}D_{HQ}^\theta=\frac{\det D}{D_{HH}^\theta}")
    st.caption("此处为零初值的 Laplace 算符。非零初值会带来额外瞬态驱动；某个投影的响应可以发生极点消去。")
with memory_tab:
    st.markdown("Gθ 是隐藏位移脉冲响应。记忆核还包含耦合算符，并取决于它与 Q 还是 Q̇ 卷积。这里明确采用与 **Q 卷积的 regular coordinate-memory kernel**。")
    st.latex(r"b=cs,\quad m=1-b^2,\quad A=2b^2-mc^2,\quad B=-b^2-ms^2")
    st.latex(r"D_{\rm eff}^\theta(z)=z^2+s^2z+c^2+m+\underbrace{\frac{Az+B}{D_{HH}^\theta(z)}}_{\widetilde{\mathcal K}_{Q,\rm reg}^\theta(z)}")
    st.latex(r"\mathcal K_{Q,\rm reg}^\theta(t)=A\,G'_\theta(t)+B\,G_\theta(t),\quad t\geq0")
    m, A, B = memory_coefficients(angle)
    st.caption(f"当前 m={m:.8f}，A={A:.8f}，B={B:.8f}。已将多项式接触项归入局域算符；下图只绘普通函数部分。")
    compare_velocity = st.checkbox("比较隐藏 G、坐标核和速度反馈核", key="compare_velocity")
    st.plotly_chart(memory_figure(angle, times, compare_velocity=compare_velocity), use_container_width=True, key="memory_plot")
    if compare_velocity:
        st.latex(r"D_{\rm eff}^\theta(z)=z^2+s^2z+c^2+z\,\widetilde\Gamma_{\rm fb}^\theta(z),\quad \widetilde\Gamma_{\rm fb}^\theta=-\frac{D_{QH}^\theta D_{HQ}^\theta}{zD_{HH}^\theta}")
        st.latex(r"\Gamma_{\rm fb}^\theta(t)=-c^2+(1+c^4)G'_\theta(t)+c^2(1+s^2)G_\theta(t),\quad t\geq0")
        st.caption("此速度反馈核保留裸刚度 c² 和局域阻尼 s²。中间角度可能有常数长时尾；这是这一核约定的结果。公式假设 Q(0)=0，非零初值须补上 initial slip。")
    st.markdown("**端点的速度记忆核**（零初值约定，局域项按下面的等式安排）")
    st.latex(r"D_{\rm eff}^{0}(z)=z^2+1+z\frac{1}{z+1},\quad K_{v,0}(t)=e^{-t}")
    st.latex(r"D_{\rm eff}^{90}(z)=z^2+z+z\frac{z}{z^2+1},\quad K_{v,90}(t)=\cos t")
    st.caption("所以 90° 的余弦记忆核与 sin t 的隐藏 Green’s function 同时成立。若移动局域项或改用速度卷积，核的表达式和初值项都会随之改变。")
with bath_tab:
    st.markdown("**旋转没有产生第二个热浴，也没有产生第二个独立噪声。** 原始噪声始终只沿 Y 方向。")
    st.latex(r"\boldsymbol\eta_\theta=\sigma\begin{pmatrix}s\\c\end{pmatrix}\xi,\qquad\langle\xi(t)\xi(t')\rangle=\delta(t-t')")
    st.latex(r"\langle\boldsymbol\eta_\theta(t)\boldsymbol\eta_\theta(t')^T\rangle=\sigma^2\begin{pmatrix}s^2&sc\\sc&c^2\end{pmatrix}\delta(t-t'),\quad\operatorname{rank}=1\quad(\sigma\ne0)")
    st.latex(r"\widetilde\eta_{\rm eff}=\sigma\left[s-c\frac{D_{QH}^\theta}{D_{HH}^\theta}\right]\widetilde\xi=\sigma\frac{sz^2+cz+s}{z^2+c^2z+s^2}\widetilde\xi")
    st.caption("直接白噪声与隐藏过滤贡献来自同一个 ξ；它们相关。此应用展示确定性响应，不模拟噪声轨迹，也不假定未指定的热力学势或初值分布。")
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(["theta_deg", "t", "G_hidden", "dG_hidden_dt", "K_coordinate_regular", "Gamma_velocity_feedback"])
    writer.writerows(zip(np.full(times.shape, angle), times, green(times, angle), green_derivative(times, angle), coordinate_memory(times, angle), velocity_memory(times, angle)))
    st.download_button("下载当前角度曲线 CSV", buffer.getvalue(), file_name=f"pre_ou_theta_{angle:.8f}.csv", mime="text/csv")

st.divider()
st.caption("Fixed realization · one bath · rotating observation.  精确临界：24.4698005207°；24.27° ≠ θc。")
