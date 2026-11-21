# PRE / OU observation geometry

一个固定单浴 PRE / OU benchmark 的交互式 Python 可视化：改变观察方向，查看隐藏响应与记忆核的变化，同时保留完整系统的动力学谱。

**观察角旋转不增加热浴。隐藏 Green's function、记忆核与完整系统极点是三个不同对象。**

![Benchmark overview](docs/benchmark-overview.png)

## 运行

推荐 Python 3.11–3.14。在仓库目录运行：

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Windows 激活命令为 `.venv\Scripts\Activate.ps1`。随后访问终端显示的本地地址，通常为 `http://localhost:8501`。计算和应用运行均不需要 API key、GitHub 凭证或外部数据。

界面使用中文说明，公式、图轴保留标准数学记号。主要功能：

- θ∈[0°,90°] 连续滑块，以及 0°、24.27°、精确临界角、45°、90° 预设。
- 实时显示 sinθ、cosθ、隐藏阻尼分类、判别式、完整 Lagrangian 和等价的 total derivative 简化形式。
- 复平面显示隐藏块极点轨迹、当前极点与保持不变的完整系统极点。
- 因果 Green's function 图与时间范围调节；导出计算数据 CSV。
- 明确展示固定单浴、秩一噪声、Schur 消元与记忆核的约定。

精确临界预设保留完整浮点精度；滑块显示的小数位不用于定义临界条件。手动选择 24.47° 或 24.27° 都不会被错误归为精确临界。

## 固定的模型

原始无量纲 Lagrangian 为

```math
L=\frac12(\dot X^2+\dot Y^2)-\frac12X^2-Y\dot X-U_{\rm th}(S),
```

配合固定的单浴耗散 $\mathcal R=\dot Y^2/2$ 和单一标量噪声源 $(0,\sigma\xi)^T$，得到用户指定的机械动力学算符

```math
D(z)=\begin{pmatrix}z^2+1&-z\\z&z^2+z\end{pmatrix}.
```

观察旋转为 $Q=cX+sY,\ H=-sX+cY$，其中 $c=\cos\theta,s=\sin\theta$。θ 在每次计算中是常参数；拖动滑块是在比较不同固定观察坐标，并不模拟随时间旋转的参考系。

```math
D_{HH}^{\theta}(z)=z^2+c^2z+s^2,\qquad
G_\theta(t)=\mathcal L^{-1}\left[\frac1{D_{HH}^{\theta}(z)}\right].
```

令 $\Delta=c^4-4s^2$，则隐藏块在 $\Delta>0,=0,<0$ 时分别为过阻尼、临界、欠阻尼；0° 是零刚度、带零极点的非振荡边界，90° 是无阻尼边界。

```math
\theta_c=\arcsin(\sqrt2-1)=24.4698005207022^\circ,
```
```math
G_{\theta_c}(t)=t\exp[-(\sqrt2-1)t]\,\Theta(t).
```

**24.27° 是近临界的过阻尼角，判别式约为 0.0148356576，并非精确临界角。**

![Critical region and endpoint kernels](docs/critical-detail.png)

边界尤其要区分：

| θ | 隐藏极点 | 隐藏 Green's function，t≥0 | 反馈速度记忆核 Γfb，t≥0 |
|---|---|---|---|
| 0° | 0, −1 | 1−exp(−t) | exp(−t) |
| θc | −(√2−1)，二重 | t exp[−(√2−1)t] | 见数学说明的统一公式 |
| 90° | ±i | sin t | cos t |

这里的余弦极限属于速度记忆核（也等于 90° 的 G′），不属于 $\mathcal L^{-1}[1/(z^2+1)]$ 本身。

完整系统特征行列式为

```math
\det D_\theta(z)=z(z^3+z^2+2z+1),
```

所以完整系统极点不会随 θ 改变。某个观测传递函数还可能有模态抵消；隐藏消元极点不等于完整系统的新增模态。

完整推导、边界项、初值约定、噪声过滤器、记忆核的局域项，以及稳定计算方式见 [数学说明](docs/mathematics.md)。本程序展示机械线性响应；不额外假设 $U_{\rm th}$ 的形式，也不模拟熵演化、平稳分布或验证完整热力学 FDR。

## 验证与重现图形

```bash
python -m pip install -r requirements-dev.txt
python -m pytest
python scripts/export_figures.py
```

测试包括旋转相似变换、Lagrangian 边界恒等式、固定单浴结构、判别式、临界邻域与端点、因果性、独立矩阵指数参考、数值 Laplace 积分、长时间稳定性、记忆核约定，以及 Streamlit 的真实应用状态与控件。测试无需联网或 GitHub 登录。仓库配置 GitHub Actions，在 Python 3.11 和 3.14 上重复运行。

`requirements.txt` 给出兼容版本范围；[requirements-tested.txt](requirements-tested.txt) 记录本次本地验证环境的全部版本。静态示例由同一数学核心生成，可重新导出，不是伪造的应用截图。界面与数值逻辑分离在 `app.py`、`pre_ou/model.py`、`pre_ou/figures.py`，便于扩展模型。

本次验证记录见 [validation.md](docs/validation.md)；实际运行页面的截图见 [app-critical.jpg](docs/app-critical.jpg)。

相关软件用法参考 [Streamlit 应用测试](https://docs.streamlit.io/develop/concepts/app-testing)、[Plotly 图表](https://docs.streamlit.io/develop/api-reference/charts/st.plotly_chart) 和 [SciPy exprel](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.exprel.html)。数学模型由本项目给定；这些链接仅为软件接口文档。

本仓库暂未选择开源许可证。
