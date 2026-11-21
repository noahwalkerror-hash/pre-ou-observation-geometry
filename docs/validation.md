# 本地验证记录

验证日期：2026-11-21（Asia/Singapore）。

- Python 3.14.3，macOS Apple Silicon。
- NumPy 2.5.5、SciPy 1.18.1、Streamlit 1.67.0、Plotly 6.9.0。
- `python -m pytest -q`：**120 passed in 2.21s**。
- 数值模型测试 107 项；独立符号变分检查 6 项；实际 Streamlit AppTest 交互检查 7 项。
- `python scripts/export_figures.py` 成功输出两张科学示例图，已目视检查。
- 实际启动 Streamlit 并在浏览器中验证精确临界预设：计算角度保留 24.469800520702°，分类 Critical，隐藏极点重合。已检查窄窗口下数值指标的完整显示。

自动测试覆盖：旋转与算符相似关系、完整谱不变性、Lagrangian 与 total derivative 等价性、Euler–Lagrange 加固定单浴 Rayleigh 耗散、秩一相关噪声、判别式、24.27°、精确临界及两侧连续性、0° 与90° 极限、因果性与脉冲跳跃条件、独立状态矩阵指数参考、Laplace 数值积分、时间到 10⁶ 的数值稳定性、Schur 分解、两种记忆核、输入检查和界面控件。

GitHub Actions 已配置 Python 3.11 与 3.14。此本地记录不代替远端 CI 结果；任何远端结果应在实际推送后查看。测试支持题设机械响应和代数结构，不构成完整随机热力学、熵演化或平稳 FDR 的证明。
