# 质子谱 → 弥散伽马吸收谱（DGE-diffuse-gamma）

**目标**：从本地质子谱 $J_p(E_p)$ 出发，推导到最终的弥散伽马吸收谱
$E^2\mathrm{d}N/\mathrm{d}E$，单位 $\mathrm{TeV\,cm^{-2}\,s^{-1}\,sr^{-1}}$。

## 仓库内容

| 路径 | 内容 |
|---|---|
| `docs/gsf_to_diffuse_gamma_pipeline.pdf` | 同一推导的 PDF 版 |
| `figures/` | 质子谱、p-p 截面、发射率、概率密度、气体柱密度、最终弥散谱等图 |
| `scripts/` | 主计算与全部绘图脚本 |
| `data/` | 发射率、Inner/Outer 谱、灵敏度等 CSV |

运行主脚本：

```bash
PYTHONPATH=./pylibs /sharegp/home/zhanglei/conda_envs/lhaaso/bin/python \
    scripts/calc_diffuse_gamma_gsf_ism.py --gas soding
```

---

## 0. 计算链路与基本假设

```
J_p(E_p)  ──× dσ_pp/dEγ, ∫dE_p──▶  ξ_p(Eγ)  ──× n_H──▶  体发射率 q
     ──∫ds──▶  I(Eγ,l,b)  ──× e^-τ──▶  I_abs  ──⟨cos b⟩──▶  E²dN/dE
```

基本假设：

1. **均匀宇宙线**：各处都用同一个本地质子谱（没有 CR 传播/梯度）；
2. **强子过程**：只算 p-p（质子打氢靶），不含轻子过程；
3. **光学薄**：宇宙线在气体中不衰减；伽马吸收单独用 $e^{-\tau}$；
4. 靶核密度 $n_{\rm H}=n_{\rm HI}+2n_{\rm H_2}$（GALPROP 模式再加 $n_{\rm HII}$）。

---

## 1. 符号与单位

| 符号 | 含义 | 单位 |
|---|---|---|
| $E_p$ | 质子总能量 | GeV |
| $E_\gamma$ | 伽马能量 | GeV（输出时换 TeV） |
| $f_0(E_p)$ | 宇宙线谱（Lv et al. 2025）的 $E^2\mathrm{d}N/\mathrm{d}E$ | $\mathrm{GeV\,m^{-2}\,s^{-1}\,sr^{-1}}$ |
| $J_p(E_p)$ | 质子微分通量 $\mathrm{d}N/\mathrm{d}E$ | $\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}$ |
| $\mathrm{d}\sigma/\mathrm{d}E_\gamma$ | p-p 微分截面 | $\mathrm{cm^2\,GeV^{-1}}$ |
| $\xi_p(E_\gamma)$ | 每个氢靶核的伽马产生率 | $\mathrm{s^{-1}\,sr^{-1}\,GeV^{-1}}$ |
| $n_{\rm H}$ | 靶氢核数密度 | $\mathrm{cm^{-3}}$ |
| $N_{\rm H}$ | 视线柱密度 | $\mathrm{cm^{-2}}$ |
| $\tau$ | 光深；$e^{-\tau}$ 为存活概率 | 无量纲 |
| $I_p$ | 比强度 | $\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}$ |

---

## 2. 质子谱 → 微分通量

Lv et al. (2025) 给出的是

$$
f_0(E_p)=E_p^2\frac{\mathrm{d}N}{\mathrm{d}E}
\quad [\mathrm{GeV\,m^{-2}\,s^{-1}\,sr^{-1}}]
$$

除以 $E_p^2$ 得到 $\mathrm{d}N/\mathrm{d}E$，再把面积由 m² 换成 cm²（$1\ \mathrm{m^2}=10^4\ \mathrm{cm^2}$）：

$$
\boxed{
J_p(E_p)=\frac{f_0(E_p)}{E_p^2}\times10^{-4}
}
\quad [\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}]
$$

$E_p<10$ GeV 时置零（截面阈值/低能数值处理）。

---

## 3. 每个氢靶核的伽马产生率 $\xi_p(E_\gamma)$

$$
\boxed{
\xi_p(E_\gamma)=\int_{E_{p,\min}}^{E_{p,\max}}
J_p(E_p)\,
\frac{\mathrm{d}\sigma_{p\text{-}p}}{\mathrm{d}E_\gamma}(E_p,E_\gamma)\,
\mathrm{d}E_p
}
$$

- $\mathrm{d}\sigma_{p\text{-}p}/\mathrm{d}E_\gamma$：AAfrag（`aafragpy 2.0.4`）的微分截面，原始单位 mb/GeV，乘 $10^{-27}$ 换成 $\mathrm{cm^2/GeV}$；
- 积分网格：$E_p=1$–$10^{11}$ GeV，320 个对数点；数值上 $J_p$ 在 10 GeV 以下置零，截面在阈值以下为零；
- 单位：

$$
\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}
\times \mathrm{cm^2\,GeV^{-1}}\times \mathrm{GeV}
=\mathrm{s^{-1}\,sr^{-1}\,GeV^{-1}}
\quad\text{（每个氢靶核）}
$$

- $\mathrm{sr^{-1}}$ 来自 $J_p$（宇宙线通量按单位立体角给）；AAfrag 的截面已对伽马出射角积分，本身没有 $\mathrm{sr^{-1}}$。

五成分总和时：

$$
\xi_{\rm tot}(E_\gamma)=\sum_{i={\rm p,He,CNO,MgAlSi,Fe}}
\int J_i\,\frac{\mathrm{d}\sigma_i}{\mathrm{d}E_\gamma}\,\mathrm{d}E_p
$$

对应的截面组合：`p-p`、`He-p`、`C-p`、`Al-p`、`Fe-p`。

---

## 4. 体发射率与视线积分

**体发射率**（每单位体积）：

$$
q_p(E_\gamma,\vec x)=\xi_p(E_\gamma)\,n_{\rm H}(\vec x)
\quad [\mathrm{cm^{-3}\,s^{-1}\,sr^{-1}\,GeV^{-1}}]
$$

沿视线 $s$ 积分。太阳位于 $R_\odot=8.15$ kpc、$z_\odot=0$，几何关系为

$$
r=\sqrt{R_\odot^2+d^2\cos^2b-2R_\odot d\cos b\cos l},
\qquad z=d\sin b
$$

无吸收时：

$$
I_p(E_\gamma,l,b)=\int_0^{d_{\max}} q_p\,\mathrm{d}s
$$

由于均匀宇宙线假设，$\xi_p$ 与位置无关，可以提出积分号：

$$
\boxed{
I_p(E_\gamma,l,b)=\xi_p(E_\gamma)\,N_{\rm H}(l,b)
}
$$

其中

$$
N_{\rm H}(l,b)=\int_0^{d_{\max}}n_{\rm H}\big(r(l,b,d),z(l,b,d)\big)\,\mathrm{d}d
\quad [\mathrm{cm^{-2}}]
$$

单位：

$$
\mathrm{s^{-1}\,sr^{-1}\,GeV^{-1}}
\times \mathrm{cm^{-2}}
=\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}
$$

---

## 5. 伽马吸收

高能伽马在星际辐射场中通过 $\gamma\gamma\to e^+e^-$ 被吸收；从发射点 $s$ 到观测者的存活概率为 $e^{-\tau(s,l,b,E_\gamma)}$。

**严格式**：

$$
I_p^{\rm abs}(E_\gamma,l,b)
=\xi_p(E_\gamma)\int_0^{d_{\max}}
n_{\rm H}\big(\vec x(s)\big)\,
e^{-\tau(s,l,b,E_\gamma)}\,\mathrm{d}s
$$

**代码中的分 bin 近似**：视线按 0.5 kpc 分成 51 个 bin（0–25 kpc 共 50 个，25–30 kpc 一个）：

$$
N_{{\rm H},k}(l,b)=\int_{{\rm bin}\,k}n_{\rm H}\,\mathrm{d}s,
\qquad
N_{\rm eff}(E_\gamma,l,b)=\sum_{k=0}^{50}N_{{\rm H},k}(l,b)\,e^{-\tau_k}
$$

$$
\boxed{
I_p^{\rm abs}(E_\gamma,l,b)=\xi_p(E_\gamma)\,N_{\rm eff}(E_\gamma,l,b)
}
$$

- $e^{-\tau_k}$ 取吸收文件 `absorption_map.fits` 在 bin 中点处的值（相邻距离节点平均）；
- 第 51 个 bin（25–30 kpc）沿用 $d=25$ kpc 的透射率；
- $d=0$ 切片为 NaN，按 $e^{-\tau}=1$ 处理；
- $|b|>15^\circ$ 没有数据，用 $b=\pm15^\circ$ 的值近似。

> 注意：这里乘的是**透射因子** $e^{-\tau}$，不是吸收系数 $\kappa=\mathrm{d}\tau/\mathrm{d}s$。

---

## 6. 天区平均与 ROI

逐方向的强度按天区做立体角加权平均：

$$
\langle I_p\rangle(E_\gamma)
=\frac{\int_{\rm ROI} I_p(E_\gamma,l,b)\cos b\,\mathrm{d}l\,\mathrm{d}b}
{\int_{\rm ROI}\cos b\,\mathrm{d}l\,\mathrm{d}b}
$$

当前使用的天区：

| 名称 | 定义 |
|---|---|
| Inner | $10^\circ\le l\le125^\circ$，$\|b\|\le5^\circ$ |
| Outer | $125^\circ<l\le235^\circ$，$\|b\|\le5^\circ$ |
| 银道面 | $\|b\|\le5^\circ$，全经度 |
| 全天 | 所有 $(l,b)$ |

$\langle I_p\rangle$ 的单位仍是 $\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}$（**per sr**）。

若需要 ROI 内积分通量：

$$
F_p(E_\gamma)=\langle I_p\rangle\,\Omega_{\rm ROI},
\qquad
\Omega_{\rm ROI}=\int_{\rm ROI}\cos b\,\mathrm{d}l\,\mathrm{d}b\ [\mathrm{sr}]
$$

例如全经度 $\|b\|\le5^\circ$：$\Omega\approx4\pi\sin5^\circ\approx1.10$ sr；Inner：$\approx0.35$ sr；Outer：$\approx0.34$ sr。

---

## 7. 单位换算到最终曲线

$I_p$ 的单位是 $\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,GeV^{-1}}$。换成 TeV 单位：

$$
\frac{\mathrm{d}N}{\mathrm{d}E_\gamma}\Big|_{\rm TeV}=10^3\,I_p
\quad [\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,TeV^{-1}}]
$$

$$

\boxed{
E^2\frac{\mathrm{d}N}{\mathrm{d}E}
=E_{\rm TeV}^2\times10^3\,I_p
}
\quad [\mathrm{TeV\,cm^{-2}\,s^{-1}\,sr^{-1}}]
$$

---

## 8. 一条总公式

$$
\boxed{
E^2\frac{\mathrm{d}N}{\mathrm{d}E}\Big|_{(l,b)}
=E_{\rm TeV}^2\times10^3\;
\xi_p(E_\gamma)\;
\sum_{k=0}^{50}N_{{\rm H},k}(l,b)\,e^{-\tau_k(l,b,E_\gamma)}
}
$$

$$
\xi_p(E_\gamma)=\int J_p(E_p)\frac{\mathrm{d}\sigma_{p\text{-}p}}{\mathrm{d}E_\gamma}(E_p,E_\gamma)\,\mathrm{d}E_p
$$

- 加总成分：$\xi_p\to\xi_{\rm tot}$；
- 不加吸收：$\sum_kN_k e^{-\tau_k}\to N_{\rm H}$。

---

## 9. 数值示例（Inner，$\|b\|\le5^\circ$）

| 量 | $E_\gamma=1$ TeV | $E_\gamma=1$ PeV |
|---|---|---|
| $\xi_p$ [$\mathrm{s^{-1}sr^{-1}TeV^{-1}}$ per H] | $1.06\times10^{-32}$ | $7.04\times10^{-41}$ |
| $\langle N_{\rm H}\rangle$ [$\mathrm{cm^{-2}}$] | $1.14\times10^{22}$ | $1.14\times10^{22}$ |
| 透射平均 $e^{-\tau}$ | ≈1（吸收可忽略） | ≈0.67 |
| $I_p$ [$\mathrm{cm^{-2}s^{-1}sr^{-1}TeV^{-1}}$] | $1.21\times10^{-10}$ | $5.38\times10^{-19}$ |
| $E^2\mathrm{d}N/\mathrm{d}E$ [$\mathrm{TeV\,cm^{-2}s^{-1}sr^{-1}}$] | $1.21\times10^{-10}$ | $5.38\times10^{-13}$ |

核对：主脚本全成分（含吸收）在 1 TeV 的 Inner 为 $2.03\times10^{-10}$，质子占比约 0.60，对应 $1.21\times10^{-10}$，一致。

---

## 10. 假设与限制

- **均匀宇宙线**：$\xi_p$ 与位置无关；若 CR 有梯度，必须写 $\int\xi_p(\vec x)n_{\rm H}e^{-\tau}\mathrm{d}s$。
- **只有 p-p**：没有 p-γ、p-A、轻子过程。
- **靶核近似**：CNO 用 C-p、MgAlSi 用 Al-p，靶为氢。
- **气体**：默认 Söding 先验（$g=0$，光滑轴对称）。
- **吸收**：分 0.5 kpc bin、中点透射率近似；银心高能端误差最大。
- **能量范围**：由吸收文件的 81 个能量点决定（$0.1$–$10^7$ TeV）。
- **ROI**：当前只做 $\cos b$ 加权，没有源掩模；和观测比较时需用同一掩模。

---

## 11. 复现

```bash
PYTHONPATH=./pylibs /sharegp/home/zhanglei/conda_envs/lhaaso/bin/python \
    scripts/calc_diffuse_gamma_gsf_ism.py --gas soding
```

输出：

- `diffuse_gamma_spectrum_gsf_ism.csv/.png/.pdf`
- `diffuse_gamma_inner_outer_gsf_ism.png/.pdf`

相关脚本（均在 `scripts/`）：

- 质子谱：`plot_gsf_proton.py`
- 发射率：`plot_gamma_emission_rate_proton.py`、`plot_gamma_emission_rate_total.py`、`plot_gamma_emission_rate_components.py`（各宇宙线成分的 per-H 单靶发射率）
- 气体柱密度：`plot_gas_skymap.py`、`plot_gas_column_maps.py`
- 吸收后的 Inner 谱（DGE 灵敏度只画 3 yr / 10 yr）：`plot_gamma_proton_inner_outer_abs.py`

---

## 12. 更新宇宙线谱（LHAASO 2025 + DAMPE 2026）

作为可选的更新版输入，质子/氦可以替换为更新的直接测量：

- `data/lhaaso_proton_spectrum_2025.csv`（arXiv:2505.14447, Science Bulletin 70 (2025) 4173）
- `data/lhaaso_helium_spectrum_2025.csv`（arXiv:2511.05013, PRL 136, 121001）
- `data/lhaaso_proton_iterated_spectrum_2025.csv`（氦论文中用于推导氦的迭代质子谱）
- `data/dampe_elemental_spectra_2026.csv`（arXiv:2511.05409, Nature 653 (2026) 52–55，p/He/C/O/Fe）
- 表格抽取：`scripts/extract_cr_spectrum_tables.py`
- 拼接实现：`scripts/cr_spectra_2025.py`：DAMPE（$E_\text{tot}<1.5\times10^5$ GeV）→ LHAASO（0.18–12.6/13 PeV）对数线性插值；低于首个测量点按 Lv 2025 平滑归一；高于最高测量点按末三个点幂律外推。
- 对比图：`scripts/plot_cr_spectra_comparison.py` → `figures/cr_spectra_lv_vs_lhaaso.png/.pdf`

用法（默认仍是 `lv2025`，五成分 Lv et al. 2025）：

```bash
PYTHONPATH=./pylibs /sharegp/home/zhanglei/conda_envs/lhaaso/bin/python \
    scripts/calc_diffuse_gamma_gsf_ism.py --gas soding --cr-model lhaaso2025
```

`gsf_spectrum(species, E, cr_model="lhaaso2025")` / `gsf_j(..., cr_model="lhaaso2025")` 中 proton 和 helium 使用新谱，CNO/MgAlSi/Fe 仍用 Lv 2025。更新版输出文件名带 `_lhaaso2025` 后缀。

---

## 13. MPA 探测器看到的质子本底与伽马事例数

由 MPA 弥散灵敏度宏 `../Sensitivity/macros/compute_sensitivity_multi.C` 输出
（`../Sensitivity/sensitivity_summary.csv`，方案 75m:40 5Qmax+1x90%、标称面积、
20 个有效弥散格子求和；对应本仓库图中的 MPA 3 yr / 10 yr 曲线）：

| E (TeV) | 质子本底 3 yr | 质子本底 10 yr | 5σ 伽马 3 yr | 5σ 伽马 10 yr | 模型伽马 3 yr | p+He 伽马 3 yr |
|---|---|---|---|---|---|---|
| 422 | 3.45e+06 | 1.15e+07 | 9294 | 16965 | 1.81e+04 | 1.73e+04 |
| 750 | 2.63e+05 | 8.75e+05 | 2566 | 4682 | 5.17e+03 | 4.98e+03 |
| 1334 | 5.51e+04 | 1.84e+05 | 1178 | 2147 | 1.17e+03 | 1.14e+03 |
| 2371 | 3.05e+03 | 1.02e+04 | 280 | 508 | 354 | 350 |
| 4217 | 9.40e+02 | 3.13e+03 | 157 | 284 | 131 | 131 |
| 7499 | 3.58e+03 | 1.19e+04 | 303 | 550 | 68.6 | 68.6 |

“质子本底”为 `Noff_total`，“5σ 伽马”为 `Ns_5sigma`；“模型伽马”用最终推出来的
五成分模型线（`data/gamma_spectrum_all_lv2025_galprop_gas_abs_own.csv`）按同一有效曝光
由通量比 N<sub>γ</sub> = N<sub>s,5σ</sub> × Φ/Φ<sub>5σ</sub> 换算，
“p+He 伽马”用质子+氦模型线（完整 1/3/10 年表见 Sensitivity 仓库 README 6.1 节；
数据文件见 `data/mpa_background_gamma_counts.csv`）。

---

## 附录 A：单位检查

$$
[\xi_p]=\frac{1}{\mathrm{cm^2}}\cdot\frac{\mathrm{cm^2}}{\mathrm{GeV}}\cdot\mathrm{GeV}\cdot\frac{1}{\mathrm{s}}\cdot\frac{1}{\mathrm{sr}}
=\frac{1}{\mathrm{s\,sr\,GeV}}
$$

$$
[\xi_p N_{\rm H}]=\frac{1}{\mathrm{s\,sr\,GeV}}\cdot\frac{1}{\mathrm{cm^2}}
=\frac{1}{\mathrm{cm^2\,s\,sr\,GeV}}
$$

从“每 GeV”换到“每 TeV”：

$$
\frac{\mathrm{d}N}{\mathrm{d}E_\gamma}\Big|_{\rm TeV}
=10^3\,\frac{\mathrm{d}N}{\mathrm{d}E_\gamma}\Big|_{\rm GeV}
\quad
[\mathrm{cm^{-2}\,s^{-1}\,sr^{-1}\,TeV^{-1}}]
$$

最终量（习惯写法，$E$ 以 TeV 为数值单位）：

$$
E^2\frac{\mathrm{d}N}{\mathrm{d}E}\Big|_{\rm TeV}
=E_{\rm TeV}^2\left(10^3\,\xi_p N_{\rm eff}\right)
\quad [\mathrm{TeV\,cm^{-2}\,s^{-1}\,sr^{-1}}]
$$

数值核对（Inner，1 TeV）：$10^3\xi_pN=10^3\times(1.06\times10^{-32}\times1.14\times10^{22})=1.21\times10^{-10}$，与表 9 一致。

---

## 附录 B：容易混淆的点

1. **为什么 $\xi_p$ 里没有面积**：$J_p$ 的 $\mathrm{cm^{-2}}$ 与 $\mathrm{d}\sigma/\mathrm{d}E_\gamma$ 的 $\mathrm{cm^2}$ 抵消，剩下“每个靶核”的速率。
2. **$\mathrm{sr^{-1}}$ 从哪来**：来自 $J_p$（按单位立体角给），不是来自 AAfrag 截面（该截面已对出射角积分）。
3. **柱密度 vs 体密度积分**：$N_{\rm H}=\int n_{\rm H}\mathrm{d}s$，所以 $\xi_pN_{\rm H}=\int\xi_pn_{\rm H}\mathrm{d}s$。
4. **ROI 的作用**：逐方向物理不需要 ROI；区域平均用 $\cos b$ 加权，积分通量还要乘 $\Omega_{\rm ROI}$。
5. **吸收**：乘的是 $e^{-\tau}$，不是 $\kappa$；分 bin 时用中点近似。


---

## 补充说明

- 部分图（如 LHAASO 质子谱点）是从文献图片数字化得到的，误差在百分之几量级。
- 默认气体模型为 Söding et al. (2023) 的解析先验（$g=0$）。
