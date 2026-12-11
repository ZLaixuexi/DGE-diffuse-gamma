# DGE-diffuse-gamma

从本地宇宙线质子谱出发，计算弥散伽马能谱（含伽马吸收）的推导、图表与脚本。

## 内容

- [`gsf_proton_to_diffuse_gamma.md`](gsf_proton_to_diffuse_gamma.md)：完整物理推导
  （质子谱 → 微分通量 → $\xi_p(E_\gamma)$ → 气体柱密度 → 吸收 → 天区平均 → $E^2\mathrm{d}N/\mathrm{d}E$）
- `docs/`：同一推导的 PDF 版（`gsf_to_diffuse_gamma_pipeline.pdf`）
- `figures/`：质子谱、p-p 截面、发射率、概率密度、气体柱密度、最终弥散谱等图
- `scripts/`：生成上述图表和主计算脚本
- `data/`：部分输出的 CSV（发射率、Inner/Outer 谱、灵敏度数字化数据等）

## 环境

- Python 3.11（`/sharegp/home/zhanglei/conda_envs/lhaaso/bin/python`）
- 依赖：numpy、scipy、matplotlib、astropy、aafragpy 2.0.4（在 `./pylibs`）
- 运行主脚本：

```bash
PYTHONPATH=./pylibs /sharegp/home/zhanglei/conda_envs/lhaaso/bin/python \
    scripts/calc_diffuse_gamma_gsf_ism.py --gas soding
```

## 主要结论

- 均匀宇宙线假设下：$I_p(E_\gamma,l,b)=\xi_p(E_\gamma)\,N_{\rm H}^{\rm eff}(l,b,E_\gamma)$
- 最终量：$E^2\mathrm{d}N/\mathrm{d}E=E_{\rm TeV}^2\times10^3\,\xi_p\sum_kN_ke^{-\tau_k}$
- 单位：$\mathrm{TeV\,cm^{-2}\,s^{-1}\,sr^{-1}}$

## 说明

- 部分图（如 LHAASO 质子谱点）是从文献图片数字化得到的，误差在百分之几量级。
- 默认气体模型为 Söding et al. (2023) 的解析先验（$g=0$）。
