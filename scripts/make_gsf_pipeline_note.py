#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the PDF note: from the GSF cosmic-ray proton spectrum to the final
diffuse gamma-ray curve.  Diagram + HTML -> PDF via WeasyPrint."""
import os

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.path import Path as MplPath

HERE = os.path.dirname(os.path.abspath(__file__))

INK = "#191919"
GREY = "#666666"
BORDER = "#bdbdbd"
ACCENT = "#257de0"


# ---------------------------------------------------------------------------
# Pipeline diagram
# ---------------------------------------------------------------------------
def make_diagram(path):
    fig, ax = plt.subplots(figsize=(12.6, 4.9), dpi=250)
    ax.set_xlim(0, 12.6)
    ax.set_ylim(0, 4.9)
    ax.axis("off")

    def box(cx, cy, w, h, num, title, sub, accent=False):
        ax.add_patch(FancyBboxPatch(
            (cx - w / 2, cy - h / 2), w, h,
            boxstyle="round,pad=0.02,rounding_size=0.12",
            linewidth=1.1, edgecolor=BORDER,
            facecolor="#eaf3ff" if accent else "white", zorder=2))
        ax.text(cx - w / 2 + 0.18, cy + h / 2 - 0.16, str(num), fontsize=8.5,
                color=ACCENT, fontweight="bold", ha="left", va="center",
                zorder=4)
        ax.text(cx, cy + 0.17, title, fontsize=11.0, color=INK,
                fontweight="bold", ha="center", va="center", zorder=3)
        ax.text(cx, cy - 0.22, sub, fontsize=10.2, color="#333333",
                ha="center", va="center", zorder=3)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch(
            (x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=13,
            lw=1.3, color=GREY, shrinkA=0, shrinkB=0, zorder=1))

    y1, y2 = 3.65, 1.05
    w1, h1 = 2.55, 1.18
    xs1 = [1.50, 4.45, 7.40, 10.35]
    box(xs1[0], y1, w1, h1, 1, "GSF spectra",
        r"$f_0(E)=E^2\,\mathrm{d}N/\mathrm{d}E$")
    box(xs1[1], y1, w1, h1, 2, "Differential flux",
        r"$J_i=f_0/E^2\times 10^{-4}$")
    box(xs1[2], y1, w1, h1, 3, r"AAfrag $pp$ cross section",
        r"$\mathrm{d}\sigma_i/\mathrm{d}E_\gamma$")
    box(xs1[3], y1, w1, h1, 4, "Yield per H atom",
        r"$\xi(E_\gamma)=\sum_i\int J_i\,\sigma_i\,\mathrm{d}E_p$")

    w2 = 2.75
    xs2 = [1.50, 4.65]
    box(xs2[0], y2, w2, h1, 5, "Gas column density",
        r"$N_{\rm H}=\int(n_{\rm HI}+2n_{\rm H_2})\,\mathrm{d}s$")
    box(xs2[1], y2, w2, h1, 6, "Absorption",
        r"$N_{\rm eff}=\sum_k N_k\,e^{-\tau_k}$")
    box(9.55, y2, 4.0, h1, 7, r"Diffuse $\gamma$-ray spectrum",
        r"$E^2\mathrm{d}N/\mathrm{d}E\ \ [\mathrm{TeV\,cm^{-2}s^{-1}sr^{-1}}]$",
        accent=True)

    for x0, x1 in zip(xs1[:-1], xs1[1:]):
        arrow(x0 + w1 / 2, y1, x1 - w1 / 2, y1)
    arrow(xs2[0] + w2 / 2, y2, xs2[1] - w2 / 2, y2)
    arrow(xs2[1] + w2 / 2, y2, 9.55 - 4.0 / 2, y2)

    # elbow from step 4 down and back to step 5
    elbow = MplPath([(xs1[3], y1 - h1 / 2),
                     (xs1[3], 2.35),
                     (xs2[0], 2.35),
                     (xs2[0], y2 + h1 / 2)],
                    [MplPath.MOVETO, MplPath.LINETO, MplPath.LINETO,
                     MplPath.LINETO])
    ax.add_patch(FancyArrowPatch(path=elbow, arrowstyle="-|>",
                                 mutation_scale=13, lw=1.3, color=GREY,
                                 zorder=1))

    fig.savefig(path, dpi=250, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"wrote {os.path.basename(path)}")


# ---------------------------------------------------------------------------
# HTML / PDF
# ---------------------------------------------------------------------------
CSS = """
@page {
  size: A4;
  margin: 17mm 17mm 17mm 17mm;
  @bottom-center { content: counter(page) " / " counter(pages);
                   font-family: "DejaVu Sans"; font-size: 8pt; color: #999; }
}
body { font-family: "Noto Sans CJK SC", "DejaVu Sans", sans-serif;
       font-size: 10.1pt; line-height: 1.55; color: #191919; }
h1 { font-size: 19pt; margin: 0 0 3mm 0; line-height: 1.3; }
.subtitle { font-size: 12pt; color: #444; margin-bottom: 5mm; }
.meta { font-size: 8.6pt; color: #777; border-top: 1px solid #dddddd;
        border-bottom: 1px solid #dddddd; padding: 2mm 0; margin-bottom: 6mm; }
h2 { font-size: 13.2pt; margin: 7mm 0 2.5mm; padding-bottom: 1mm;
     border-bottom: 1px solid #e3e3e3; page-break-after: avoid; }
h2#results { page-break-before: always; }
h3 { font-size: 10.8pt; margin: 4.5mm 0 1.5mm; page-break-after: avoid; }
p { margin: 0 0 2.2mm; text-align: left; }
ul, ol { margin: 0 0 2.5mm 6mm; padding: 0; }
li { margin-bottom: 1.1mm; text-align: left; }
.eq { font-family: "DejaVu Serif", "Noto Serif CJK SC", serif;
      text-align: center; font-size: 11.6pt; margin: 3mm 0; }
.eq.big { font-size: 12.4pt; }
.formula { font-family: "DejaVu Serif", serif; font-size: 8.4pt;
           background: #f7f9fc; border: 1px solid #e0e6ef; padding: 2.5mm;
           margin: 2.5mm 0; line-height: 1.5; word-break: break-all; }
.note { background: #f2f7ff; border-left: 3px solid #257de0;
        padding: 2.5mm 3mm; margin: 3mm 0; font-size: 9.5pt; }
table { width: 100%; border-collapse: collapse; margin: 2mm 0 4mm;
        font-size: 9.0pt; page-break-inside: avoid; }
tr { page-break-inside: avoid; }
th, td { border: 1px solid #dcdcdc; padding: 1.3mm 2mm; text-align: left;
         vertical-align: top; }
th { background: #f3f5f8; font-weight: bold; }
.fig { margin: 3mm 0 4mm; page-break-inside: avoid; }
.fig img { display: block; margin: 0 auto; }
.cap { font-size: 8.8pt; color: #555; text-align: center; margin-top: 1.4mm; }
.center { text-align: center; }
"""

HTML_BODY = """
<h1>从 GSF 宇宙线质子谱到弥散伽马能谱</h1>
<div class="subtitle">计算流程与公式说明（GSF 谱 · 气体模型 · 强子相互作用 · 吸收）</div>
<div class="meta">对应脚本：calc_diffuse_gamma_gsf_ism.py　｜　工作目录：
/share02/users/z/zhanglei/work/DGE　｜　2026-12-08</div>

<h2>1　总览</h2>

<p>目标是得到弥散伽马能谱
<i>E</i><sup>2</sup>d<i>N</i>/d<i>E</i>(<i>E</i><sub>γ</sub>, <i>l</i>, <i>b</i>)，
其中 <i>E</i><sub>γ</sub> 是伽马光子能量，(<i>l</i>, <i>b</i>) 是银道坐标方向。
整个计算由五步组成：把 GSF 宇宙线谱换成微分通量、用 AAfrag 的 pp 截面算出单位靶核的伽马产生率、
用气体模型给出沿视线的柱密度、乘上伽马光子的存活概率 <i>e</i><sup>−τ</sup>、
最后按天区做立体角加权平均。</p>

<p><b>核心假设是“均匀宇宙线”</b>：银河系各处的宇宙线谱都取同一个本地 GSF 谱。
因此伽马产生率 ξ(<i>E</i><sub>γ</sub>) 与位置无关，可以提到视线积分号外，
弥散伽马强度就直接是 ξ 与（含吸收的）气体柱密度的乘积。这是本工作与
自洽传播模型（如 GALPROP 全计算）最本质的区别。</p>

<div class="eq big">
ξ(<i>E</i><sub>γ</sub>) = Σ<sub>i</sub> ∫ J<sub>i</sub>(<i>E</i><sub>p</sub>) σ<sub>i</sub>(<i>E</i><sub>p</sub>, <i>E</i><sub>γ</sub>) d<i>E</i><sub>p</sub>
</div>
<div class="eq big">
I(<i>E</i><sub>γ</sub>, l, b) = ξ(<i>E</i><sub>γ</sub>) Σ<sub>k</sub> N<sub>H,k</sub>(l, b) e<sup>−τ<sub>k</sub>(l, b, <i>E</i><sub>γ</sub>)</sup>
</div>
<div class="eq">
<i>E</i><sup>2</sup>d<i>N</i>/d<i>E</i> = <i>E</i><sub>TeV</sub><sup>2</sup> × I × 10<sup>3</sup>
　[TeV cm<sup>−2</sup> s<sup>−1</sup> sr<sup>−1</sup>]
</div>

<div class="fig">
<img src="fig_pipeline.png" style="width:100%">
<div class="cap">图 1　从 GSF 宇宙线谱到弥散伽马能谱的计算链路。编号 1–7 为具体环节，对应正文的五个步骤（通量换算、产生率、柱密度、吸收、天区平均）。</div>
</div>

<h2>2　第一步：GSF 谱 → 微分通量 J<sub>i</sub>(E)</h2>

<h3>2.1　GSF 原始谱</h3>
<p>GSF 参数化给出的是 <i>f</i><sub>0</sub>(<i>E</i>) = <i>E</i><sup>2</sup>d<i>N</i>/d<i>E</i>，
单位为 GeV m<sup>−2</sup> s<sup>−1</sup> sr<sup>−1</sup>，共五组：Proton、Helium、CNO、MgAlSi、Iron。
质子的一组是四项之和（<i>E</i> 以 GeV 计，<i>m</i><sub>p</sub> = 0.938272 GeV）：</p>

<div class="formula">
f<sub>0</sub><sup>p</sup>(E) = E<sup>2</sup> { 4.5×10<sup>−5</sup> (E/1000)<sup>−2.90</sup> e<sup>−E/(3×10<sup>4</sup>)</sup>
+ 2.8×10<sup>−5</sup> (E/1000)<sup>−2.45</sup> e<sup>−E/(4.8×10<sup>6</sup>)</sup>
+ 2.3×10<sup>−4</sup> (E/1000)<sup>−2.77</sup> e<sup>−E/(3.6×10<sup>4</sup>)</sup>
· exp[ −18.4 / ( √(E<sup>2</sup>−m<sub>p</sub><sup>2</sup>)/4 )<sup>0.33</sup> ]
+ 8.0×10<sup>−19</sup> (E/10<sup>8</sup>)<sup>−2.67</sup> e<sup>−E/10<sup>9</sup></sup> / cosh(1.9×10<sup>7</sup>/E) }
</div>

<p>四项分别描述低能段、高能段、中能段的能谱拐折（含刚性相关截止因子）、
以及一个延伸到 EeV 附近的硬成分。其他核种把质子数、质量数换成对应值即可，公式结构相同。
GSF 原始谱在 PeV 附近没有明显膝，若需要膝可用 <span style="font-family:monospace">--ecut-pev X</span>
额外乘 <i>e</i><sup>−E<sub>p</sub>/(X PeV)</sup>。</p>

<h3>2.2　换算成微分通量</h3>
<p>把 <i>f</i><sub>0</sub> 除以 <i>E</i><sup>2</sup> 得到 d<i>N</i>/d<i>E</i>，
再把面积单位由 m<sup>2</sup> 换成 cm<sup>2</sup>（1 m<sup>2</sup> = 10<sup>4</sup> cm<sup>2</sup>）：</p>
<div class="eq">
J<sub>i</sub>(E) = f<sub>0,i</sub>(E) / E<sup>2</sup> × 10<sup>−4</sup>
　[cm<sup>−2</sup> s<sup>−1</sup> sr<sup>−1</sup> GeV<sup>−1</sup>]
</div>
<p>低于 10 GeV 的 J 置零（避免低能端数值问题）。这个 J 与参考代码
<span style="font-family:monospace">get_cosmic_ray_flux</span> 在 100 GeV–100 TeV 内的比值约为 1，
说明量级自洽。</p>

<h3>2.3　五种成分与靶核</h3>
<p>AAfrag 需要指定“入射核–靶核”组合。计算中每个 GSF 成分都用氢靶，
重核成分用最接近的 AAfrag 核种近似：</p>

<table>
<tr><th>GSF 成分</th><th>质量数 A（阈值用）</th><th>AAfrag 组合</th><th>说明</th></tr>
<tr><td>Proton</td><td>1</td><td>p-p</td><td>质子</td></tr>
<tr><td>Helium</td><td>4</td><td>He-p</td><td>氦</td></tr>
<tr><td>CNO</td><td>16</td><td>C-p</td><td>用碳代表 CNO</td></tr>
<tr><td>MgAlSi</td><td>28</td><td>Al-p</td><td>用铝代表 MgAlSi</td></tr>
<tr><td>Iron</td><td>56</td><td>Fe-p</td><td>铁</td></tr>
</table>

<p>所有成分的贡献相加，得到对<b>每个氢靶核</b>的伽马产生率。</p>

<h3>2.4　能量网格</h3>
<ul>
<li>宇宙线积分网格：<i>E</i><sub>p</sub> = 1 GeV – 10<sup>11</sup> GeV，320 个对数等距点。</li>
<li>伽马能量网格：直接采用吸收文件的 81 个点，0.1 – 10<sup>7</sup> TeV（对数等距）。</li>
</ul>

<div class="fig">
<img src="gsf_proton_spectrum.png" style="width:66%">
<div class="cap">图 2　GSF 质子谱 <i>E</i><sup>2</sup>d<i>N</i>/d<i>E</i>。注意 ~10<sup>6</sup> GeV 处变平、
~3×10<sup>6</sup>–3×10<sup>7</sup> GeV 陡降、更高能又接上硬成分尾巴。</div>
</div>

<h2>3　第二步：pp 截面 → 伽马产生率 ξ(E<sub>γ</sub>)</h2>

<p>对每个 GSF 成分 <i>i</i>，用 AAfrag（aafragpy 2.0.4）的微分截面
dσ<sub>i</sub>/d<i>E</i><sub>γ</sub>(<i>E</i><sub>p</sub>, <i>E</i><sub>γ</sub>)
与通量 J<sub>i</sub> 作卷积：</p>

<div class="eq big">
ξ(<i>E</i><sub>γ</sub>) = Σ<sub>i</sub> ∫ J<sub>i</sub>(<i>E</i><sub>p</sub>)
σ<sub>i</sub>(<i>E</i><sub>p</sub>, <i>E</i><sub>γ</sub>) d<i>E</i><sub>p</sub>
</div>

<p>单位换算：AAfrag 返回 mb/GeV，乘 10<sup>−27</sup> 换成 cm<sup>2</sup>/GeV。
因此 ξ 的单位是 <b>s<sup>−1</sup> sr<sup>−1</sup> GeV<sup>−1</sup>（每个氢靶核）</b>——
即“一个氢原子每秒每球面度每 GeV 产生多少伽马光子”。数值上用
<span style="font-family:monospace">np.trapezoid</span> 沿 <i>E</i><sub>p</sub> 积分，
越界点取 0。若指定 <span style="font-family:monospace">--ecut-pev</span>，积分前对
J<sub>i</sub> 乘 <i>e</i><sup>−E<sub>p</sub>/E<sub>c</sub></sup>。</p>

<p>这一步完成了“宇宙线 → 伽马”的粒子物理部分，结果只依赖 <i>E</i><sub>γ</sub>，
与天区方向无关（均匀宇宙线假设的直接结果）。</p>

<h2>4　第三步：气体柱密度 N<sub>H</sub>(l, b)</h2>

<h3>4.1　三维气体模型</h3>
<p>默认用 Söding et al. (2023) 式 (2)–(4) 的先验剖面（推断场 <i>g</i> = 0）：</p>

<div class="eq">
<i>P</i><sub>z</sub>(z) = exp(−|z| / z<sub>h</sub>)
</div>
<div class="eq">
<i>P</i><sub>rad</sub>(r) = 1 (r ≤ R<sub>cutoff</sub>)；exp[(R<sub>cutoff</sub>−r)/R<sub>scale</sub>] (r &gt; R<sub>cutoff</sub>)
</div>
<div class="eq">
n<sub>X</sub>(r, z) = A<sub>X</sub> · P<sub>z</sub>(z) · P<sub>rad</sub>(r) · e<sup>g(r,z)</sup>,　g = 0
</div>

<table>
<tr><th>参数</th><th>HI</th><th>H<sub>2</sub></th></tr>
<tr><td>A<sub>X</sub> [cm<sup>−3</sup>]</td><td>0.778</td><td>0.376</td></tr>
<tr><td>z<sub>h</sub></td><td>150 pc · exp[(r−R<sub>⊙</sub>)/9.8 kpc]（r &gt; 5 kpc）</td><td>50 pc</td></tr>
<tr><td>R<sub>scale</sub></td><td>3.15 kpc</td><td>1.0 kpc</td></tr>
<tr><td>R<sub>cutoff</sub></td><td>7.0 kpc</td><td>8.0 kpc</td></tr>
</table>

<p>靶核总数密度取 <b>n<sub>H</sub> = n<sub>HI</sub> + 2 n<sub>H<sub>2</sub></sub></b>
（每个 H<sub>2</sub> 分子有两个氢核）。振幅取成使太阳处柱密度
N<sub>HI</sub> = 5×10<sup>20</sup>、N<sub>H<sub>2</sub></sub> = 10<sup>20</sup> cm<sup>−2</sup>。</p>

<h3>4.2　沿视线积分</h3>
<p>太阳放在 <i>R</i><sub>⊙</sub> = 8.15 kpc、<i>z</i><sub>⊙</sub> = 0。视线方向 (l, b)
上的距离 <i>d</i> 对应银心坐标：</p>
<div class="eq">
r<sub>xy</sub> = d cos b，　r = √(R<sub>⊙</sub><sup>2</sup> + r<sub>xy</sub><sup>2</sup> − 2 R<sub>⊙</sub> r<sub>xy</sub> cos l)，　z = d sin b
</div>
<div class="eq">
N<sub>H,k</sub>(l, b) = ∫<sub>bin k</sub> n<sub>H</sub>(r, z) d<i>s</i>
</div>
<p>距离网格近处 5 pc 一步（0–1 kpc，分辨 H<sub>2</sub> 的 50 pc 薄盘），远处 50 pc 一步
（到 30 kpc）。柱密度按 0.5 kpc 分 bin 存储：0–25 kpc 共 50 个 bin，25–30 kpc 一个 bin，共 51 个。
这样做的原因是吸收立方体是按 0.5 kpc 距离节点给出的（见下一步）。</p>

<div class="fig">
<img src="hi_column_density_skymap.png" style="width:74%">
<div class="cap">图 3　由该气体模型积出的全天 HI 柱密度（<i>g</i> = 0，光滑先验）。
银心方向约 4×10<sup>22</sup>、银极约 2.5×10<sup>20</sup> cm<sup>−2</sup>。</div>
</div>

<h2>5　第四步：伽马吸收</h2>

<p>高能伽马在星际辐射场中会产生 e<sup>+</sup>e<sup>−</sup> 对，被吸收的存活概率是
<i>e</i><sup>−τ</sup>。这里用吸收模型文件
<span style="font-family:monospace">absorption_map.fits</span> 给出的四维量
<i>e</i><sup>−τ</sup>(<i>l</i>, <i>b</i>, <i>d</i>, <i>E</i><sub>γ</sub>)：</p>

<ul>
<li>l：0–360°，步长 2°；b：±15°，步长 0.5°；</li>
<li>d：0–25 kpc，步长 0.5 kpc（51 个节点）；</li>
<li>E<sub>γ</sub>：0.1–10<sup>7</sup> TeV，81 个对数点。</li>
</ul>

<p>对每个 0.5 kpc 气体 bin，用相邻距离节点上的存活概率取平均；第 51 个 bin（25–30 kpc）
沿用 <i>d</i> = 25 kpc 的值。于是</p>

<div class="eq big">
N<sub>eff</sub>(<i>E</i><sub>γ</sub>, l, b) = Σ<sub>k=0</sub><sup>50</sup>
N<sub>H,k</sub>(l, b) · e<sup>−τ<sub>k</sub>(l, b, <i>E</i><sub>γ</sub>)</sup>
</div>

<p>细节处理：文件里 <i>d</i> = 0 的切片为 NaN（原程序未输出），按
<i>e</i><sup>−τ</sup> = 1 处理；|b| &gt; 15° 没有数据，用最近的 b = ±15° 值近似。
吸收主要影响高能端和银心方向：以 Inner Galaxy 为例，1 TeV 时吸收几乎可忽略，
100 TeV 时下降约 9%，1 PeV 时下降约 33%。</p>

<h2>6　第五步：天区平均、单位与最终曲线</h2>

<p>得到 I(<i>E</i><sub>γ</sub>, l, b) 之后，按不同天区做立体角加权平均。权重为</p>
<div class="eq">
w(l, b) ∝ cos b · Δb
</div>
<p>（l 方向是均匀的 2° 网格，权重相同，故略去）。天区定义：</p>

<table>
<tr><th>名称</th><th>定义</th></tr>
<tr><td>全天平均</td><td>所有 (l, b)</td></tr>
<tr><td>银道面平均</td><td>|b| ≤ 5°</td></tr>
<tr><td>银心方向</td><td>l = 0°, b = 0°（单点）</td></tr>
<tr><td>Inner Galaxy</td><td>10° ≤ l ≤ 125°, |b| ≤ 5°</td></tr>
<tr><td>Outer Galaxy</td><td>125° &lt; l ≤ 235°, |b| ≤ 5°</td></tr>
</table>

<p>（论文里 Inner 的下边界是 15°，本工作按要求用 10°。）最后把
I [cm<sup>−2</sup> s<sup>−1</sup> sr<sup>−1</sup> GeV<sup>−1</sup>] 换算成
<i>E</i><sup>2</sup>d<i>N</i>/d<i>E</i> [TeV cm<sup>−2</sup> s<sup>−1</sup> sr<sup>−1</sup>]：</p>

<div class="eq big">
<i>E</i><sup>2</sup>d<i>N</i>/d<i>E</i> = <i>E</i><sub>TeV</sub><sup>2</sup> × I × 10<sup>3</sup>
</div>

<p>其中 10<sup>3</sup> 来自 d<i>N</i>/d<i>E</i><sub>TeV</sub> = 10<sup>3</sup> d<i>N</i>/d<i>E</i><sub>GeV</sub>。
这就是最终曲线（CSV 中的 <span style="font-family:monospace">E2_*</span> 列）。</p>

<h2 id="results">7　结果</h2>

<p>默认设置（<span style="font-family:monospace">--gas soding</span>，含吸收）下的典型数值，
单位 TeV cm<sup>−2</sup> s<sup>−1</sup> sr<sup>−1</sup>：</p>

<table>
<tr><th>E<sub>γ</sub> [TeV]</th><th>Inner, |b|≤5°</th><th>Outer, |b|≤5°</th><th>全天平均</th><th>银心方向</th></tr>
<tr><td>1</td><td>2.03×10<sup>−10</sup></td><td>8.64×10<sup>−11</sup></td><td>3.05×10<sup>−11</sup></td><td>1.47×10<sup>−9</sup></td></tr>
<tr><td>100</td><td>9.24×10<sup>−12</sup></td><td>4.23×10<sup>−12</sup></td><td>1.45×10<sup>−12</sup></td><td>5.53×10<sup>−11</sup></td></tr>
<tr><td>10<sup>3</sup></td><td>6.90×10<sup>−13</sup></td><td>3.55×10<sup>−13</sup></td><td>1.25×10<sup>−13</sup></td><td>2.99×10<sup>−12</sup></td></tr>
<tr><td>10<sup>4</sup></td><td>6.95×10<sup>−14</sup></td><td>3.42×10<sup>−14</sup></td><td>1.21×10<sup>−14</sup></td><td>3.42×10<sup>−13</sup></td></tr>
<tr><td>10<sup>5</sup></td><td>7.14×10<sup>−15</sup></td><td>3.18×10<sup>−15</sup></td><td>1.12×10<sup>−15</sup></td><td>4.64×10<sup>−14</sup></td></tr>
<tr><td>10<sup>6</sup></td><td>4.24×10<sup>−17</sup></td><td>1.83×10<sup>−17</sup></td><td>6.44×10<sup>−18</sup></td><td>3.00×10<sup>−16</sup></td></tr>
</table>

<div class="fig">
<img src="diffuse_gamma_spectrum_gsf_ism.png" style="width:100%">
<div class="cap">图 4　默认设置下的最终弥散伽马谱（实线含吸收，虚线无吸收）。红：|b|≤5°；
蓝：全天平均；黑点线：银心方向；点划线为用户提供的 Inner/Outer 参考模型；
黑圆点/灰方块为 DGE 1 年/10 年灵敏度（仅作参考，不参与计算）。</div>
</div>

<div class="fig">
<img src="diffuse_gamma_inner_outer_gsf_ism.png" style="width:92%">
<div class="cap">图 5　按天区划分的 Inner / Outer Galaxy 谱与参考模型的对比（|b| ≤ 5° 平均）。</div>
</div>

<h2>8　假设、限制与复现</h2>

<ul>
<li><b>均匀宇宙线</b>：各方向都用本地 GSF 谱，没有 CR 传播/梯度。这是计算简单且可与气体柱密度直接相乘的原因，也是与自洽传播模型的主要差异。</li>
<li><b>气体</b>：默认 Söding 先验（<i>g</i> = 0），光滑轴对称；真实云团结构需要 Zenodo 的推断场 <i>e</i><sup>g</sup>。
<span style="font-family:monospace">--gas galprop</span> 则改用 GALPROP 的 nH.cc 解析模型（含可选 nHII）。</li>
<li><b>只算强子 pp</b>：没有逆康普顿、同步辐射等轻子成分，也没有次级核的贡献。</li>
<li><b>靶核近似</b>：CNO 用 C-p、MgAlSi 用 Al-p；均以氢为靶。</li>
<li><b>GSF 膝</b>：原始 GSF 谱无 PeV 膝（含延伸到 EeV 的硬成分）；需要时用 <span style="font-family:monospace">--ecut-pev X</span>。</li>
<li><b>吸收</b>：采用 absorption_map.fits 的 <i>e</i><sup>−τ</sup>；|b| &gt; 15° 用 ±15° 近似。</li>
<li><b>能量范围</b>：输出由吸收文件的 81 点决定（0.1–10<sup>7</sup> TeV），图示范围 100–10<sup>4</sup> TeV。</li>
</ul>

<p>复现命令（lhaaso 环境，numpy/scipy/matplotlib/aafragpy/astropy 已在 ./pylibs）：</p>
<div class="formula">
PYTHONPATH=./pylibs /sharegp/home/zhanglei/conda_envs/lhaaso/bin/python \
　calc_diffuse_gamma_gsf_ism.py --gas soding
</div>

<p>输出：<span style="font-family:monospace">diffuse_gamma_spectrum_gsf_ism{,_galprop,_galprop_nohii,_ecutXpev}.csv/.png/.pdf</span>
以及 <span style="font-family:monospace">diffuse_gamma_inner_outer_gsf_ism*.png/.pdf</span>。
CSV 列包括 N<sub>H</sub>、I、E<sup>2</sup>d<i>N</i>/d<i>E</i>（含/不含吸收）、各天区与参考模型。</p>

<h2>附录　主要符号</h2>
<table>
<tr><th>符号</th><th>含义</th><th>单位</th></tr>
<tr><td>f<sub>0</sub>, J<sub>i</sub></td><td>GSF 的 E<sup>2</sup>dN/dE；换成 dN/dE 后的微分通量</td><td>GeV m<sup>−2</sup>s<sup>−1</sup>sr<sup>−1</sup>；cm<sup>−2</sup>s<sup>−1</sup>sr<sup>−1</sup>GeV<sup>−1</sup></td></tr>
<tr><td>σ<sub>i</sub>(E<sub>p</sub>, E<sub>γ</sub>)</td><td>AAfrag 的 pp 微分截面 dσ/dE<sub>γ</sub></td><td>cm<sup>2</sup> GeV<sup>−1</sup></td></tr>
<tr><td>ξ(E<sub>γ</sub>)</td><td>单位氢靶核的伽马产生率</td><td>s<sup>−1</sup>sr<sup>−1</sup>GeV<sup>−1</sup></td></tr>
<tr><td>n<sub>HI</sub>, n<sub>H<sub>2</sub></sub>, n<sub>H</sub></td><td>原子氢、分子氢、总靶氢核数密度</td><td>cm<sup>−3</sup></td></tr>
<tr><td>N<sub>H,k</sub>, N<sub>eff</sub></td><td>第 k 个距离 bin 的柱密度；含吸收后的有效柱密度</td><td>cm<sup>−2</sup></td></tr>
<tr><td>τ<sub>k</sub>(l,b,E<sub>γ</sub>)</td><td>第 k 个 bin 的光深，e<sup>−τ</sup> 为存活概率</td><td>无量纲</td></tr>
<tr><td>I(E<sub>γ</sub>,l,b)</td><td>弥散伽马比强度</td><td>cm<sup>−2</sup>s<sup>−1</sup>sr<sup>−1</sup>GeV<sup>−1</sup></td></tr>
<tr><td>g(r,z)</td><td>气体密度的对数涨落场（本计算取 0）</td><td>无量纲</td></tr>
</table>
"""


def build_pdf(pdf_path):
    from weasyprint import HTML
    html = ("<!DOCTYPE html><html><head><meta charset='utf-8'>"
            "<style>" + CSS + "</style></head><body>"
            + HTML_BODY + "</body></html>")
    HTML(string=html, base_url=HERE).write_pdf(pdf_path)
    print(f"wrote {os.path.basename(pdf_path)}")


def main():
    make_diagram(os.path.join(HERE, "fig_pipeline.png"))
    build_pdf(os.path.join(HERE, "gsf_to_diffuse_gamma_pipeline.pdf"))


if __name__ == "__main__":
    main()
