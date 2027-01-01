#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build a 16:9 overview deck for the whole DGE-diffuse-gamma repository.

Output: DGE_diffuse_gamma_overview.pptx (repo root)
Requires: python-pptx, Pillow
"""
from pathlib import Path

from PIL import Image
from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
OUT = ROOT / "DGE_diffuse_gamma_overview.pptx"

# ---------------------------------------------------------------- design ----
INK = RGBColor(0x19, 0x19, 0x19)
BODY = RGBColor(0x3A, 0x3A, 0x3A)
MUTED = RGBColor(0x6B, 0x6B, 0x6B)
BLUE = RGBColor(0x25, 0x7D, 0xE0)
ORANGE = RGBColor(0xF4, 0x72, 0x30)
AQUA = RGBColor(0x00, 0xB8, 0x94)
RED = RGBColor(0xEC, 0x46, 0x47)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
CARD = RGBColor(0xF2, 0xF5, 0xF9)
CARD_BLUE = RGBColor(0xEA, 0xF2, 0xFD)
LINE = RGBColor(0xD9, 0xDE, 0xE5)
PALE = RGBColor(0xF7, 0xF8, 0xFA)

CN_FONT = "Microsoft YaHei"
LAT_FONT = "Arial"
MONO_FONT = "Consolas"

SLIDE_W, SLIDE_H = 13.333, 7.5
MARGIN = 0.62

prs = Presentation()
prs.slide_width = Inches(SLIDE_W)
prs.slide_height = Inches(SLIDE_H)
BLANK = prs.slide_layouts[6]


# --------------------------------------------------------------- helpers ----
def set_run(run, text, size=15, bold=False, color=BODY, italic=False,
            font=CN_FONT, latin=LAT_FONT):
    run.text = text
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.italic = italic
    run.font.color.rgb = color
    run.font.name = latin
    rPr = run._r.get_or_add_rPr()
    latin_el = rPr.find(qn("a:latin"))
    ea = rPr.find(qn("a:ea"))
    if ea is None:
        ea = etree.SubElement(rPr, qn("a:ea"))
        if latin_el is not None:
            latin_el.addnext(ea)
    ea.set("typeface", font)


def add_box(slide, x, y, w, h, fill=None, line=None, rounded=False,
            line_w=0.9):
    shape_type = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
    shp = slide.shapes.add_shape(shape_type, Inches(x), Inches(y),
                                 Inches(w), Inches(h))
    if rounded:
        try:
            shp.adjustments[0] = 0.06
        except Exception:
            pass
    if fill is None:
        shp.fill.background()
    else:
        shp.fill.solid()
        shp.fill.fore_color.rgb = fill
    if line is None:
        shp.line.fill.background()
    else:
        shp.line.color.rgb = line
        shp.line.width = Pt(line_w)
    shp.shadow.inherit = False
    return shp


def txbox(slide, x, y, w, h):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = 0
    tf.margin_right = 0
    tf.margin_top = 0
    tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.TOP
    return tf


def para(tf, text, size=15, bold=False, color=BODY, first=False,
         before=0, after=7, align=PP_ALIGN.LEFT, italic=False,
         font=CN_FONT, latin=LAT_FONT, line=1.06):
    p = tf.paragraphs[0] if first else tf.add_paragraph()
    p.alignment = align
    p.line_spacing = line
    p.space_before = Pt(before)
    p.space_after = Pt(after)
    set_run(p.add_run(), text, size, bold, color, italic, font, latin)
    return p


def bullets(tf, items, size=15, color=BODY, marker="•", first=True,
            after=8, line=1.06, indent="  "):
    """items: list of str or (str, level)."""
    n = 0
    for item in items:
        if isinstance(item, tuple):
            text, lvl = item
        else:
            text, lvl = item, 0
        prefix = (indent * lvl) + (marker + " ") if marker else (indent * lvl)
        para(tf, prefix + text, size=size, color=color,
             first=(first and n == 0), after=after, line=line)
        n += 1


def header(slide, kicker, title):
    tf = txbox(slide, MARGIN, 0.22, 11.6, 0.28)
    para(tf, kicker.upper(), size=10.5, bold=True, color=BLUE, first=True,
         after=0)
    tf2 = txbox(slide, MARGIN, 0.50, 12.1, 0.62)
    para(tf2, title, size=25, bold=True, color=INK, first=True, after=0)
    add_box(slide, MARGIN, 1.15, 0.72, 0.055, fill=BLUE)
    add_box(slide, MARGIN + 0.72, 1.165, 11.38, 0.012, fill=LINE)


def footer(slide, num):
    tf = txbox(slide, MARGIN, 7.12, 8.0, 0.22)
    para(tf, "GSF 宇宙线谱 → 弥散伽马吸收谱  ·  DGE-diffuse-gamma",
         size=9, color=MUTED, first=True, after=0)
    tf2 = txbox(slide, 12.0, 7.12, 0.72, 0.22)
    para(tf2, str(num), size=9, color=MUTED, first=True, after=0,
         align=PP_ALIGN.RIGHT)


def image(slide, name, x, y, w, h, caption=None):
    path = FIG / name
    iw, ih = Image.open(path).size
    ar = iw / ih
    if w / h > ar:
        hh = h
        ww = h * ar
    else:
        ww = w
        hh = w / ar
    left = x + (w - ww) / 2
    top = y + (h - hh) / 2
    pic = slide.shapes.add_picture(str(path), Inches(left), Inches(top),
                                   Inches(ww), Inches(hh))
    pic.line.color.rgb = LINE
    pic.line.width = Pt(0.6)
    if caption:
        tf = txbox(slide, x, y + h + 0.04, w, 0.24)
        para(tf, caption, size=9.5, color=MUTED, first=True, after=0,
             align=PP_ALIGN.CENTER)
    return pic


def notes(slide, text):
    slide.notes_slide.notes_text_frame.text = text


def table(slide, x, y, w, h, rows, widths=None, header_row=True,
          size=11.5, first_col_bold=False):
    shape = slide.shapes.add_table(len(rows), len(rows[0]), Inches(x),
                                   Inches(y), Inches(w), Inches(h))
    tbl = shape.table
    if widths:
        for i, cw in enumerate(widths):
            tbl.columns[i].width = Inches(cw)
    for r, row in enumerate(rows):
        for c, val in enumerate(row):
            cell = tbl.cell(r, c)
            cell.margin_left = Inches(0.10)
            cell.margin_right = Inches(0.08)
            cell.margin_top = Inches(0.03)
            cell.margin_bottom = Inches(0.03)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.fill.solid()
            if r == 0 and header_row:
                cell.fill.fore_color.rgb = INK
                color, bold = WHITE, True
            else:
                cell.fill.fore_color.rgb = WHITE if r % 2 else PALE
                color = INK if (c == 0 and first_col_bold) else BODY
                bold = (c == 0 and first_col_bold)
            tf = cell.text_frame
            tf.word_wrap = True
            p = tf.paragraphs[0]
            p.space_before = Pt(0)
            p.space_after = Pt(0)
            p.alignment = PP_ALIGN.LEFT if c == 0 else PP_ALIGN.CENTER
            set_run(p.add_run(), val, size=size, bold=bold, color=color)
    return tbl


def formula_strip(slide, x, y, w, h, text, size=14):
    add_box(slide, x, y, w, h, fill=CARD_BLUE, rounded=True, line=None)
    tf = txbox(slide, x + 0.22, y + 0.10, w - 0.44, h - 0.20)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    para(tf, text, size=size, color=RGBColor(0x14, 0x4A, 0x8C), first=True,
         after=0, align=PP_ALIGN.CENTER, line=1.0)


# ---------------------------------------------------------------- slides ----
def slide_title():
    s = prs.slides.add_slide(BLANK)
    add_box(s, 0, 0, SLIDE_W, 0.14, fill=BLUE)
    tf = txbox(s, 0.9, 0.85, 10.0, 0.3)
    para(tf, "DGE  ·  DIFFUSE GAMMA  ·  2026", size=11, bold=True,
         color=BLUE, first=True, after=0)
    tf = txbox(s, 0.9, 1.95, 11.6, 1.55)
    para(tf, "从宇宙线谱到弥散伽马吸收谱", size=38, bold=True,
         color=INK, first=True, after=0, line=1.0)
    tf = txbox(s, 0.9, 3.62, 10.9, 0.9)
    para(tf, "GSF 五成分宇宙线  +  AAfrag X-p 截面  +  Söding 气体模型  "
             "+  e⁻τ 吸收", size=17, color=MUTED, first=True, after=0,
         line=1.15)
    add_box(s, 0.9, 4.62, 2.2, 0.045, fill=BLUE)
    tf = txbox(s, 0.9, 4.88, 11.4, 0.9)
    para(tf, "仓库：/sharegp/home/zhanglei/MPA/DGE", size=12.5,
         color=BODY, first=True, after=4)
    para(tf, "2026-12-14  ·  README 完整推导 + scripts / figures / data",
         size=11.5, color=MUTED)
    notes(s, "总览：这个仓库把 GSF 宇宙线谱一步步推成弥散伽马吸收谱，"
             "包含完整推导、20 个脚本、18 张图和 6 个 CSV。")
    return s


def slide_goal(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "01 / 目标与产物", "这个仓库做了什么")
    tf = txbox(s, MARGIN, 1.48, 6.0, 4.9)
    bullets(tf, [
        ("目标：从 GSF 宇宙线谱出发，推导 0.1 TeV–10 PeV 的弥散伽马谱。"),
        ("最终量：E²dN/dE  [TeV cm⁻² s⁻¹ sr⁻¹]。"),
        ("四条基本假设：均匀宇宙线；仅强子过程（p-p）；光学薄；"
         "伽马吸收单独乘 e⁻τ。"),
        ("靶核：n_H = n_HI + 2n_H2；视线积分为柱密度 N_H。"),
        ("输出：18 张 PNG/PDF 图、6 个 CSV、20 个脚本。"),
        ("README 364 行：符号表、单位检查、一条总公式、数值核对。"),
    ], size=14.5, after=10)
    cards = [
        (6.95, 1.52, "输入", "GSF 五成分谱\nAAfrag p-p / X-p 截面", BLUE),
        (10.12, 1.52, "几何", "Söding g=0 气体\nabsorption_map.fits", AQUA),
        (6.95, 3.62, "产物", "figures/  18 张图\ndata/  6 个 CSV", ORANGE),
        (10.12, 3.62, "复现", "scripts/  20 个脚本\nREADME 推导 + docs PDF", RED),
    ]
    for x, y, title, body, color in cards:
        add_box(s, x, y, 2.95, 1.72, fill=CARD, rounded=True, line=LINE)
        add_box(s, x, y, 0.07, 1.72, fill=color)
        tf = txbox(s, x + 0.22, y + 0.20, 2.55, 0.3)
        para(tf, title, size=13, bold=True, color=color, first=True, after=0)
        tf = txbox(s, x + 0.22, y + 0.62, 2.55, 0.95)
        para(tf, body, size=11.5, color=BODY, first=True, after=0, line=1.2)
    tf = txbox(s, MARGIN, 6.30, 12.0, 0.5)
    para(tf, "推导主线：f₀ → J → ξ → N_H → N_eff → I → E²dN/dE",
         size=12.5, bold=True, color=BLUE, first=True, after=0)
    footer(s, num)
    notes(s, "先给全貌：最终量、四条假设、仓库的输入/几何/产物/复现。")
    return s


def slide_pipeline(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "02 / 计算链路", "七步：从 GSF 谱到弥散伽马谱")
    image(s, "fig_pipeline.png", 0.62, 1.42, 12.10, 4.30)
    formula_strip(s, 0.62, 5.92, 12.10, 0.82,
                  "ξ_i(Eγ) = ∫ J_i dσ_i/dEγ dEp      →      "
                  "I = ξ N_eff      →      E²dN/dE = E²_TeV × 10³ · ξ N_eff",
                  size=13.5)
    footer(s, num)
    notes(s, "七步链路：GSF 谱 → 微分通量 → 截面 → 单靶产率 → 柱密度 → "
             "吸收 → 最终谱。")
    return s


def slide_gsf(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "03 / 输入谱", "GSF 五成分宇宙线谱")
    tf = txbox(s, MARGIN, 1.48, 4.75, 4.7)
    bullets(tf, [
        ("GSF 给出能量加权谱 f₀(E) = E²dN/dE  [GeV m⁻² s⁻¹ sr⁻¹]。"),
        ("化为微分通量：J_i = f₀/E² × 10⁻⁴  [cm⁻² s⁻¹ sr⁻¹ GeV⁻¹]。"),
        ("五种成分：proton / He / CNO / MgAlSi / Fe。"),
        ("E < 10 GeV 置零（截面阈值与数值处理）。"),
        ("f₀(1 TeV)=82.9，f₀(100 TeV)=3.69 GeV m⁻² s⁻¹ sr⁻¹。"),
        ("GSF 质子谱含一个延伸到 ~EeV 的硬成分，因此 PeV 处没有明显膝。"),
    ], size=14, after=9)
    image(s, "gsf_proton_spectrum.png", 5.62, 1.40, 7.10, 4.85,
          "GSF 质子谱：10³–10⁸ GeV")
    footer(s, num)
    notes(s, "输入是 GSF 的五组成分谱；注意 f0 是 E²dN/dE，换成 J 要除以 "
             "E² 并换算面积。")
    return s


def slide_lhaaso(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "04 / 输入谱对照", "GSF 与 LHAASO 质子谱")
    tf = txbox(s, MARGIN, 1.48, 4.75, 4.8)
    bullets(tf, [
        ("LHAASO 质子谱点由文献图数字化，能段 177–11200 TeV。"),
        ("GSF 曲线在 10²–10⁴ TeV 与测量点基本重合，偏差约 10–20%。"),
        ("数字化本身有百分之几误差，这里只用于形状对照。"),
        ("最新五成分图中：右轴同时给出质子谱曲线与 LHAASO 点。"),
        ("意义：确认输入的质子谱与现有 PeVatron 区测量一致。"),
    ], size=14, after=10)
    image(s, "proton_spectrum_lhaaso.png", 5.55, 1.40, 7.20, 4.85,
          "GSF 曲线 vs LHAASO 测量点（TeV 单位）")
    footer(s, num)
    notes(s, "GSF 质子谱与 LHAASO 数字化点在 10²–10⁴ TeV 吻合，"
             "说明输入谱可靠。")
    return s


def slide_cross(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "05 / 输入截面", "AAfrag p-p 微分截面")
    tf = txbox(s, MARGIN, 1.48, 4.55, 4.6)
    bullets(tf, [
        ("AAfrag / aafragpy 2.0.4 给出 dσ/dEγ，单位 mb GeV⁻¹。"),
        ("换算：×10⁻²⁷ → cm² GeV⁻¹。"),
        ("截面已对伽马出射角积分，本身不含 sr⁻¹；sr⁻¹ 来自 J_i。"),
        ("成分 ↔ 截面：p-p、He-p、C-p、Al-p、Fe-p。"),
        ("E_p 网格：1–10¹¹ GeV，320 个对数点。"),
        ("吸收能段：0.1–10⁷ TeV（81 个能量点）；发射率图另用 241 点。"),
    ], size=14, after=9)
    image(s, "aafrag_pp_cross_section.png", 5.30, 1.40, 7.45, 4.85,
          "pp → γ 微分截面 vs Eγ（不同 Ep）")
    footer(s, num)
    notes(s, "截面用 AAfrag；注意单位 mb/GeV 乘 1e-27，且截面已角度积分。")
    return s


def slide_xi_proton(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "06 / 单靶发射率", "质子：每氢靶核的伽马产生率")
    formula_strip(s, MARGIN, 1.42, 12.10, 0.62,
                  "ξ_p(Eγ) = ∫ J_p(Ep) · dσ_pp/dEγ (Ep,Eγ) · dEp"
                  "        [s⁻¹ sr⁻¹ TeV⁻¹ per H]", size=14)
    tf = txbox(s, MARGIN, 2.20, 4.65, 3.9)
    bullets(tf, [
        ("均匀宇宙线假设下 ξ 与位置无关，可从视线积分中提出。"),
        ("质子值：1 TeV → 1.06×10⁻³²；1 PeV → 7.04×10⁻⁴¹。"),
        ("左图：微分率 dN/dEγ；右图：能量加权率 Eγ²dN/dEγ。"),
        ("这是“单靶”量，尚未乘气体柱密度、也尚未加吸收。"),
    ], size=13.5, after=9)
    image(s, "gamma_emission_rate_proton.png", 5.28, 2.20, 7.50, 3.95,
          "per H atom，无吸收")
    footer(s, num)
    notes(s, "ξ 是每 H 靶核的产生率；质子 1 TeV 约 1e-32。")
    return s


def slide_xi_comp(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "07 / 单靶发射率", "五成分：质子主导，氦约占三成")
    image(s, "gamma_emission_rate_components.png", 0.72, 1.32, 11.90, 4.78,
          "各成分 per-H 发射率；右轴为质子谱（GSF 曲线 + LHAASO 点）")
    tf = txbox(s, MARGIN, 6.42, 12.0, 0.55)
    bullets(tf, [
        ("1 TeV 占比：p 60% · He 29% · CNO 8% · MgAlSi 3% · Fe 1%；"
         "10⁴–10⁵ TeV 以上重成分因 GSF 高能截断迅速归零。"),
    ], size=12.5, after=0, marker="—")
    footer(s, num)
    notes(s, "五成分单靶发射率：质子约 60%，氦约 29%；重成分在高能端"
             "因 GSF 谱截断快速下降。右轴叠加 GSF 质子谱与 LHAASO 点。")
    return s


def slide_gas(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "08 / 几何", "Söding 气体模型与视线柱密度")
    image(s, "gas_column_density_maps.png", 0.95, 1.32, 11.45, 4.38,
          "HI 与 H₂ 的视线柱密度天图（|b| ≤ 5° 带内最亮）")
    tf = txbox(s, MARGIN, 6.02, 12.1, 1.0)
    bullets(tf, [
        ("Söding+2023 式 (2)–(4)，取 g=0 的轴对称先验：n_H = n_HI + 2n_H2。"),
        ("太阳处归一：N_HI = 5×10²⁰、N_H2 = 1×10²⁰ cm⁻²；"
         "A_HI=0.778、A_H2=0.376 cm⁻³。"),
        ("视线积分到 30 kpc，按 0.5 kpc 分 51 个 bin；"
         "Inner |b|≤5° 平均 N_H ≈ 1.14×10²² cm⁻²。"),
    ], size=13, after=5)
    footer(s, num)
    notes(s, "气体用 Söding g=0；nH=nHI+2nH2；柱密度沿视线积分。"
             "Inner 平均柱密度约 1.14e22 cm^-2。")
    return s


def slide_absorption(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "09 / 吸收", "伽马吸收与有效柱密度")
    tf = txbox(s, MARGIN, 1.48, 6.35, 4.6)
    bullets(tf, [
        ("吸收文件 absorption_map.fits：e⁻τ(l,b,d,E)，"
         "181×61×51×81，E=0.1–10⁷ TeV。"),
        ("视线按 0.5 kpc 分 51 个 bin；第 51 个 bin（25–30 kpc）沿用 "
         "d=25 kpc 的透过率。"),
        ("每 bin 的柱密度乘该 bin 中点的透过率：N_eff = Σ_k N_H,k e⁻τk。"),
        ("d=0 切片为 NaN → 按 e⁻τ=1；|b|>15° 用 b=±15° 近似（CMB 主导）。"),
        ("量纲：乘的是透过率 e⁻τ，不是吸收系数 κ=dτ/ds。"),
    ], size=13.5, after=9)
    add_box(s, 7.05, 1.52, 5.65, 2.05, fill=CARD, rounded=True, line=LINE)
    tf = txbox(s, 7.30, 1.72, 5.15, 1.65)
    para(tf, "有效柱密度", size=12, bold=True, color=BLUE, first=True,
         after=8)
    para(tf, "N_eff(Eγ,l,b) = Σ_k N_H,k(l,b) e⁻τk(l,b,Eγ)",
         size=15, bold=True, color=INK, after=8)
    para(tf, "I_p^abs = ξ_p · N_eff", size=15, bold=True, color=INK, after=0)
    add_box(s, 7.05, 3.85, 5.65, 1.95, fill=CARD_BLUE, rounded=True,
            line=None)
    tf = txbox(s, 7.30, 4.02, 5.15, 1.62)
    para(tf, "能段依赖", size=12, bold=True, color=BLUE, first=True,
         after=8)
    para(tf, "1 TeV：吸收可忽略，⟨e⁻τ⟩ ≈ 1", size=13.5, color=BODY,
         after=5)
    para(tf, "1 PeV：⟨e⁻τ⟩ ≈ 0.67（Inner）", size=13.5, color=BODY,
         after=5)
    para(tf, "高能端误差最大的是银心方向。", size=12, color=MUTED, after=0)
    footer(s, num)
    notes(s, "吸收不是 κ，而是透过率 e^-tau；按 0.5 kpc bin 乘。"
             "1 TeV 可忽略，PeV 约 0.67。")
    return s


def slide_final_abs(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "10 / 最终谱", "质子 Inner Galaxy：含吸收 vs 模型 / 灵敏度")
    tf = txbox(s, MARGIN, 1.48, 4.55, 4.9)
    bullets(tf, [
        ("最终公式：E²dN/dE = E²_TeV × 10³ · ξ N_eff。"),
        ("蓝色实线：Inner 含吸收；蓝色虚线：不含吸收。"),
        ("绿色点划：Inner 模型 φ₀=1.00×10⁻¹⁴、α=−2.99、E₀=50 TeV。"),
        ("红色实线：MPA 3 yr / 10 yr 灵敏度（5σ，仅高能 6 个 bin）。"),
        ("为对齐模型，质子谱整体 ×1.76（图中左下标注）。"),
        ("数值（未乘 1.76）：1 TeV → 1.21×10⁻¹⁰；"
         "1 PeV → 5.38×10⁻¹³ [TeV cm⁻² s⁻¹ sr⁻¹]。"),
    ], size=13.2, after=8)
    image(s, "gamma_spectrum_proton_inner_outer_abs.png", 5.18, 1.42,
          7.70, 4.95, "Inner (10°–125°, |b|≤5°)，含 e⁻τ")
    footer(s, num)
    notes(s, "质子 Inner 含吸收谱；虚线是无吸收对照；绿线是 Inner 模型；"
             "红粗线是 3/10 yr 灵敏度。")
    return s


def slide_final_noabs(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "11 / 最终谱", "Inner / Outer：无吸收对照")
    tf = txbox(s, MARGIN, 1.48, 4.55, 4.9)
    bullets(tf, [
        ("无吸收时 I = ξ_p N_H，天区差异只由柱密度造成。"),
        ("Inner：10°≤l≤125°；Outer：125°<l≤235°；均 |b|≤5°。"),
        ("Inner 柱密度更大，整条谱明显高于 Outer。"),
        ("吸收只在 ~10³ TeV 以上开始明显，PeV 端下压约三分之一。"),
        ("与观测比较时需使用同一 ROI、同一源掩模。"),
        ("Ω_ROI ≈ 0.35 sr（Inner）、0.34 sr（Outer）。"),
    ], size=13.2, after=9)
    image(s, "gamma_spectrum_proton_inner_outer_noabs.png", 5.18, 1.42,
          7.70, 4.95, "质子谱，瞬发发射，无 e⁻τ")
    footer(s, num)
    notes(s, "无吸收对照：Inner 高于 Outer；吸收只在最高能段重要。")
    return s


def slide_numbers(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "12 / 结果", "关键数值一览（Inner，|b|≤5°）")
    rows = [
        ["量", "1 TeV", "1 PeV"],
        ["ξ_p [s⁻¹ sr⁻¹ TeV⁻¹ per H]", "1.06×10⁻³²", "7.04×10⁻⁴¹"],
        ["⟨N_H⟩ [cm⁻²]", "1.14×10²²", "1.14×10²²"],
        ["⟨e⁻τ⟩", "≈ 1", "≈ 0.67"],
        ["I_p [cm⁻² s⁻¹ sr⁻¹ TeV⁻¹]", "1.21×10⁻¹⁰", "5.38×10⁻¹⁹"],
        ["E²dN/dE [TeV cm⁻² s⁻¹ sr⁻¹]", "1.21×10⁻¹⁰", "5.38×10⁻¹³"],
    ]
    table(s, MARGIN, 1.52, 7.55, 3.55, rows, widths=[3.55, 2.0, 2.0],
          size=11.5, first_col_bold=True)
    add_box(s, 8.55, 1.52, 4.15, 3.55, fill=CARD, rounded=True, line=LINE)
    tf = txbox(s, 8.80, 1.72, 3.65, 3.15)
    para(tf, "全成分（1 TeV Inner）", size=12, bold=True, color=BLUE,
         first=True, after=10)
    para(tf, "E²dN/dE = 2.03×10⁻¹⁰", size=16, bold=True, color=INK, after=12)
    para(tf, "成分占比", size=12, bold=True, color=BLUE, after=6)
    bullets(tf, [
        ("质子 ≈ 60%"),
        ("氦 ≈ 29%"),
        ("CNO ≈ 8%"),
        ("MgAlSi + Fe ≈ 4%"),
    ], size=12.5, after=3, first=False)
    tf = txbox(s, MARGIN, 5.35, 12.1, 1.3)
    bullets(tf, [
        ("表中为主计算原始输出（未缩放）；最终图中质子谱再 ×1.76 对齐模型。"),
        ("核对：2.03×10⁻¹⁰ × 0.60 ≈ 1.21×10⁻¹⁰，与质子单独计算一致；"
         "ξ_tot 与 gamma_emission_rate_total.csv 逐点一致。"),
    ], size=12.5, after=5)
    footer(s, num)
    notes(s, "关键数值：ξ、柱密度、透过率、强度；全成分 1 TeV 2.03e-10，"
             "质子约 60%。")
    return s


def slide_limits(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "13 / 假设与限制", "哪些地方不能过度解读")
    add_box(s, MARGIN, 1.48, 5.95, 4.65, fill=CARD, rounded=True, line=LINE)
    tf = txbox(s, 0.88, 1.68, 5.45, 4.3)
    para(tf, "物理假设", size=13, bold=True, color=BLUE, first=True, after=9)
    bullets(tf, [
        ("均匀宇宙线：各处都用同一本地 GSF 谱，无传播/梯度。"),
        ("只有 p-p / X-p 强子过程，不含轻子过程。"),
        ("靶核近似：CNO 用 C-p、MgAlSi 用 Al-p，靶为氢。"),
        ("光学薄：宇宙线在气体中不衰减。"),
        ("GSF 谱含 EeV 硬成分，PeV 处不会自然出现膝。"),
    ], size=12.5, after=7, first=False)
    add_box(s, 6.83, 1.48, 5.88, 4.65, fill=CARD, rounded=True, line=LINE)
    tf = txbox(s, 7.08, 1.68, 5.38, 4.3)
    para(tf, "数值与建模", size=13, bold=True, color=ORANGE, first=True,
         after=9)
    bullets(tf, [
        ("气体：Söding g=0 光滑轴对称先验，未含小尺度结构。"),
        ("吸收：0.5 kpc 分 bin、中点透过率；银心高能端误差最大。"),
        ("|b|>15° 无吸收数据，用 b=±15° 近似。"),
        ("能量范围由吸收文件 81 个点决定（0.1–10⁷ TeV）。"),
        ("ROI 只做 cos b 加权，没有源掩模。"),
    ], size=12.5, after=7, first=False)
    tf = txbox(s, MARGIN, 6.38, 12.1, 0.5)
    para(tf, "若宇宙线有梯度：必须写 ∫ ξ(x) n_H(x) e⁻τ ds，不能把 ξ 提出积分号。",
         size=12, bold=True, color=RED, first=True, after=0)
    footer(s, num)
    notes(s, "限制：均匀 CR、仅强子、靶核近似、气体光滑、吸收分 bin、"
             "ROI 无掩模。")
    return s


def slide_repro(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "14 / 复现", "一条命令 + 一组脚本")
    add_box(s, MARGIN, 1.48, 12.1, 0.82, fill=RGBColor(0x14, 0x18, 0x1D),
            rounded=True, line=None)
    tf = txbox(s, 0.86, 1.62, 11.6, 0.55)
    para(tf, "PYTHONPATH=./pylibs  <python3.11>  "
             "scripts/calc_diffuse_gamma_gsf_ism.py  --gas soding",
         size=12.5, color=RGBColor(0xE8, 0xEE, 0xF7), first=True, after=0,
         font=MONO_FONT, latin=MONO_FONT)
    cols = [
        (MARGIN, "计算", [
            "calc_diffuse_gamma_gsf_ism.py  —  主计算（含吸收）",
            "plot_gamma_emission_rate_proton / total / components",
            "plot_gsf_proton.py、plot_gsf_spectrum.py",
        ]),
        (4.55, "几何与吸收", [
            "plot_gas_skymap / column_maps / column_plane",
            "plot_gamma_probability_density(_tev)",
            "plot_gamma_proton_inner_outer_abs/noabs",
        ]),
        (8.42, "产物与推导", [
            "figures/  —  18 张 PNG/PDF",
            "data/  —  发射率、Inner/Outer、灵敏度 CSV",
            "README.md + docs/gsf_to_diffuse_gamma_pipeline.pdf",
        ]),
    ]
    for x, title, items in cols:
        tf = txbox(s, x, 2.62, 3.75, 3.6)
        para(tf, title, size=12.5, bold=True, color=BLUE, first=True,
             after=9)
        bullets(tf, items, size=11.2, after=7, marker="·", first=False)
    tf = txbox(s, MARGIN, 6.25, 12.1, 0.6)
    para(tf, "aafragpy 2.0.4 + astropy 依赖按 README 的 PYTHONPATH 方式加载；"
             "所有输出文件名固定，可直接覆盖复现。",
         size=11.5, color=MUTED, first=True, after=0)
    footer(s, num)
    notes(s, "复现：一条主命令；脚本按计算、几何/吸收、产物三组。")
    return s


def slide_summary(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "15 / 总结", "结论与下一步")
    tf = txbox(s, MARGIN, 1.52, 7.1, 4.7)
    items = [
        ("完整链路已建立：GSF 五成分 → AAfrag → 柱密度 → e⁻τ → 弥散谱；"
         "单位闭合、可一键复现。", "1"),
        ("单靶发射率由质子主导（约 60%），氦约 29%；重成分随能量迅速下降。",
         "2"),
        ("Inner 1 TeV：质子 1.21×10⁻¹⁰、全成分 2.03×10⁻¹⁰ "
         "TeV cm⁻² s⁻¹ sr⁻¹，与 Inner 模型同量级。", "3"),
        ("伽马吸收在 PeV 端重要（⟨e⁻τ⟩≈0.67）；3/10 yr 灵敏度可用于"
         "检验高能端预测。", "4"),
    ]
    for text, idx in items:
        para(tf, idx + "   " + text, size=14, after=14, line=1.14)
    add_box(s, 8.05, 1.55, 4.65, 3.95, fill=CARD_BLUE, rounded=True,
            line=None)
    tf = txbox(s, 8.32, 1.78, 4.1, 3.5)
    para(tf, "下一步", size=13, bold=True, color=BLUE, first=True, after=10)
    bullets(tf, [
        ("加入宇宙线空间梯度 / 传播效应。"),
        ("加入源掩模，做同 ROI 的观测对比。"),
        ("补充轻子过程与 p-A 靶核。"),
        ("用真实气体图替换光滑先验。"),
    ], size=12.5, after=8, first=False)
    tf = txbox(s, MARGIN, 6.45, 12.1, 0.45)
    para(tf, "仓库：/sharegp/home/zhanglei/MPA/DGE   ·   文档：README.md、"
             "docs/gsf_to_diffuse_gamma_pipeline.pdf",
         size=11.5, color=MUTED, first=True, after=0)
    footer(s, num)
    notes(s, "总结四条结论与四个下一步。")
    return s


def slide_appendix(num):
    s = prs.slides.add_slide(BLANK)
    header(s, "附录 / 其余产物", "补充图与数据文件")
    cells = [
        (0.62, 1.38, "gamma_probability_density.png",
         "pp→γ 能量概率密度（线性 Eγ）"),
        (4.74, 1.38, "gamma_probability_density_tev.png",
         "pp→γ 能量概率密度（TeV 端）"),
        (8.86, 1.38, "gas_column_density_plane.png",
         "银道面柱密度：HI / H₂"),
        (0.62, 3.98, "hi_column_density_skymap.png",
         "HI 柱密度全天图"),
        (4.74, 3.98, "h2_column_density_skymap.png",
         "H₂ 柱密度全天图"),
        (8.86, 3.98, "gamma_spectrum_proton_noabs.png",
         "质子谱：全天 / 银道面 / 银心"),
    ]
    for x, y, name, cap in cells:
        image(s, name, x, y, 3.82, 2.20, cap)
    tf = txbox(s, MARGIN, 6.55, 12.1, 0.5)
    para(tf, "data/：diffuse_gamma_spectrum_gsf_ism.csv、"
             "gamma_emission_rate_total.csv、gamma_emission_rate_components.csv、"
             "gamma_spectrum_proton_inner_outer_abs.csv、"
             "proton_spectrum_lhaaso.csv、dge_sensitivity_1_3_10yr.csv",
         size=10, color=MUTED, first=True, after=0, line=1.15)
    footer(s, num)
    notes(s, "附录：概率密度、柱密度平面/全天图、质子无吸收对照，以及 data "
             "目录的 6 个 CSV。")
    return s


# ------------------------------------------------------------------ build ---
slide_title()
slide_goal(2)
slide_pipeline(3)
slide_gsf(4)
slide_lhaaso(5)
slide_cross(6)
slide_xi_proton(7)
slide_xi_comp(8)
slide_gas(9)
slide_absorption(10)
slide_final_abs(11)
slide_final_noabs(12)
slide_numbers(13)
slide_limits(14)
slide_repro(15)
slide_summary(16)
slide_appendix(17)

prs.save(OUT)
print(f"wrote {OUT}  ({len(prs.slides)} slides)")
