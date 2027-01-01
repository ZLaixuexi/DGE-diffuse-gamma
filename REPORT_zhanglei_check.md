# 与 zhanglei 的弥散 γ 射线预期对比：差异溯源与代码修订

**结论**：在**输入完全一致**（Söding 气体、他的角网格、他的 `absorption_map.fits`、
BXJ 质子、×1.76/×1.69）时，我们的复现与他的 GitHub 版 CSV 吻合到 **0.999–1.008**（<1%）。
之前看到的“差异”全部来自**输入选择**与**文件版本**，不是算法错误。

---

## 1 他的代码里实际做了什么

仓库：<https://github.com/ZLaixuexi/DGE-diffuse-gamma>

| 文件 | 内容 |
|---|---|
| `scripts/calc_diffuse_gamma_gsf_ism.py` | 主流程：**5 个成分**（p、He、CNO、MgAlSi、Fe）|
| `scripts/plot_gamma_proton_inner_outer_abs.py` | inner/outer 的**质子专用**版：`xi_proton()` + 末尾乘 scale |
| `data/gamma_spectrum_proton_inner_outer_abs.csv` | 后者的输出，列名带 `_scaled` |

关键代码（`plot_gamma_proton_inner_outer_abs.py`）：

```python
# line 26-32：只取质子
def xi_proton(eg_tev):
    ...
    j = gsf_j("proton", EP)          # ← 只有 proton

# line 128-129：对齐到参考幂律模型的唯象因子
k_in  = 1.76
k_out = 1.69
```

所以这份 CSV **既不是五成分的结果，也不是未缩放的模型预测**。

---

## 2 差异逐项分解

| # | 差异 | 大小 | 性质 |
|---|---|---|---|
| 1 | 他只用**质子**（我们之前用五成分）| ×0.60 | 输入选择 |
| 2 | 末尾乘 **scale** $k_{\rm in}=1.76$、$k_{\rm out}=1.69$ | ×1.76 / ×1.69 | 唯象对齐（非模型预测）|
| 3 | 吸收模型（他的 cube 有 bug；我们现算）| 4–5% | 他的 bug |
| 4 | 质子能量网格/积分方式 | <0.1% | 可忽略 |

第 1、2 项相互部分抵消：$0.60\times1.76\approx1.06$，所以**五成分 vs 他的 scaled 质子**
看起来差不多，纯属巧合。


## 3 数值核对（`cmp_proton_same.py`，完全按他的处理）

| ROI | $E$ [TeV] | 我们×scale / 他（含吸收）| 无吸收 |
|---|---|---|---|
| Inner | 100 | **1.008** | 1.008 |
| | 1000 | **1.007** | 1.007 |
| | 10000 | **0.999** | 0.999 |
| Outer | 100 | **1.008** | 1.008 |
| | 1000 | **1.007** | 1.007 |
| | 10000 | **0.999** | 0.999 |

**无吸收列也吻合到 0.8%** → 气体柱密度与 $pp$ 截面完全一致。
含吸收同样到 0.1–0.8% → 他的 cube 被正确使用。

另：若改用**我们的**正确吸收、但其他输入按他的（`cmp_proton_scaled2.py`）：

| 吸收 | Inner 偏差 | Outer 偏差 |
|---|---|---|
| 我们的 GALPROP ISRF | 1.02–1.06 | 1.02–1.06 |
| 他的 cube | 0.998–1.012 | 1.008–1.012 |


oindent	extbf{图号说明}：`fig_cmp_proton_scaled2.pdf`（图 2）中，
蓝实线＝我们的吸收、不乘 scale；红虚线＝我们的吸收、乘 scale；
绿点划线＝他的 cube、乘 scale；黑点线＝他的 CSV（`his_proton_inner_outer.csv`）。
它说明：(1) scale 本身约 1.7 倍；(2) 他的 cube 能复现他自己的 CSV 到 ~1%，
而我们的正确吸收给出的谱比他的 CSV 高 2–6%（因为他的吸收偏强）。

| ROI | $E$ [TeV] | 我们（我们的吸收）×scale / 他 | 我们（他的 cube）×scale / 他 |
|---|---|---|---|
| Inner | 100 | 1.018 | 0.998 |
| | 1000 | 1.061 | 1.008 |
| | 10000 | 1.055 | 1.008 |
| Outer | 100 | 1.019 | 1.008 |
| | 1000 | 1.064 | 1.009 |
| | 10000 | 1.059 | 1.012 |


---

## 4 他的代码 bug 与修改方案

### 4.1 吸收 C 程序 `all8_cmb_galpropall_interpolationN_argvZ.c`
（仓库 `ZLaixuexi/absorption-map`）

#### Bug A：`z` 坐标从未被使用 → ISRF 永远取 $z=0$

| 行 | 现状 | 问题 |
|---|---|---|
| 30 | `float Z=L*sin(b_rad);` | 算了 Z |
| 37 | `return R ;` | **只返回 R，Z 被丢弃** |
| 125 | `float iz[N]={0.};` | 声明后**再无赋值** |
| 176 | `izz[id]=(int)((iz[id]-CRVAL2)/CDELT2+0.5);` | `iz` 恒 0 → 恒为 50（z=0）|
| 210 | `value = v5 + (v6-v5)*(iz[id]-zz[id])/CDELT2;` | 高度插值项恒为 0 |

**影响**：所有视线各点的 ISRF 都按银道面取值；高 $|b|$ 处 IR 场被高估 → τ 偏大
（ROI 平均后约 4–5%，像素级 15–23%）。

**修改（第 25–38 行的 `lb2RZ` 增加一个输出参数）**：

```c
// 原来的：
float lb2RZ(float l, float b, float L) { ... return R ; }

// 改为：
float lb2RZ(float l, float b, float L, float *Zout)
{
    float Rs = 8.0 ;
    float l_rad = l * M_PI / 180.;
    float b_rad = b * M_PI / 180.;
    float Z = L*sin(b_rad);
    if (Zout) *Zout = Z;                       // ← 新增
    float rou = L*cos(b_rad);
    float R=0.;
    if( l_rad < M_PI)
       R = sqrt(Rs*Rs + rou*rou - 2*Rs*rou*cos(l_rad));
    else
       R = sqrt(Rs*Rs + rou*rou - 2*Rs*rou*cos(2*M_PI-l_rad));
    return R ;
}
```

调用处（第 116–118 行与循环第 171 行）：

```c
// 第 116-118 行
float Zstar=0., Zmid=0.;
float r_star   = lb2RZ(l, b, star2sun,       &Zstar);
float r_middle = lb2RZ(l, b, star2sun/2.,    &Zmid);

// 第 171 行附近（循环内）
float Zt;
ir[id] = lb2RZ(l, b, delta_d/2.+id*delta_d, &Zt);
iz[id] = Zt;                                   // ← 新增，关键
```

这样第 176 行的 `izz[id]` 就会用上真实 $z$。

#### Bug B：`irr[N1]`、`izz[N1]` 未赋值 → 最后 1 kpc 是外推值

| 行 | 现状 |
|---|---|
| 119 | `int N1=ceil(star2sun/1.);` |
| 171–180 | `for(id=0; id<N1; id++){...}` **只填到 N1-1** |
| 205–207 | 插值用 `irr[id+1]`、`izz[id+1]` → 对 `id=N1-1` 读到 `irr[N1]`、`izz[N1]`（初始 0）|

**后果**：最后一个积分段（1 kpc）里 `irr[N1]=0`（$R=0.25$ kpc）、`izz[N1]=0`
（$z=-5$ kpc），且 `(iz-zz)/CDELT2 = 50` → **对 ISRF 做 50 格外推**（常为负被截 0）。

**修改**：

```c
// 第 171 行：循环上界改为 <= N1，并同步加大 N
for (int id=0; id<=N1; id++) { ... }

// 第 4 行：
#define  N 64      // 原来 30；N1+2 需要 ≤ N
```

#### Bug C：数组越界隐患

| 行 | 现状 | 问题 |
|---|---|---|
| 4 | `#define N 30` | 固定大小 |
| 119 | `N1=ceil(star2sun/1.)` | $d\ge30$ kpc 时 $N_1\ge30$ |
| 205 | `irr[id+1]` | 访问 `irr[N1]` 越界 |

**修改**：同上把 `N` 加到 64（或 `malloc` 动态分配）；
并在 `int N1=ceil(star2sun/1.)` 后加保护：`if (N1>N-2) N1=N-2;`。

#### Bug D：CMB 被算两次（仅 $\lambda>2.88$ cm）

| 行 | 现状 |
|---|---|
| 219 | `else { ncmb=c*pow(E2,3)/(exp(E2/kt)-1); }` |
| 231 | `n=(n_isrf)/N1 + n_value[0][2] + ncmb;` |

`n_value[0][2]` 只在 `if(ix<NAXIS3)` 分支更新；进入 `else` 后**没有清零**，
残留着 $\lambda=2.88$ cm 处的 CMB 值，又加上新的 `ncmb`。

**量级**：ISRF 网格 $\lambda_{\max}=2.88$ cm（`CRVAL3=-1.04`，`CDELT3=0.1`，`NAXIS3=56`）；
$\lambda>2.88$ cm 的 CMB 光子只占 **0.65%** → **可忽略**，但应修。

**修改（第 217–220 行）**：

```c
else {
    ncmb = c*pow(E2,3)/(exp(E2/kt)-1);
    for (int id=0; id<N1; id++) n_value[id][2] = 0.0f;   // ← 新增清零
}
```

#### 修改后如何重建吸收图

```bash
cd absorption-map
./run_all_absorption.sh -p 40 -r     # 重新生成 56 万个 txt
python3 merge_to_fits.py            # 或 cat abs_map.part_* > absorption_map.fits
```

### 4.2 分析脚本 `plot_gamma_proton_inner_outer_abs.py`

| 行 | 现状 | 建议 |
|---|---|---|
| 26–32 | `xi_proton()` 只用质子 | 改用 `gamma_yield_per_target()`（主脚本第 443 行的 5 成分实现）|
| 128–129 | `k_in = 1.76`、`k_out = 1.69` | **删除**，或明确标注“对齐参考幂律的唯象因子”，并同时输出 unscaled 列 |
| 231–232 | 写 CSV 时直接写 `k_in*e2(...)` | 增加 `E2_*_abs`、`E2_*_noabs`（未 scale）列 |

### 4.3 主脚本 `calc_diffuse_gamma_gsf_ism.py`

已是 5 成分（`species = ["proton","helium","cno","mgalsi","iron"]`，第 443 行），**无需修改**。

---

## 5 修改清单（文件 / 行 / 改什么）

| 文件 | 行 | 改为 |
|---|---|---|
| `all8_cmb_...c` | 25–38 | `lb2RZ` 增加 `float *Zout` 输出 |
| `all8_cmb_...c` | 116–118 | 调用处传 `&Zstar`、`&Zmid` |
| `all8_cmb_...c` | 171 | `ir[id]=lb2RZ(...,&Zt); iz[id]=Zt;` |
| `all8_cmb_...c` | 171 | 循环 `id<=N1` |
| `all8_cmb_...c` | 4 | `#define N 64` |
| `all8_cmb_...c` | 219 | `else` 里清零 `n_value[id][2]` |
| `plot_gamma_proton_inner_outer_abs.py` | 26–32 | 用 `gamma_yield_per_target` 取代 `xi_proton` |
| `plot_gamma_proton_inner_outer_abs.py` | 128–129 | 删掉 `k_in/k_out`，或只作显示、CSV 输出不加 scale |

---

## 6 复现命令

```bash
cd /share06/users/h/hejy/Paper_KM2A/diffuse_check_zhanglei
PYTHONPATH=pylib:. python3 cmp_proton_same.py     # 完全按他的处理 → 0.999–1.008
PYTHONPATH=pylib:. python3 cmp_proton_scaled2.py  # 用我们的吸收 → 0.97–1.04
PYTHONPATH=pylib:. python3 cmp_proton_scaled.py   # 同上（单一版本）
```

## 7 文件

| 文件 | 内容 |
|---|---|
| `cmp_proton_same.py` | 完全按他的输入复现 |
| `cmp_proton_scaled.py` / `cmp_proton_scaled2.py` | 用我们吸收的对比 |
| `fig_cmp_same.pdf` | 复现对比图 |
| `fig_cmp_proton_scaled2.pdf` | 两种吸收对比图 |
| `his_proton_inner_outer.csv` | GitHub 版（新版）|
| `zl_main.py` / `zl_plot_inner_outer.py` | 他的主脚本 / 质子脚本（供对照行号）|
| `abs_repo.c` | 他的吸收 C 源码（供对照行号）|
