# 方向 B 附录 6：第二个火灾产品与控制气候的不对称回归（2026-11-21，计算之前写定；不是预先登记的分析）

依据 `docs/RESEARCH_DESIGN_B_REPAY_20261110.md`（sha256 0a911225…f157）、附录 B1（1505d697…0f83）、附录 B4（669e68de…c5）与附录 B5
（45dc73df…ee70）。2026-11-21 第一轮修订后，增加两项敏感性分析：
换一个火灾产品检验火灾/非火灾拆分，以及控制热带陆地气温和降水后再估计 El Niño/La Niña 不对称。本附录在看过全部预设结果与附录
B5 结果之后、下列任何计算之前写定，写定后不再调整。结果一律标"事后、非预先登记"，不改变 B1–B5 的任何判定。

## 1. B6.1 用 GFED4.1s 重做火灾拆分（对应 `repay_fire.py`）

数据：GFED4.1s（van der Werf et al. 2017）0.25° 逐月文件 1997–2025：1997–2016 为正式版，2017–2025 为 beta 版（由活动火点外推，
只作敏感性）。2016–2025 年文件已在 计算环境 `data/raw/gfed4.1s`（11-05 下载，sha256 在 manifest）；1997–2015 年文件于 11-21 经 Mac
中转从同一公开 SFTP 下载，写入同一目录和 manifest。每月碳排放 = `emissions/MM/C`（g C m⁻² month⁻¹）× `ancill/grid_cell_area`，
按 `emissions/MM/partitioning/C_*` 分到六类：慢恢复 = BORF + TEMF + DEFO + PEAT，快恢复 = SAVA + AGRI（GFED4.1s 没有"其他"类）。

区域化：与 GFED5.1 完全相同的 0.25° 重映射（`r1_regional_products.Remap` 加 `split_lib.Remap13` 的 EQAS 拆分）。在 计算环境 用现有代码
导出 0.25° 网格的重叠矩阵与 13 个区域权重（只导出，不计算结果），本机读入后按同一公式计算；先在 计算环境 与本机对同一随机场比较，
相对差 < 1e-12，否则停止。纬度方向如为北到南则先翻转。热带 = 四个热带 TransCom 区之和。

异常与窗口（同 `repay_fire.py`）：气候态 = 2002–2025 年 ENSO 中性年（`repay_fire.json` 中的 `neutral_years`）的逐月平均；异常在
y0 年 7 月至 y0+1 年 12 月求和，y0 = 2009、2015、2023，另加 1997（GFED4.1s 自 1997 年起有分类，GFED5.1 的 1997 年只有总量）。
占比的分母：2009、2015、2023 用 `repay_fire.json` 的 `L_median`；1997 用 `repay_products.json` 中 CAMS 与 Jena CarboScope 1997 年
热带陆地 L 的中位数（两个产品）。输出各事件慢、快、总火灾异常及其占比，并与 GFED5.1 的对应值并列。只作描述，不设判定规则。

## 2. B6.2 控制热带陆地气温与降水的不对称回归（对应 B2）

数据：碳收支年度异常 `anom_Bm` 与 8 月至次年 7 月 Niño-3.4 `N`（`repay_figdata.json`），非火山年。热带陆地气温与降水用方向 C 的
C3 读法（`asym_lib.obs_trop_land`：四个热带 TransCom 区，权重为 cos(lat) × 陆地比例）：GHCN-CAMS 气温（主）、ERA5 气温（替代，
1979 年起）、GPCP v2.3 降水（1979 年起），取日历年平均；异常 = 减去对样本期内 Bm 拟合年（中性、非火山、事件窗口之外）拟合的线性趋势。

模型（均无截距，普通最小二乘）：
- M0：a = c⁺N⁺ + c⁻N⁻（参照，样本与对比模型相同）；
- M_T：a = c⁺N⁺ + c⁻N⁻ + β_T·T；
- M_TP：a = c⁺N⁺ + c⁻N⁻ + β_T·T + β_P·P；
- M_Tasym：a = d⁺T⁺ + d⁻T⁻（+ β_P·P），给出碳对气温响应本身的不对称 d⁻/d⁺。

样本：S1 = 1959–2024（GHCN 气温：M0、M_T、M_Tasym）；S2 = 1979–2024（GHCN 气温 + GPCP 降水：M0、M_T、M_TP、M_Tasym 含降水）；
S3 = 1979–2024（ERA5 气温 + GPCP 降水：M_T、M_TP）。区间：10,000 次移动块自助（块长 4 年，种子 20261110），同一样本的各模型用
同一组抽样。同时报告 N 与 T、P 的相关系数。

事先定的描述规则：在 S2 的 M_TP 中，若 ρ = c⁻/c⁺ 的 90% 区间上限 < 1，称"控制气候后不对称仍在"；若区间包含 1，称"控制气候后与
对称不可区分"；并报告与同样本 M0 相比 ρ 的变化。N 与 T 高度相关时系数解释受限，文中如实说明。

## 3. 输出

B6.1：本机 `code/repay/repay_posthoc_b6_fire.py` → `manuscript_merged/source_data/repay_posthoc_b6_fire.json`（只读，副本放 计算环境
`analysis/`）。B6.2：计算环境 `code/repay/repay_posthoc_b6_climate.py` → 计算环境 `analysis/repay_posthoc_b6_climate.json`（只读，副本
放 `manuscript_merged/source_data/`）。两者都记录本附录、脚本与全部输入的 sha256。正文、图注与补充材料注明"事后分析（附录 B6）"。
