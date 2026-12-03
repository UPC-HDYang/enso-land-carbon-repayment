# 附录 B6a / 14a：GFED4.1s 拆分改在 计算环境 上用原代码计算（2026-11-21，任何 GFED4.1s 结果计算之前写定）

方向 B 附录 6（`ADDENDUM_B6_REPAY_FIRE4_CLIMATE_20261121.md`，sha256 4107c5ee…ac43）第 1 节与附录 14
（`ADDENDUM_14_R1_FIRE4_SPLIT_20261121.md`，2eb94cf6…0ccd）写的是：在 计算环境 导出重映射矩阵，在本机用 h5py 读 GFED4.1s 并按同一公式
计算，先用随机场核对移植。写定后、做任何 GFED4.1s 计算之前测试发现，计算环境 的 netCDF 库可以直接打开 GFED4.1s 的 HDF5 文件和其中的
嵌套组（`nc_inq_grp_full_ncid`），因此改为在 计算环境 上直接调用原有的 `split_lib.Remap13` 与 `r1_regional_products.Remap`，不再移植，
随机场核对也就不需要了。方法、数据、分类、窗口、基准与输出内容都不变；只改动计算位置与文件位置：

- `code/repay/repay_posthoc_b6_fire.py`（计算环境）读取 1997–2025 年 GFED4.1s，写出逐月 13 区域总量与六类分量的中间文件
  `processed/repay/gfed41s_regional_monthly.npz`（记录 sha256），并输出 `analysis/repay_posthoc_b6_fire.json`；
- `code/r1_fire4_split.py`（计算环境）读取该中间文件（核对 sha256），输出 `analysis/r1_fire4_split.json`；
- 两个结果文件复制到本机 `manuscript_merged/source_data/` 与 `manuscript/source_data_posthoc/`，各附 SHA256SUMS。

本更正写在看到任何 GFED4.1s 结果之前，正文方法与补充材料如实注明。
