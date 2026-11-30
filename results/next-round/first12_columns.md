# 固定 12 颗 DR1 示例

first12_candidates.csv 保留作图输入 velocity_plot_examples.csv 的顺序和原始组合键。生成时逐一核对 NERSC 扫描中对应的 MWS 测量行及原始速度。Gaia 和 DESI 的 ID 为 64 位整数，导入表格时应按文本读取以保留每一位。

| 字段 | 含义与单位 |
|---|---|
| source_id_dr3, TARGETID, mws_row | Gaia DR3 源 ID、DESI 目标 ID、combined VAC 零基 FITS 行号 |
| production, survey, program, healpix | DESI production、观测巡天、观测程序、DESI HEALPix |
| ra, dec, gaia_ref_epoch | Gaia ICRS 坐标（度）、Gaia 参考历元（Julian year） |
| target_ra, target_dec, target_ref_epoch, REF_CAT, REF_ID | DESI 输入目标坐标（度）、参考历元（Julian year）、源目录和原 ID |
| MEAN_FIBER_RA, MEAN_FIBER_DEC | 共加谱光纤平均指向（度） |
| pmra, pmdec, pmra_error, pmdec_error | Gaia 自行及误差（mas/yr），pmra 包含 cos δ |
| parallax, parallax_error, *_corr | Gaia 原始视差及误差（mas）、无量纲相关系数 |
| ruwe, astrometric_params_solved, non_single_star, ipd_frac_multi_peak, visibility_periods_used | Gaia 天体测量质量标记 |
| phot_g_mean_mag, bp_rp | Gaia G 星等、BP−RP 颜色（mag） |
| VRAD, VRAD_ERR | DESI 共加谱太阳系质心视线速度及误差（km/s） |
| radial_velocity, radial_velocity_error | Gaia DR3 视线速度及误差（km/s）；NaN 为无值 |
| distance_kpc, distance_error_kpc, distance_source | DR1 SpecDis 距离及形式误差（kpc）、产品版本 |
| speed_gc_kms, radial_gc_kms, rv_gsr_kms | 银心总速度、银心球坐标径向速度、银河静止系视线速度（km/s） |
| speed_p16, speed_p50, speed_p84 | 固定原距离模型的银心总速度三分位（km/s），每颗 8192 次抽样 |
| TEFF, LOGG, FEH, SN_R, RVS_WARN, RR_SPECTYPE | DESI 模板拟合参数（K、cgs 对数和 dex）、r 波段 S/N、RVS 警告和 Redrock 光谱分类 |
| COADD_NUMEXP, COADD_NUMNIGHT | 共加所含曝光数和观测夜数 |
| selection_branches | 首轮筛选触发分支，speed、gc 与 gsr 分别对应上面的三种速度 |
| match_status, literature_status | 本原始快照中的关联及查重状态。独立核对结果另表保存 |
| is_first12, priority_proxy_kms | 固定作图对象标记及后续样本排序量（km/s） |
