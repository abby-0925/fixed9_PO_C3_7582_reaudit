固定九递质 C3 7582 PO 重新核对
1. 原始临床 ID 为 selected_id，SDC ID 为 subject_id。读取 CSV 字符串，整数 ID 精确匹配。
2. mean SDC 为 ROI_001–ROI_156 算术平均，包含 0；任何 ROI 缺失则 mean SDC 缺失。
   保留临床全部 7582 行，不填补缺失，不覆盖原始文件。
3. 复用上一版 4S156/256/356 共同样本规则、固定9递质冻结 PC1、原12协变量。
   只替换 4S156 mean_sdc 及 H_STROKE，后者使用新临床总表的原编码（不猜测 0/1 或 1/2 含义）。
   如果原、新 H_STROKE 非缺失编码合并后不属于同一二分类编码体系，停止并要求核对。
   新临床总表缺失者不以 0 填充，重新完整病例筛选。
4. 原始分析使用的 SDC 文件本来就是 4S156 的 SDC_mean_matrix_4S156.csv（如果历史参数未改）。
   比较新旧来源的逐人值、缺失、历史 H_STROKE 编码冲突及归档系数。匹配后若不变，PO 结果可能完全相同。
5. R 先复现本次 Python 更新模型，再检验全局、PC1、各协变量 PO，并执行 PPO。未收敛继续标为 unavailable。
   原 PO 回归对照见 archived_vs_updated_model.csv；R 的 reference 是本次更新模型，不再强行等于旧结果。
6. 运行：解压并进入本目录，bash run_all.sh。使用已安装的 r2sn（Python）和 po_test（R）两个环境。
   生成 results_时间戳目录，不覆盖历史结果。
   rebuild_inputs/matching_audit.csv：匹配人数和缺失；
   rebuild_inputs/C3_clinical_7582_with_meanSDC_HSTROKE.csv：新临床总表；
   PO_input/H_STROKE_comparison.csv、mean_SDC_comparison.csv：源数据核对；
   PO_input/*_h_stroke_by_mrs_model.csv、*_mean_sdc_by_mrs.csv：拟合样本诊断；
   PO_input/archived_vs_updated_model.csv：更新前后样本量和系数；
   PO_results/PO_PC1_primary.csv、PO_predictor_tests.csv、PO_global.csv、PPO_sensitivity.csv：重算结果。
   若有数据冲突、缺失或样本改变，须确认源数据后再决定是否替换主分析。
   如果两变量仍无法估计，不能将 NA 解释为缺失或通过；另考虑稳健的替代检验，不能为得到显著结果而随意删除变量。
