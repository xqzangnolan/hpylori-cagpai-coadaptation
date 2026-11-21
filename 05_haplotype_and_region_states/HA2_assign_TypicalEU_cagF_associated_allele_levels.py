import pandas as pd
import numpy as np
import os
import csv
from multiprocessing import Pool
import time

# ============================================================
# 1. 配置信息
# ============================================================
current_dir = os.getcwd()
file1 = os.path.join(current_dir, "sites_custom_15977.9622.txt")
tableS1 = os.path.join(current_dir, "Fig2a.49.9164_Ksample_Allele_Summary_with_Hp0087_Total_majorANDmionr_with_noHP0527.csv")

output_summary = os.path.join(current_dir, "1.15977_allele_summary_typicalEU.csv")
output_level_table = os.path.join(current_dir, "2.15977_ALLstrain_allele_level_assigned.csv")

NUM_CORES = 50 

# ============================================================
# 2. 核心计算函数 (向量化版)
# ============================================================
def worker(pos):
    # --- Part 1: TypicalEU 统计 ---
    t_nucs = df_typ[pos].str.upper().values
    nucs_plus = t_nucs[mask_plus_typ]
    nucs_minus = t_nucs[mask_minus_typ]
    
    u_nucs = np.unique(t_nucs)
    n_p, n_m = len(nucs_plus), len(nucs_minus)

    p_count = {n: (nucs_plus == n).sum() for n in u_nucs}
    m_count = {n: (nucs_minus == n).sum() for n in u_nucs}
    p_freq = {n: p_count[n] / n_p if n_p > 0 else 0 for n in u_nucs}
    m_freq = {n: m_count[n] / n_m if n_m > 0 else 0 for n in u_nucs}

    total_c = {n: (t_nucs == n).sum() for n in u_nucs}
    whole_major = max(total_c, key=total_c.get) if len(total_c) > 0 else ""
    whole_minor_list = [n for n in u_nucs if n != whole_major]
    lackbase = "lack" if "-" in whole_minor_list else ""

    if whole_major != "" and whole_major in p_freq:
        major_group = "HP0543_plus" if p_freq[whole_major] > m_freq[whole_major] else \
                      ("HP0543_minus" if p_freq[whole_major] < m_freq[whole_major] else "equal")
    else:
        major_group = "equal"

    minor_no_gap = [n for n in whole_minor_list if n != "-"]
    if minor_no_gap:
        mi_p_avg = sum(p_freq[n] for n in minor_no_gap) / len(minor_no_gap)
        mi_m_avg = sum(m_freq[n] for n in minor_no_gap) / len(minor_no_gap)
        minor_group = "HP0543_plus" if mi_p_avg > mi_m_avg else \
                      ("HP0543_minus" if mi_p_avg < mi_m_avg else "equal")
    else:
        minor_group = "equal"

    res_summary = {
        "pos": pos,
        "HP0543_minus_major": max(m_freq, key=m_freq.get) if n_m > 0 else "",
        "HP0543_plus_major": max(p_freq, key=p_freq.get) if n_p > 0 else "",
        "whole_major": whole_major,
        "whole_minor": ",".join(whole_minor_list),
        "whole_majorHigh_inwhich_Group": major_group,
        "whole_minorHigh_inwhich_Group": minor_group
    }

    # --- Part 2: Level 向量化判定 ---
    v_nucs = df_valid[pos].str.upper().values
    conds = [
        (v_nucs == whole_major),
        (np.isin(v_nucs, [n for n in whole_minor_list if n != "-"])),
        (v_nucs == "-") if "-" in whole_minor_list else (v_nucs == "NULL_GAP")
    ]
    choices = [major_group, minor_group, lackbase]
    levels = np.select(conds, choices, default="others")

    res_matrix = np.column_stack((
        v_strains_original,
        np.full(len(levels), pos),
        v_nucs,
        v_presence_arr,
        levels,
        v_population_arr,
        levels
    ))

    return res_summary, res_matrix

# ============================================================
# 3. 主程序流程
# ============================================================
if __name__ == "__main__":
    script_start = time.time()
    
    print(f"\n{'#'*60}")
    print(f"🧬 Haplotype Level Assignment System (Vectorized)")
    print(f"⏰ 开始时间: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"{'#'*60}\n")

    # --- 阶段 1: 数据加载 ---
    print(f"--- [阶段 1/4]: 正在加载输入文件... ---")
    if not os.path.exists(file1) or not os.path.exists(tableS1):
        print("❌ 错误: 当前目录下缺少必要的输入文件。")
        exit()
    
    df = pd.read_csv(file1, sep="\t", dtype=str).fillna("-")
    meta = pd.read_csv(tableS1, sep=",", dtype=str).fillna("")
    print(f"✅ 加载完成。位点表行数: {df.shape[0]}, Meta表行数: {meta.shape[0]}")

    # --- 阶段 2: 预处理与内存优化 ---
    print(f"\n--- [阶段 2/4]: 正在预处理数据与对齐索引... ---")
    df.columns = df.columns.str.strip()
    df["strain_clean"] = df["strain"].str.replace('>', '', regex=False).str.strip()
    meta.columns = meta.columns.str.strip()
    meta["Ksamples_clean"] = meta["Ksamples"].str.strip()

    # 预生成字典
    presence_dict = dict(zip(meta["Ksamples_clean"], meta["PresenceHP0543"]))
    pop_dict = dict(zip(meta["Ksamples_clean"], meta["Population"]))

    # 筛选 ROBTseq 有效集
    robt_strains = meta[meta["ROBTseq_no_dupli9164"].astype(str).str.strip() != ""]["Ksamples_clean"].unique()
    df_valid = df[df["strain_clean"].isin(robt_strains)].copy()
    
    # 预生成有效集的对齐数组 (关键加速步)
    v_strains_original = df_valid["strain"].values
    v_presence_arr = np.array([presence_dict.get(s, "") for s in df_valid["strain_clean"]])
    v_population_arr = np.array([pop_dict.get(s, "") for s in df_valid["strain_clean"]])

    # 筛选 TypicalEU 集
    typ_strains = meta[meta["TypicalEU"].astype(str).str.strip() != ""]["Ksamples_clean"].unique()
    df_typ = df[df["strain_clean"].isin(typ_strains)].copy()
    
    # 预生成 TypicalEU 的分类掩码
    typ_presence = np.array([presence_dict.get(s, "") for s in df_typ["strain_clean"]])
    mask_plus_typ = (typ_presence == "HP0543+")
    mask_minus_typ = (typ_presence == "HP0543-")

    all_pos = [c for c in df.columns if c not in ["strain", "strain_clean"]]
    
    # 彻底释放内存
    num_strains_valid = df_valid.shape[0]
    del df
    print(f"✅ 预处理完成。待处理位点: {len(all_pos)}, 判定菌株数: {num_strains_valid}")
    print(f"🗑️  原始大数据表已从内存中删除。")

    # --- 阶段 3: 并行匹配与流式保存 ---
    print(f"\n--- [阶段 3/4]: 正在启动并行核心 ({NUM_CORES} 核) 进行向量化匹配... ---")
    print(f"💾 输出文件将实时写入: {os.path.basename(output_level_table)}")
    
    header = ["strain", "pos", "nuc", "PresenceHP0543", "level", "Population", "allele"]
    summary_results = []
    
    calc_start = time.time()
    with open(output_level_table, mode='w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(header)
        
        with Pool(NUM_CORES) as pool:
            # chunksize=20 减少进程切换开销
            for i, (res_sum, res_mat) in enumerate(pool.imap(worker, all_pos, chunksize=20)):
                summary_results.append(res_sum)
                writer.writerows(res_mat)
                
                if (i + 1) % 500 == 0:
                    elapsed = time.time() - calc_start
                    speed = (i + 1) / elapsed
                    remaining = (len(all_pos) - (i + 1)) / speed
                    print(f"⏳ 进度: {i + 1}/{len(all_pos)}位点 | 速度: {speed:.1f}位点/秒 | 剩余约: {remaining/60:.1f}分钟")

    # --- 阶段 4: 保存摘要 ---
    print(f"\n--- [阶段 4/4]: 正在导出统计摘要表... ---")
    pd.DataFrame(summary_results).to_csv(output_summary, index=False)
    print(f"✅ 摘要导出完成。")

    # --- 任务总结 ---
    print(f"\n{'#'*60}")
    print(f"🎉 任务成功结束!")
    print(f"⏱️  总耗时: {(time.time() - script_start)/60:.2f} 分钟")
    print(f"📁 结果目录: {current_dir}")
    print(f"{'#'*60}\n")
