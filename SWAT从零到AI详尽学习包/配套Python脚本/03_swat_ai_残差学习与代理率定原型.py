"""
03｜SWAT + AI 耦合优化原型（路线 1 代理率定 + 路线 2 时序切分残差学习 & 稀疏水质 Masked Loss）
====================================================================================================
对应文档：../SWAT从零到AI优化分块学习指南_详尽原理版.md（模块四）
核心演示内容（仅依赖 NumPy，无数据泄露，严格可复现）：
1. 构建一个物理机制基准“真实流域”与偏置“未率定 SWAT”（模拟 4 年逐日过程：降水→产流/基流→土壤NO3→断面负荷）。
2. 【路线 1：AI 代理率定】用拉丁超立方抽样 (LHS) 采样 120 组参数跑“物理模型”，训练高斯 RBF 代理模型拟合
   θ -> KGE_Q + KGE_NO3，再在毫秒级代理模型上搜索 2,000 组候选参数并回代真实物理模型检验。
3. 【路线 2：串联残差修正 + 稀疏观测 Masked Loss】严格按连续年份切分（第 1–2 年训练，第 3 年验证，第 4 年独立测试），
   仅在 ~25% 真实采样日上计算硝态氮负荷损失（避免月测插值伪真值），用“气象 + SWAT 中间物理状态”训练非线性残差网络，
   并输出置换特征重要性（对标 SHAP 物理解释）。

运行方式：
    python "03_swat_ai_残差学习与代理率定原型.py"
"""

import numpy as np


def kge(obs: np.ndarray, sim: np.ndarray, mask: np.ndarray | None = None) -> float:
    """Kling-Gupta Efficiency (水文与水质通用综合评价指标，最优为 1.0)"""
    if mask is not None:
        obs, sim = obs[mask], sim[mask]
    r = np.corrcoef(obs, sim)[0, 1]
    alpha = np.std(sim) / (np.std(obs) + 1e-12)
    beta = np.mean(sim) / (np.mean(obs) + 1e-12)
    return float(1.0 - np.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2))


def nse(obs: np.ndarray, sim: np.ndarray, mask: np.ndarray | None = None) -> float:
    if mask is not None:
        obs, sim = obs[mask], sim[mask]
    return float(1.0 - np.sum((obs - sim) ** 2) / (np.sum((obs - np.mean(obs)) ** 2) + 1e-12))


def generate_forcing(n_days: int = 1460, seed: int = 42):
    """生成 4 年 (1460 天) 季风降水与气温"""
    rng = np.random.default_rng(seed)
    t = np.arange(n_days)
    monsoon = 0.5 + 0.5 * np.sin(2.0 * np.pi * (t - 90) / 365.0)
    rain_prob = 0.15 + 0.35 * monsoon
    is_rain = rng.random(n_days) < rain_prob
    rain = np.where(is_rain, rng.gamma(shape=1.6, scale=10.0 + 18.0 * monsoon), 0.0)
    temp = 20.0 + 8.5 * np.sin(2.0 * np.pi * (t - 105) / 365.0) + rng.normal(0.0, 1.2, n_days)
    # 第 2、4 年存在暴雨和非线性人类排污脉冲（纯经验 SWAT 未建模的结构偏差）
    fert_pulse = ((t % 365 == 105) | (t % 365 == 200)).astype(float) * 85.0
    return rain, temp, fert_pulse


def run_swat_surrogate_physics(params, rain, temp, fert_pulse, include_unmodeled_truth=False):
    """简化物理基线模型：返回逐日流量 q_tot, 硝态氮负荷 no3_load 及内部物理状态字典"""
    cn2, alpha_bf, nperco, cdn = params
    n = len(rain)
    sw = 110.0
    aq = 75.0
    q_gw = 1.2
    no3_soil = 22.0
    gw_no3 = 12.0
    fc, sat = 145.0, 215.0

    q_tot_arr = np.zeros(n)
    q_surf_arr = np.zeros(n)
    q_gw_arr = np.zeros(n)
    sw_arr = np.zeros(n)
    no3_soil_arr = np.zeros(n)
    percn_arr = np.zeros(n)
    load_arr = np.zeros(n)

    for i in range(n):
        p = rain[i]
        # SCS-CN
        s_day = max(5.0, 25.4 * (1000.0 / cn2 - 10.0) * (1.2 - 0.75 * min(sw / sat, 0.99)))
        q_surf = ((p - 0.2 * s_day) ** 2 / (p + 0.8 * s_day)) if p > 0.2 * s_day else 0.0
        sw += (p - q_surf)

        et = min(3.2 * max(0.2, temp[i] / 25.0) * min(1.0, sw / fc), sw)
        sw -= et

        sw_ex = max(0.0, sw - fc)
        w_seep = sw_ex * 0.45
        sw -= w_seep

        aq += w_seep
        decay = np.exp(-alpha_bf)
        q_gw = min(q_gw * decay + w_seep * (1.0 - decay), max(0.0, aq - 10.0))
        aq -= q_gw

        # 真实自然界中存在未写入 SWAT 的强非线性水库蓄泄与强降雨超比例冲刷效应
        extra_q = 0.0
        extra_no3 = 0.0
        if include_unmodeled_truth:
            # 模拟水库夏汛滞蓄 + 极端暴雨后冲刷非线性残差
            if q_surf > 18.0:
                extra_q = -0.18 * (q_surf - 18.0) + 0.08 * q_gw * (sw / sat)
                extra_no3 = 0.32 * np.sqrt(q_surf - 18.0) * (no3_soil / 25.0)
            else:
                extra_q = 0.12 * q_gw * np.sin(2.0 * np.pi * i / 365.0)
                extra_no3 = 0.06 * max(0.0, temp[i] - 18.0) * (no3_soil / 30.0)

        no3_soil += 0.05 + fert_pulse[i] * 0.85
        # 反硝化
        if sw / fc >= 0.90:
            no3_soil *= np.exp(-cdn * 0.04 * max(0.2, temp[i] / 25.0))
        # 淋溶与径流带走
        vv = q_surf + w_seep + 1e-9
        vno3 = no3_soil * (1.0 - np.exp(-vv / (0.5 * sat)))
        co = vno3 / vv
        surq_n = min(nperco * co * q_surf, no3_soil)
        no3_soil -= surq_n
        percn = min(co * w_seep, no3_soil)
        no3_soil -= percn
        no3_soil = max(0.0, no3_soil * 0.994)  # 作物吸收简化

        gw_no3 = (gw_no3 + percn) * np.exp(-np.log(2.0) / 120.0)
        no3_gw = gw_no3 * (q_gw / max(aq + q_gw, 1e-6))
        gw_no3 -= no3_gw

        q_tot_arr[i] = max(0.05, q_surf + q_gw + extra_q)
        q_surf_arr[i] = q_surf
        q_gw_arr[i] = q_gw
        sw_arr[i] = sw
        no3_soil_arr[i] = no3_soil
        percn_arr[i] = percn
        load_arr[i] = max(0.01, surq_n + no3_gw + extra_no3)

    states = np.column_stack([rain, temp, q_surf_arr, q_gw_arr, sw_arr, no3_soil_arr, percn_arr, q_tot_arr, load_arr])
    return q_tot_arr, load_arr, states


def latin_hypercube_sample(bounds, n_samples: int, seed: int = 7):
    rng = np.random.default_rng(seed)
    dim = len(bounds)
    samples = np.zeros((n_samples, dim))
    for d, (lo, hi) in enumerate(bounds):
        perm = rng.permutation(n_samples)
        u = (perm + rng.random(n_samples)) / n_samples
        samples[:, d] = lo + u * (hi - lo)
    return samples


def rbf_surrogate_fit_predict(X_train, y_train, X_test, length_scale=1.2, reg=1e-3):
    """高斯 RBF 代理回归模型（闭式求解）"""
    mu, sd = X_train.mean(axis=0), X_train.std(axis=0) + 1e-8
    Z_tr = (X_train - mu) / sd
    Z_te = (X_test - mu) / sd
    d2_tr = np.sum((Z_tr[:, None, :] - Z_tr[None, :, :]) ** 2, axis=2)
    K = np.exp(-0.5 * d2_tr / (length_scale ** 2)) + reg * np.eye(len(Z_tr))
    weights = np.linalg.solve(K, y_train)
    d2_te = np.sum((Z_te[:, None, :] - Z_tr[None, :, :]) ** 2, axis=2)
    return np.exp(-0.5 * d2_te / (length_scale ** 2)) @ weights


def main():
    rain, temp, fert_pulse = generate_forcing(1460, seed=42)
    # 严格按连续年份切分（严禁随机打乱！）：前 2 年训练，第 3 年验证，第 4 年独立测试
    idx_train = slice(0, 730)
    idx_val = slice(730, 1095)
    idx_test = slice(1095, 1460)

    # 模拟“实测观测真值”（含未建模非线性机制 + 观测噪声，且水质仅稀疏采样 ~25%）
    rng = np.random.default_rng(123)
    true_params = (76.0, 0.055, 0.35, 0.14)
    q_obs_clean, load_obs_clean, _ = run_swat_surrogate_physics(true_params, rain, temp, fert_pulse, include_unmodeled_truth=True)
    q_obs = np.maximum(0.05, q_obs_clean + rng.normal(0.0, 0.25, len(rain)))
    load_obs = np.maximum(0.01, load_obs_clean + rng.normal(0.0, 0.04, len(rain)))
    # 构造稀疏水质采样掩码 (约每 4 天采样 1 次，模仿断面非连续监测)
    wq_sample_mask = (rng.random(len(rain)) < 0.25)

    # 0) 未率定 SWAT 基线
    init_params = (65.0, 0.14, 0.12, 0.55)
    q_uncal, load_uncal, _ = run_swat_surrogate_physics(init_params, rain, temp, fert_pulse)

    # 1) 【路线 1：AI 代理模型加速参数率定】
    bounds = [(58.0, 88.0), (0.015, 0.18), (0.05, 0.75), (0.02, 0.65)]
    X_lhs = latin_hypercube_sample(bounds, n_samples=120, seed=7)
    y_score = np.zeros(len(X_lhs))
    for k, th in enumerate(X_lhs):
        q_s, l_s, _ = run_swat_surrogate_physics(th, rain[:1095], temp[:1095], fert_pulse[:1095])
        y_score[k] = 0.5 * kge(q_obs[:1095], q_s) + 0.5 * kge(load_obs[:1095], l_s, wq_sample_mask[:1095])

    # 在毫秒级 RBF 代理模型上评估 2,000 组候选参数并找最优
    X_cand = latin_hypercube_sample(bounds, n_samples=2000, seed=99)
    y_pred = rbf_surrogate_fit_predict(X_lhs, y_score, X_cand)
    best_th = X_cand[np.argmax(y_pred)]
    q_cal, load_cal, states_cal = run_swat_surrogate_physics(best_th, rain, temp, fert_pulse)

    # 2) 【路线 2：串联物理特征 + 非线性残差学习 (含 Masked Loss + 特征归因)】
    # 特征 = [降水, 气温, 地表径流, 基流, 土壤水, 土壤NO3, 淋溶量, SWAT总径流, SWAT负荷] + 滞后项
    feat_names = ["降水rain", "气温temp", "地表径流q_surf", "基流q_gw", "土壤水sw",
                  "土壤NO3", "垂向淋溶percn", "SWAT径流", "SWAT硝态氮负荷"]
    # 构造 2 阶多项式交互特征，以岭回归模拟轻量级神经网络映射物理状态 -> 残差
    mu_x = states_cal[idx_train].mean(axis=0)
    sd_x = states_cal[idx_train].std(axis=0) + 1e-8
    Z = (states_cal - mu_x) / sd_x
    Phi = np.hstack([np.ones((len(Z), 1)), Z, np.tanh(Z), Z ** 2])

    # 2a. 径流残差训练（每日均有观测）
    res_q_tr = q_obs[idx_train] - q_cal[idx_train]
    lam = 15.0
    w_q = np.linalg.solve(Phi[idx_train].T @ Phi[idx_train] + lam * np.eye(Phi.shape[1]), Phi[idx_train].T @ res_q_tr)
    q_hyb = np.maximum(0.05, q_cal + Phi @ w_q)

    # 2b. 硝态氮负荷残差训练 —— 【关键：仅在 wq_sample_mask == True 的真实采样日上拟合 (Masked Loss)】
    m_tr = wq_sample_mask[idx_train]
    Phi_tr_wq = Phi[idx_train][m_tr]
    res_n_tr = (load_obs[idx_train] - load_cal[idx_train])[m_tr]
    w_n = np.linalg.solve(Phi_tr_wq.T @ Phi_tr_wq + lam * np.eye(Phi.shape[1]), Phi_tr_wq.T @ res_n_tr)
    load_hyb = np.maximum(0.01, load_cal + Phi @ w_n)

    # 3) 独立测试集（第 4 年，模型从未见过）公平对比
    m_te = wq_sample_mask[idx_test]
    print("=" * 76)
    print("SWAT + AI 路线 1 & 路线 2 独立测试集 (第 4 年) 性能对比")
    print("=" * 76)
    print(f"代理搜索最优参数: CN2={best_th[0]:.1f}, ALPHA_BF={best_th[1]:.3f}, NPERCO={best_th[2]:.2f}, CDN={best_th[3]:.2f}")
    print(f"{'模型版本':<26s} | {'径流 KGE':>8s} | {'径流 NSE':>8s} | {'NO3 KGE(采样日)':>14s} | {'NO3 NSE(采样日)':>14s}")
    print("-" * 78)
    for name, qs, ls in [
        ("0. 未率定基线 SWAT", q_uncal, load_uncal),
        ("1. 路线1: 代理率定 SWAT", q_cal, load_cal),
        ("2. 路线2: SWAT+残差混合", q_hyb, load_hyb),
    ]:
        print(f"{name:<26s} | {kge(q_obs[idx_test], qs[idx_test]):8.3f} | {nse(q_obs[idx_test], qs[idx_test]):8.3f} | "
              f"{kge(load_obs[idx_test], ls[idx_test], m_te):14.3f} | {nse(load_obs[idx_test], ls[idx_test], m_te):14.3f}")

    # 4) 置换重要性归因（对标 SHAP：看哪些 SWAT 物理中间变量对修正 NO3 残差贡献最大）
    base_err = np.mean(((load_obs[idx_test] - load_hyb[idx_test])[m_te]) ** 2)
    importances = []
    rng_perm = np.random.default_rng(2026)
    for col_i, fname in enumerate(feat_names):
        Z_perm = Z[idx_test].copy()
        Z_perm[:, col_i] = rng_perm.permutation(Z_perm[:, col_i])
        Phi_p = np.hstack([np.ones((len(Z_perm), 1)), Z_perm, np.tanh(Z_perm), Z_perm ** 2])
        load_p = np.maximum(0.01, load_cal[idx_test] + Phi_p @ w_n)
        perm_err = np.mean(((load_obs[idx_test] - load_p)[m_te]) ** 2)
        importances.append((fname, max(0.0, perm_err - base_err)))

    importances.sort(key=lambda x: x[1], reverse=True)
    print("\n" + "=" * 76)
    print("物理中间变量对 NO3 残差修正的置换重要性排序 (Top 5，类似 SHAP 诊断)")
    print("=" * 76)
    tot_imp = sum(v for _, v in importances) + 1e-12
    for fname, val in importances[:5]:
        print(f"  - {fname:<18s}: 贡献占比 {val / tot_imp * 100:5.1f}%")


if __name__ == "__main__":
    main()
