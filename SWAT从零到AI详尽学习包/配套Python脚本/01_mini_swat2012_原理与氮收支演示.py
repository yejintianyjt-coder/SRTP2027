"""
01｜SWAT2012 完整物理原理与韩江风格氮收支演示脚本（无需外部数据集）
====================================================================
对应文档：../SWAT从零到AI优化分块学习指南_详尽原理版.md（模块一）
对应源码：../swat2012_核心源码/（surq_daycn.f, percmain.f, gwmod.f, ysed.f,
                                 nminrl.f, nitvol.f, nlch.f, route.f, watqual.f）

运行方式：
    python "01_mini_swat2012_原理与氮收支演示.py"
"""

import math
from dataclasses import dataclass


@dataclass
class HRU:
    """对应 SWAT2012 中的单个水文响应单元 (HRU) 参数与每日状态"""
    name: str
    area_km2: float
    cn2: float               # .mgt: II 类前期湿润条件曲线数 CN2
    wp_mm: float             # 凋萎点含水量 (mm)
    fc_mm: float             # 田间持水量相对凋萎点蓄水 sol_fc (mm)
    sat_mm: float            # 饱和含水量相对凋萎点蓄水 sol_ul (mm)
    ksat_mm_h: float         # .sol: 饱和导水率 SOL_K (mm/h)
    lat_frac: float          # 坡面壤中流分配比例
    esco: float = 0.85       # .hru: 土壤蒸发补偿系数 ESCO
    gw_delay: float = 35.0   # .gw: 地下水补给滞后天数 GW_DELAY (day)
    alpha_bf: float = 0.045  # .gw: 基流退水系数 ALPHA_BF (1/day)
    gwqmn: float = 15.0      # .gw: 浅层含水层产流阈值 GWQMN (mm)
    rchrg_dp: float = 0.05   # .gw: 深层渗漏比例 RCHRG_DP
    cmn: float = 0.00012     # .bsn: 活跃有机氮矿化系数 CMN
    cdn: float = 0.08        # .bsn: 反硝化速率常数 CDN
    sdnco: float = 0.96      # .bsn: 反硝化触发水分阈值 SDNCO
    nperco: float = 0.30     # .bsn: NO3 地表径流分配系数 NPERCO
    hlife_ngw: float = 150.0 # .gw: 浅层地下水 NO3 半衰期 HLIFE_NGW (day)
    org_c_pct: float = 1.2   # .sol: 土壤有机碳含量 SOL_CBN (%)
    theta_e: float = 0.5     # .sol: 阴离子排斥孔隙率 ANION_EXCL
    enrichment_orgn: float = 0.0018  # 简化泥沙有机氮富集输出系数
    # --- 动态状态变量 ---
    sw_mm: float = 95.0      # sol_st: 有效土壤水 (mm)
    w_rchrg: float = 1.0     # rchrg: 包气带滞后补给通量 (mm/day)
    aq_sh_mm: float = 80.0   # shallst: 浅层含水层蓄水深 (mm)
    q_gw: float = 0.8        # gw_q: 基流 (mm/day)
    org_n_act: float = 160.0 # sol_aorgn: 活跃有机氮 (kg N/ha)
    org_n_sta: float = 640.0 # sol_orgn: 稳定有机氮 (kg N/ha)
    org_n_fr: float = 20.0   # sol_fon: 新鲜有机氮 (kg N/ha)
    nh4_n: float = 6.0       # sol_nh3: 铵态氮 (kg N/ha)
    no3_n: float = 18.0      # sol_no3: 硝态氮 (kg N/ha)
    gw_no3: float = 10.0     # 浅层地下水 NO3 (kg N/ha)


def run_hru_one_day(
    hru: HRU,
    rain_mm: float,
    pet_mm: float,
    temp_c: float,
    fert_nh4: float = 0.0,
    atmo_no3: float = 0.03,
):
    """对应 subbasin.f 中单个 HRU 的完整一日模拟"""
    # 1. SCS-CN 地表产流 (对应 surq_daycn.f)
    s_base = 25.4 * (1000.0 / hru.cn2 - 10.0)
    wet_ratio = min(max(hru.sw_mm / hru.sat_mm, 0.05), 0.99)
    s_day = max(3.0, s_base * (1.25 - 0.85 * wet_ratio))
    pb = rain_mm - 0.2 * s_day
    q_surf = (pb * pb) / (rain_mm + 0.8 * s_day) if pb > 0.0 else 0.0
    hru.sw_mm += (rain_mm - q_surf)

    # 2. 实际蒸散发 (对应 etact.f)
    et_pot_soil = pet_mm * hru.esco
    et_actual = min(et_pot_soil * min(1.0, hru.sw_mm / max(hru.fc_mm, 1.0)), hru.sw_mm)
    hru.sw_mm -= et_actual

    # 3. 土壤下渗与侧向壤中流 (对应 percmain.f)
    sw_excess = max(0.0, hru.sw_mm - hru.fc_mm)
    if sw_excess > 1e-5:
        tt_perc = (hru.sat_mm - hru.fc_mm) / max(hru.ksat_mm_h, 0.1)
        w_drain = sw_excess * (1.0 - math.exp(-24.0 / tt_perc))
        q_lat = w_drain * hru.lat_frac
        w_seep = w_drain - q_lat
        hru.sw_mm -= w_drain
    else:
        q_lat = 0.0
        w_seep = 0.0

    # 4. 地下水滞后与基流退水 (对应 gwmod.f)
    gw_delaye = math.exp(-1.0 / max(hru.gw_delay, 1.0))
    hru.w_rchrg = (1.0 - gw_delaye) * w_seep + gw_delaye * hru.w_rchrg
    gw_seep_deep = hru.w_rchrg * hru.rchrg_dp
    w_rchrg_sh = hru.w_rchrg - gw_seep_deep
    hru.aq_sh_mm += w_rchrg_sh

    alpha_bfe = math.exp(-hru.alpha_bf)
    if hru.aq_sh_mm > hru.gwqmn:
        hru.q_gw = hru.q_gw * alpha_bfe + w_rchrg_sh * (1.0 - alpha_bfe)
        hru.q_gw = min(hru.q_gw, hru.aq_sh_mm - hru.gwqmn)
    else:
        hru.q_gw = 0.0
    hru.aq_sh_mm -= hru.q_gw

    # 5. MUSLE 坡面产沙与颗粒态有机氮流失 (对应 ysed.f + orgn.f)
    sed_t_ha = 0.015 * ((q_surf * max(q_surf, 0.1)) ** 0.56) if q_surf > 0.5 else 0.0
    orgn_sed_loss = min(sed_t_ha * hru.enrichment_orgn * (hru.org_n_act / 160.0), hru.org_n_act * 0.02)
    hru.org_n_act -= orgn_sed_loss

    # 6. 土壤 5 大氮库转化 (对应 nminrl.f + nitvol.f)
    hru.nh4_n += fert_nh4
    hru.no3_n += atmo_no3
    sut = max(0.05, 0.1 + 0.9 * math.sqrt(max(hru.sw_mm, 1e-6) / hru.fc_mm))
    cdg = max(0.1, 0.9 * temp_c / (temp_c + math.exp(9.93 - 0.312 * temp_c)) + 0.1)
    csf = math.sqrt(cdg * sut)

    rwn = 1.0e-5 * (hru.org_n_act * (1.0 / 0.2 - 1.0) - hru.org_n_sta)
    rwn = min(rwn, hru.org_n_act) if rwn > 0 else -min(abs(rwn), hru.org_n_sta)
    hru.org_n_sta += rwn
    hru.org_n_act -= rwn

    hmn = min(hru.cmn * csf * hru.org_n_act, hru.org_n_act)
    hru.org_n_act -= hmn
    hru.no3_n += hmn

    rmn1 = min(0.008 * csf * hru.org_n_fr, hru.org_n_fr)
    hru.org_n_fr -= rmn1
    hru.no3_n += 0.8 * rmn1
    hru.org_n_act += 0.2 * rmn1

    tf = 0.41 * (temp_c - 5.0) / 10.0
    if hru.nh4_n > 0.0 and tf >= 0.001:
        swf = min(1.0, hru.sw_mm / (0.25 * hru.fc_mm))
        akn = tf * swf
        akv = tf * 0.35 * 0.15
        rnv = hru.nh4_n * (1.0 - math.exp(-akn - akv))
        rnit_pot = 1.0 - math.exp(-akn)
        rvol_pot = 1.0 - math.exp(-akv)
        rvol = rnv * rvol_pot / (rvol_pot + rnit_pot + 1e-9)
        rnit = rnv - rvol
        hru.nh4_n -= (rnit + rvol)
        hru.no3_n += rnit
    else:
        rvol = 0.0

    if sut >= hru.sdnco:
        wdn = hru.no3_n * (1.0 - math.exp(-hru.cdn * cdg * hru.org_c_pct))
        hru.no3_n -= wdn
    else:
        wdn = 0.0

    n_uptake = min(hru.no3_n * 0.006 * cdg, hru.no3_n)
    hru.no3_n -= n_uptake
    hru.org_n_fr += 0.30 * n_uptake
    n_harvest_sink = 0.70 * n_uptake

    # 7. NO3 随地表径流、壤中流与垂直淋溶迁移 (对应 nlch.f)
    vv = w_seep + q_surf + q_lat + 1e-10
    if vv > 1e-6 and hru.no3_n > 0.0:
        ww = -vv / ((1.0 - hru.theta_e) * hru.sat_mm)
        vno3 = hru.no3_n * (1.0 - math.exp(ww))
        co = max(vno3 / vv, 0.0)
        surq_no3 = min(hru.nperco * co * q_surf, hru.no3_n)
        hru.no3_n -= surq_no3
        lat_no3 = min(co * q_lat, hru.no3_n)
        hru.no3_n -= lat_no3
        percn = min(co * w_seep, hru.no3_n)
        hru.no3_n -= percn
    else:
        surq_no3 = lat_no3 = percn = 0.0

    # 8. 浅层地下水 NO3 半衰期衰减与基流排泄 (对应 gw_no3.f)
    hru.gw_no3 += percn
    gw_n_decay = hru.gw_no3 * (1.0 - math.exp(-math.log(2.0) / max(hru.hlife_ngw, 1.0)))
    hru.gw_no3 -= gw_n_decay
    gw_out_frac = hru.q_gw / max(hru.aq_sh_mm + hru.q_gw, 1e-6)
    no3_gw = min(hru.gw_no3 * gw_out_frac, hru.gw_no3)
    hru.gw_no3 -= no3_gw

    nh4_surf = min(hru.nh4_n * 0.02 * (q_surf / 50.0), hru.nh4_n) if q_surf > 1.0 else 0.0
    hru.nh4_n -= nh4_surf

    return {
        "et_mm": et_actual,
        "q_tot_mm": q_surf + q_lat + hru.q_gw,
        "gw_deep_mm": gw_seep_deep,
        "no3_to_reach_kg_ha": surq_no3 + lat_no3 + no3_gw,
        "nh4_to_reach_kg_ha": nh4_surf,
        "orgn_to_reach_kg_ha": orgn_sed_loss,
        "percn_kg_ha": percn,
        "n_loss_gas_kg_ha": wdn + rvol + gw_n_decay,
        "n_harvest_kg_ha": n_harvest_sink,
    }


def run_hanjiang_demo():
    """运行 2 年亚热带季风模拟（第1年预热 nyskip=1，统计第2年），输出水量闭合、氮收支与河口边界表"""
    hrus = [
        HRU("上游林地HRU", area_km2=18600.0, cn2=60, wp_mm=50, fc_mm=160, sat_mm=240,
            ksat_mm_h=24.0, lat_frac=0.35, gw_delay=40.0, alpha_bf=0.035),
        HRU("下游农田HRU", area_km2=9000.0, cn2=78, wp_mm=45, fc_mm=145, sat_mm=210,
            ksat_mm_h=14.0, lat_frac=0.20, gw_delay=25.0, alpha_bf=0.055),
        HRU("城镇建设HRU", area_km2=2400.0, cn2=88, wp_mm=30, fc_mm=100, sat_mm=150,
            ksat_mm_h=8.0, lat_frac=0.10, gw_delay=15.0, alpha_bf=0.080),
    ]
    total_area_km2 = sum(h.area_km2 for h in hrus)

    def vadose_storage_mm(h: HRU) -> float:
        g = math.exp(-1.0 / max(h.gw_delay, 1.0))
        return h.w_rchrg * g / (1.0 - g)

    v_stored_m3 = 2.5e7
    rch_orgn_kg, rch_nh4_kg, rch_no2_kg, rch_no3_kg = 2.0e4, 8.0e3, 2.0e3, 6.0e4
    tt_days = 1.5
    sc = 2.0 * 1.0 / (2.0 * tt_days + 1.0)
    month_days = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]

    for _yr in (1, 2):
        init_water_mm = sum((h.sw_mm + h.aq_sh_mm + vadose_storage_mm(h)) * h.area_km2 for h in hrus) / total_area_km2
        monthly_boundary = []
        tot_rain_mm = tot_et_mm = tot_q_mm = tot_deep_mm = 0.0
        tot_n_input_t = tot_n_harvest_t = tot_n_gas_t = tot_percn_t = 0.0
        tot_out_no3_t = tot_out_nh4_t = tot_out_orgn_t = 0.0

        for m_idx, nd in enumerate(month_days, start=1):
            m_q_m3 = m_no3_t = m_nh4_t = m_orgn_t = 0.0
            is_wet = 4 <= m_idx <= 9
            temp_c = 26.5 if is_wet else 16.0
            pet_mm = 4.2 if is_wet else 2.2

            for d in range(1, nd + 1):
                rain = (32.0 if (d % 4 == 0) else (6.0 if d % 2 == 0 else 0.0)) if is_wet else (8.0 if (d % 9 == 0) else 0.0)
                q_in_m3 = orgn_in_kg = nh4_in_kg = no3_in_kg = 0.0
                for h in hrus:
                    fert = 95.0 if (h.name == "下游农田HRU" and ((m_idx == 4 and d == 10) or (m_idx == 7 and d == 15))) else 0.0
                    atmo = 0.045 if rain > 0 else 0.015
                    res = run_hru_one_day(h, rain, pet_mm, temp_c, fert_nh4=fert, atmo_no3=atmo)
                    area_ha = h.area_km2 * 100.0
                    w_frac = h.area_km2 / total_area_km2

                    tot_et_mm += res["et_mm"] * w_frac
                    tot_q_mm += res["q_tot_mm"] * w_frac
                    tot_deep_mm += res["gw_deep_mm"] * w_frac
                    q_in_m3 += res["q_tot_mm"] * h.area_km2 * 1000.0
                    no3_in_kg += res["no3_to_reach_kg_ha"] * area_ha
                    nh4_in_kg += res["nh4_to_reach_kg_ha"] * area_ha
                    orgn_in_kg += res["orgn_to_reach_kg_ha"] * area_ha
                    tot_n_input_t += (fert + atmo) * area_ha / 1000.0
                    tot_n_harvest_t += res["n_harvest_kg_ha"] * area_ha / 1000.0
                    tot_n_gas_t += res["n_loss_gas_kg_ha"] * area_ha / 1000.0
                    tot_percn_t += res["percn_kg_ha"] * area_ha / 1000.0

                tot_rain_mm += rain

                # 河道变蓄量演进 (route.f -> rtday.f)
                v_tot = v_stored_m3 + q_in_m3
                v_out_m3 = sc * v_tot
                v_stored_m3 = v_tot - v_out_m3

                # 河内 QUAL2E 四形态氮简化联动 (watqual.f)
                theta_t = 1.047 ** (temp_c - 20.0)
                tot_orgn = rch_orgn_kg + orgn_in_kg
                tot_nh4 = rch_nh4_kg + nh4_in_kg
                tot_no2 = rch_no2_kg
                tot_no3 = rch_no3_kg + no3_in_kg

                hydrolysis = min(tot_orgn * 0.08 * theta_t, tot_orgn)
                settling = min((tot_orgn - hydrolysis) * 0.04, tot_orgn - hydrolysis)
                tot_orgn -= (hydrolysis + settling)

                tot_nh4 += hydrolysis
                nit1 = min(tot_nh4 * 0.25 * theta_t, tot_nh4)
                tot_nh4 -= nit1
                tot_no2 += nit1

                nit2 = min(tot_no2 * 0.65 * theta_t, tot_no2)
                tot_no2 -= nit2
                tot_no3 += nit2

                tot_no3 -= tot_no3 * (0.04 * theta_t)

                out_orgn_kg, out_nh4_kg, out_no2_kg, out_no3_kg = sc * tot_orgn, sc * tot_nh4, sc * tot_no2, sc * tot_no3
                rch_orgn_kg, rch_nh4_kg, rch_no2_kg, rch_no3_kg = tot_orgn - out_orgn_kg, tot_nh4 - out_nh4_kg, tot_no2 - out_no2_kg, tot_no3 - out_no3_kg

                m_q_m3 += v_out_m3
                m_no3_t += (out_no3_kg + out_no2_kg) / 1000.0
                m_nh4_t += out_nh4_kg / 1000.0
                m_orgn_t += out_orgn_kg / 1000.0

            tot_out_no3_t += m_no3_t
            tot_out_nh4_t += m_nh4_t
            tot_out_orgn_t += m_orgn_t
            monthly_boundary.append({
                "month": m_idx, "q_m3_s": m_q_m3 / (nd * 86400.0),
                "no3_t": m_no3_t, "nh4_t": m_nh4_t, "orgn_t": m_orgn_t, "din_t": m_no3_t + m_nh4_t,
            })

    end_water_mm = sum((h.sw_mm + h.aq_sh_mm + vadose_storage_mm(h)) * h.area_km2 for h in hrus) / total_area_km2
    delta_s_mm = end_water_mm - init_water_mm
    wb_err = tot_rain_mm - (tot_et_mm + tot_q_mm + tot_deep_mm + delta_s_mm)
    tot_out_tn_t = tot_out_no3_t + tot_out_nh4_t + tot_out_orgn_t
    retention_pct = (1.0 - tot_out_tn_t / tot_n_input_t) * 100.0
    leach_share_pct = (tot_percn_t / (tot_n_gas_t + tot_n_harvest_t + tot_percn_t)) * 100.0

    print("=" * 72)
    print("1) 第 2 年陆面水量平衡闭合检验 (Water Balance Closure Check)")
    print("=" * 72)
    print(f"年总降雨: {tot_rain_mm:7.1f} mm | ET: {tot_et_mm:7.1f} mm | 产水出流: {tot_q_mm:7.1f} mm | "
          f"深层漏失: {tot_deep_mm:6.1f} mm | 蓄水变化ΔS: {delta_s_mm:+6.1f} mm | 闭合误差: {wb_err:+.2f} mm")
    print("\n" + "=" * 72)
    print("2) 韩江风格流域氮收支总账 (对照 Xiang et al., 2025 结果结构)")
    print("=" * 72)
    print(f"陆面外部总氮输入 (施肥+大气沉降): {tot_n_input_t:10.1f} t N/yr")
    print(f"土壤垂向硝态氮淋溶 (nlch.f percn): {tot_percn_t:10.1f} t N/yr (占氮去除/迁移路径 {leach_share_pct:.1f}%)")
    print(f"气态损失+地下水衰减 (denit+vol+gw): {tot_n_gas_t:10.1f} t N/yr")
    print(f"作物收获移出:                     {tot_n_harvest_t:10.1f} t N/yr")
    print(f"入海河口总氮输出 (NO3+NH4+OrgN):  {tot_out_tn_t:10.1f} t N/yr (其中 DIN = {tot_out_no3_t + tot_out_nh4_t:.1f} t)")
    print(f"流域综合截留率 (Retention Rate):  {retention_pct:9.1f} %   (入海比例: {100.0 - retention_pct:.1f}%)")
    print("\n" + "=" * 72)
    print("3) SWAT -> ECOMSED/WASP5 淡水端逐月边界接口表 (River-Mouth Boundary)")
    print("=" * 72)
    print(f"{'月份':>4s} | {'流量(m3/s)':>10s} | {'NO3+NO2(t)':>10s} | {'NH4(t)':>8s} | {'DIN(t)':>9s} | {'OrgN(t)':>9s}")
    print("-" * 68)
    for row in monthly_boundary:
        print(f"{row['month']:4d} | {row['q_m3_s']:10.1f} | {row['no3_t']:10.1f} | "
              f"{row['nh4_t']:8.1f} | {row['din_t']:9.1f} | {row['orgn_t']:9.1f}")


if __name__ == "__main__":
    run_hanjiang_demo()
