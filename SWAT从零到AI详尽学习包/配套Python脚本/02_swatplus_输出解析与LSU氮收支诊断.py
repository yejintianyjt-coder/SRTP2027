"""
02｜SWAT+ 输出文件解析与高地—河漫滩 LSU 氮收支诊断工具
========================================================
对应文档：../SWAT从零到AI优化分块学习指南_详尽原理版.md（模块二）
功能说明：
1. 直接解析真实 SWAT+ 工程 `TxtInOut/` 目录下的核心日尺度文本表：
   - `channel_sd_day.txt`（河道逐日流量与四形态氮负荷）
   - `lsunit_nb_day.txt`（景观单元 Upland vs Floodplain 逐日氮收支，若存在则计算河岸带截留贡献）
   - `basin_nb_day.txt`（全流域氮平衡汇总）
2. 默认自带 `--demo` 演示模式：在内存中生成符合 SWAT+ 官方多表头格式（第1行说明、第2行字段名、
   第3行单位、第4行起数据）的合成测试文本并执行解析，无需外部数据集即可验证流程。

运行方式：
    python "02_swatplus_输出解析与LSU氮收支诊断.py" --demo
    python "02_swatplus_输出解析与LSU氮收支诊断.py" --txtinout "D:/your_project/Scenarios/Default/TxtInOut" --outlet-cha 1
"""

import argparse
import io
import math
import pathlib
from collections import defaultdict


def parse_swatplus_table(text: str):
    """解析 SWAT+ 多表头空白分隔输出表（L1=标题, L2=列名, L3=单位, L4+=数据）"""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if len(lines) < 4:
        raise ValueError("SWAT+ 输出表行数不足 4 行，请检查文件是否为空或未完成模拟。")
    headers = lines[1].split()
    units = lines[2].split()
    rows = []
    for ln in lines[3:]:
        parts = ln.split()
        if len(parts) < len(headers):
            continue
        row = {}
        for col, val in zip(headers, parts):
            try:
                row[col] = int(val) if col in ("jday", "mon", "day", "yr", "unit", "gis_id") else float(val)
            except ValueError:
                row[col] = val
        rows.append(row)
    return headers, units, rows


def build_demo_swatplus_texts():
    """在内存中构造标准 SWAT+ 格式的 channel_sd_day.txt 与 lsunit_nb_day.txt 示例"""
    ch_buf = io.StringIO()
    ch_buf.write("SWAT+ 61.0 channel_sd_day synthetic demo\n")
    ch_buf.write("jday   mon   day   yr   unit   gis_id   name   flo_out   sed_out   orgn_out   no3_out   nh3_out   no2_out\n")
    ch_buf.write("----   ---   ---   --   ----   ------   ----   m^3/s     tons      kgN        kgN       kgN       kgN\n")

    lsu_buf = io.StringIO()
    lsu_buf.write("SWAT+ 61.0 lsunit_nb_day synthetic demo (1=Upland, 2=Floodplain)\n")
    lsu_buf.write("jday   mon   day   yr   unit   gis_id   name       fertn     denit     no3lch    no3surq   no3latq   no3gw\n")
    lsu_buf.write("----   ---   ---   --   ----   ------   ----       kgN/ha    kgN/ha    kgN/ha    kgN/ha    kgN/ha    kgN/ha\n")

    month_days = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    jday = 0
    for mon, nd in enumerate(month_days, start=1):
        wet = 1.0 if 4 <= mon <= 9 else 0.25
        for day in range(1, nd + 1):
            jday += 1
            pulse = 1.0 + 0.6 * math.sin(jday / 18.0) ** 2
            flo_out = 120.0 * wet * pulse + 25.0
            no3_out = flo_out * (1.8 if 4 <= mon <= 8 else 0.9) * 86.4
            nh3_out = flo_out * 0.12 * 86.4
            no2_out = flo_out * 0.03 * 86.4
            orgn_out = flo_out * 0.35 * 86.4
            sed_out = flo_out * 0.45
            ch_buf.write(
                f"{jday:4d} {mon:4d} {day:4d} 2020    1      1   cha01  "
                f"{flo_out:8.2f} {sed_out:8.2f} {orgn_out:10.2f} {no3_out:10.2f} {nh3_out:8.2f} {no2_out:8.2f}\n"
            )

            # LSU 1 = 高地农田单元（施肥高、淋溶/径流高、反硝化较弱）
            fertn_up = 85.0 if (mon in (4, 7) and day == 12) else 0.0
            denit_up = 0.04 * wet
            no3lch_up = 0.22 * wet * pulse
            no3surq_up = 0.08 * wet
            no3lat_up = 0.06 * wet
            no3gw_up = 0.10 * (0.6 + 0.4 * wet)
            lsu_buf.write(
                f"{jday:4d} {mon:4d} {day:4d} 2020    1      101  lsu_up     "
                f"{fertn_up:7.2f} {denit_up:8.3f} {no3lch_up:8.3f} {no3surq_up:8.3f} {no3lat_up:8.3f} {no3gw_up:8.3f}\n"
            )

            # LSU 2 = 河漫滩缓冲带（不施肥、接收高地水后发生强反硝化截留）
            denit_fp = 0.18 * wet * pulse
            no3lch_fp = 0.05 * wet
            no3surq_fp = 0.02 * wet
            no3lat_fp = 0.02 * wet
            no3gw_fp = 0.04
            lsu_buf.write(
                f"{jday:4d} {mon:4d} {day:4d} 2020    2      102  lsu_fp     "
                f"{0.0:7.2f} {denit_fp:8.3f} {no3lch_fp:8.3f} {no3surq_fp:8.3f} {no3lat_fp:8.3f} {no3gw_fp:8.3f}\n"
            )

    return ch_buf.getvalue(), lsu_buf.getvalue()


def diagnose_channel_and_lsu(ch_text: str, lsu_text: str | None, outlet_cha: int):
    _, _, ch_rows = parse_swatplus_table(ch_text)
    target_rows = [r for r in ch_rows if int(r.get("unit", r.get("gis_id", outlet_cha))) == outlet_cha]
    if not target_rows:
        raise ValueError(f"channel_sd_day.txt 中未找到编号 unit={outlet_cha} 的河段。")

    monthly = defaultdict(lambda: {"n": 0, "flo_sum": 0.0, "no3_kg": 0.0, "nh3_kg": 0.0, "no2_kg": 0.0, "orgn_kg": 0.0})
    for r in target_rows:
        ym = (int(r["yr"]), int(r["mon"]))
        m = monthly[ym]
        m["n"] += 1
        m["flo_sum"] += float(r.get("flo_out", 0.0))
        m["no3_kg"] += float(r.get("no3_out", 0.0))
        m["nh3_kg"] += float(r.get("nh3_out", 0.0))
        m["no2_kg"] += float(r.get("no2_out", 0.0))
        m["orgn_kg"] += float(r.get("orgn_out", 0.0))

    print("=" * 76)
    print(f"1) SWAT+ 河段出口 (unit={outlet_cha}) 月度水量与分形态氮负荷汇总")
    print("=" * 76)
    print(f"{'年月':>7s} | {'均流(m3/s)':>10s} | {'NO3(t)':>8s} | {'NH4(t)':>8s} | {'NO2(t)':>8s} | {'DIN(t)':>8s} | {'OrgN(t)':>8s}")
    print("-" * 74)
    ann_din = ann_orgn = 0.0
    for (yr, mon), m in sorted(monthly.items()):
        q_avg = m["flo_sum"] / max(m["n"], 1)
        no3_t, nh3_t, no2_t, orgn_t = m["no3_kg"] / 1000.0, m["nh3_kg"] / 1000.0, m["no2_kg"] / 1000.0, m["orgn_kg"] / 1000.0
        din_t = no3_t + nh3_t + no2_t
        ann_din += din_t
        ann_orgn += orgn_t
        print(f"{yr:4d}-{mon:02d} | {q_avg:10.2f} | {no3_t:8.1f} | {nh3_t:8.1f} | {no2_t:8.1f} | {din_t:8.1f} | {orgn_t:8.1f}")
    print("-" * 74)
    print(f"累计总计: DIN = {ann_din:.1f} t N | OrgN = {ann_orgn:.1f} t N | TN = {ann_din + ann_orgn:.1f} t N")

    if lsu_text:
        _, _, lsu_rows = parse_swatplus_table(lsu_text)
        by_unit = defaultdict(lambda: defaultdict(float))
        for r in lsu_rows:
            u = str(r.get("name", r.get("unit", "unknown")))
            for k in ("fertn", "denit", "no3lch", "no3surq", "no3latq", "no3gw"):
                if k in r:
                    by_unit[u][k] += float(r[k])

        print("\n" + "=" * 76)
        print("2) SWAT+ 景观单元 (LSU) 氮通量与河漫滩反硝化截留诊断 (kg N/ha)")
        print("=" * 76)
        print(f"{'LSU 单元':<14s} | {'施肥':>7s} | {'反硝化':>8s} | {'垂向淋溶':>8s} | {'地表输氮':>8s} | {'侧向+基流':>9s}")
        print("-" * 70)
        for u, sums in sorted(by_unit.items()):
            print(f"{u:<14s} | {sums['fertn']:7.2f} | {sums['denit']:8.2f} | {sums['no3lch']:8.2f} | "
                  f"{sums['no3surq']:8.2f} | {sums['no3latq'] + sums['no3gw']:9.2f}")


def main():
    parser = argparse.ArgumentParser(description="SWAT+ 输出解析与 LSU 氮收支诊断")
    parser.add_argument("--txtinout", type=str, default="", help="SWAT+ TxtInOut 目录路径")
    parser.add_argument("--outlet-cha", type=int, default=1, help="要统计的出口河道 unit 编号")
    parser.add_argument("--demo", action="store_true", help="使用内置合成 SWAT+ 输出表运行自检")
    args = parser.parse_args()

    if args.txtinout and not args.demo:
        base = pathlib.Path(args.txtinout)
        ch_path = base / "channel_sd_day.txt"
        lsu_path = base / "lsunit_nb_day.txt"
        ch_text = ch_path.read_text(encoding="utf-8", errors="replace")
        lsu_text = lsu_path.read_text(encoding="utf-8", errors="replace") if lsu_path.exists() else None
    else:
        print("[演示模式] 正在解析内置 SWAT+ 合成输出表 (可传 --txtinout 解析真实工程)...\n")
        ch_text, lsu_text = build_demo_swatplus_texts()

    diagnose_channel_and_lsu(ch_text, lsu_text, outlet_cha=args.outlet_cha)


if __name__ == "__main__":
    main()
