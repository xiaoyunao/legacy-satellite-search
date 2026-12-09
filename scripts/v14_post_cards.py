"""Build the private follow-up cards from per-object aggregates, after human review."""

import argparse
import csv
import json
from pathlib import Path


def number(value, digits=2):
    return f"{float(value):.{digits}f}" if value else "缺项"


def cards(directory):
    with (directory / "private_master.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    follow = [r for r in rows if r["disposition"] == "photometric_follow_up"]
    follow.sort(key=lambda r: (int(r["z_sources"]) == 0, -int(r["control_N"]), r["number"]))
    lines = [
        "# DR11 私有跟进卡",
        "",
        "固定原编号。角尺度为 C 拟合的圆化半光半径。每个比较位置用同样的 45 个局部模板，自身取最高 TS 后计一次；一个模板或一颗星均不算一次背景试验。",
        "",
    ]
    for r in follow:
        counts = json.loads(r["counts_core_off_matched"])
        span = {
            k: [round(x, 3) for x in v] for k, v in json.loads(r["grid_delta_TS_2_envelope"]).items()
        }
        bright = counts["bright_cmd"]
        projected = (
            float(r["known_offset_arcmin"]) / float(r["nearest_known_rh"])
            if r["nearest_known_rh"]
            else None
        )
        dist = 10 ** ((float(r["dm"]) - 10) / 5)
        lines.extend(
            [
                f"## {r['number']} · ({number(r['ra_deg'],5)}°, {number(r['dec_deg'],5)}°) ICRS",
                "",
                f"- 固定 C 解为 μ={r['dm']}（{dist:.1f} kpc），半光半径 {number(r['rh_arcmin'])}′（{number(r['rh_pc'],1)} pc）。原 TS {number(r['C_TS'])}，去前三星 {number(r['drop3'])}，有效成员数 {number(r['neff'])}。",
                f"- 核心 CMD {counts['cmd']['on']} 星，原环带净超额 {counts['cmd']['excess']:.1f}，条件匹配扇区净超额 {counts['cmd']['matched_excess']:.1f}。加亮 0.5 mag 后核心 {bright['on']} 星，匹配净超额 {bright['matched_excess']:.1f}。扩展源 CMD 匹配净超额 {counts['ext_cmd']['matched_excess']:.1f}。",
                f"- 替换空间背景后 TS {number(r['matched_TS'])}。用相同局部 CMD 背景算法，基线/亮限 TS 为 {number(r['local_baseline_TS'])}/{number(r['brighter_TS'])}。原生前三星有 {r['measured_bands_on_top3']}/6 张可测 gr 图，{r['suspicious_band_stamps']} 张触及残差警戒。",
                f"- 局部网格 ΔTS≤2 的距模范围 {span.get('dm')}，角半径范围 {span.get('rh')}′。最佳点位于距模/半径网格边界分别为 {r['grid_argmax_on_DM_boundary']}/{r['grid_argmax_on_size_boundary']}。这些是局部敏感性范围，边界方向的误差尚未封闭。",
                f"- 同条件非重叠天空对照 {r['control_k']}/{r['control_N']} 达到本目标的局部最大值，经验尾部分辨率 {number(r['control_fraction'],3)}。可核验 z 测量中 {r['z_within_2']}/{r['z_sources']} 颗在模型预测 2σ 内（0/0 表示缺少可用通带模型）。",
                f"- 最近已知恒星系统 {r['nearest']}，角距 {number(r['known_offset_arcmin'],1)}′"
                + (f"，约 {projected:.1f} 个文献半光半径。" if projected else "。")
                + f"最近相交查询范围内的 SGA 椭圆归一化距离 {number(r['sga_radius'])}。",
                "- 下一项判别检验："
                + (
                    "沿已知宿主等距线匹配前景，比较同距离的星族是否沿宿主连续延伸。"
                    if projected and projected < 5
                    else "在固定中心、距模和比较环下获得独立更深的双带恒星测光，检验是否出现更多同序列的空间集中成员。"
                ),
                "",
            ]
        )
    lines.extend(
        [
            "## 原有备注与对照",
            "",
            "| 编号 | 人工 assessment | 统一处置 | 最近已知恒星系统及角距 | C TS / 去前三 | 匹配净 CMD / 扩展 CMD |",
            "|---|---:|---|---|---:|---:|",
        ]
    )
    for r in rows:
        if (
            r["number"]
            not in {
                "9",
                "70",
                "110",
                "1",
                "12",
                "20",
                "28",
                "50",
                "S01",
                "S28",
                "S09",
                "S13",
                "S35",
                "S40",
            }
            and not r["known_control"]
        ):
            continue
        lines.append(
            f"| {r['number']} | {r['assessment']} | {r['disposition']} | {r['nearest']}，{number(r['known_offset_arcmin'],1)}′ | {number(r['C_TS'])} / {number(r['drop3'])} | {number(r['matched_cmd_excess'])} / {number(r['matched_extended_excess'])} |"
        )
    (directory / "follow_up_cards.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    cards(parser.parse_args().directory)
