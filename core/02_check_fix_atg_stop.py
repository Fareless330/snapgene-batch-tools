# -*- coding: utf-8 -*-
"""
02_check_fix_atg_stop.py

SnapGene .dna 起始/终止密码子批量检查与安全修正
Batch ATG / Stop-Codon Check and Safe Fix for SnapGene .dna

核心规则 / Core rules
---------------------
1. 起始密码子 / Start codon
   - 如果前 3 bp 是 ATG（忽略大小写），保持不变。
     If the first 3 bp are ATG (case-insensitive), keep unchanged.
   - 否则记录实际开头 3 bp，并在 5' 端补小写 atg。
     Otherwise record the actual first 3 bp and prepend lowercase atg.

2. 终止密码子 / Stop codon
   - TAA / TAG / TGA 均视为合法终止密码子。
     TAA / TAG / TGA are all accepted as valid stop codons.
   - 否则记录实际结尾 3 bp，并在 3' 端补小写 taa。
     Otherwise record the actual last 3 bp and append lowercase taa.

3. 阅读框 / Reading frame
   - 如果原始长度不是 3 的倍数，状态记为 CHECK，不自动修改。
     If the original length is not divisible by 3, mark CHECK and do not edit.
   - 增加 3 或 6 bp 无法修复原本的 frame remainder。
     Adding 3 or 6 bp cannot repair an existing frame remainder.

4. 已有注释 / Existing annotations
   - 若需要插入碱基，但文件已经有 Feature 或 Primer，则 SKIP。
     If editing is required but Features/Primers already exist, mark SKIP.
   - 这是为了避免静默造成注释和结合位点坐标偏移。
     This avoids silently shifting annotation/binding-site coordinates.

5. 大小写 / Case preservation
   - 原序列大小写保留；人工补入的 atg / taa 必须保持小写并回读验证。
     Existing case is preserved; added atg / taa remain lowercase and are verified.

使用 / Usage
------------
    python 02_check_fix_atg_stop.py
    python 02_check_fix_atg_stop.py --input DNA_input --output DNA_fixed

依赖 / Dependencies
-------------------
    pip install -U sgffp openpyxl

API 测试目标 / Tested API target: sgffp 0.22.1
"""

from __future__ import annotations

import argparse
import shutil
import sys
import traceback
from pathlib import Path

try:
    from sgffp import SgffReader, SgffWriter
except ImportError:
    print("ERROR: sgffp is not installed. Run: pip install -U sgffp")
    sys.exit(1)

try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
except ImportError:
    print("ERROR: openpyxl is not installed. Run: pip install -U openpyxl")
    sys.exit(1)

VALID_STOP_CODONS = {"TAA", "TAG", "TGA"}
ADDED_START_CODON = "atg"
ADDED_STOP_CODON = "taa"



def clean_path_text(text: str) -> str:
    """清理从 Windows 资源管理器复制的路径（包括首尾引号）。
    Clean a path pasted from Windows Explorer, including surrounding quotes."""
    text = text.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {"\"", "'"}:
        text = text[1:-1].strip()
    return text


def prompt_path(prompt: str, default: Path) -> Path:
    """交互式询问路径；直接按 Enter 使用显示的默认值。
    Ask for a path interactively; Enter accepts the displayed default."""
    print()
    print(prompt)
    print(f"直接按 Enter 使用默认路径：{default}")
    raw = input("> " )
    cleaned = clean_path_text(raw)
    return Path(cleaned) if cleaned else default

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Check/fix ATG and stop codons in SnapGene .dna coding sequences."
    )
    parser.add_argument(
        "--input", type=Path, default=None,
        help="Input folder. If omitted, the script asks interactively.",
    )
    parser.add_argument(
        "--output", type=Path, default=None,
        help="Output folder. If omitted, the script asks interactively.",
    )
    parser.add_argument("--debug", action="store_true", help="Print full traceback when a file fails")
    return parser.parse_args()


def count_features(sgff) -> int:
    try:
        return len(sgff.features) if sgff.has_features else 0
    except Exception:
        return 0


def count_primers(sgff) -> int:
    try:
        return len(sgff.primers) if sgff.has_primers else 0
    except Exception:
        return 0


def copy_unchanged(src: Path, dst: Path) -> None:
    shutil.copy2(src, dst)


def process_file(dna_file: Path, output_dir: Path, debug: bool = False) -> dict[str, object]:
    output_file = output_dir / dna_file.name
    result: dict[str, object] = {
        "文件名": dna_file.name,
        "原始长度_bp": "",
        "长度除以3余数": "",
        "长度是否3的倍数": "",
        "原始开头3bp": "",
        "是否ATG开头": "",
        "是否补ATG": "",
        "补入起始序列": "",
        "原始结尾3bp": "",
        "是否正常终止密码子": "",
        "是否补TAA": "",
        "补入终止序列": "",
        "理论补入后长度_bp": "",
        "修改后开头6bp": "",
        "修改后结尾6bp": "",
        "修改后长度_bp": "",
        "增加碱基数": "",
        "Feature数量": "",
        "Primer数量": "",
        "Topology": "",
        "输出文件": "",
        "小写补入序列验证": "",
        "状态": "",
        "备注": "",
    }

    try:
        sgff = SgffReader.from_file(dna_file)
        original = str(sgff.sequence.value)
        if not original:
            result["状态"] = "FAIL"
            result["备注"] = "DNA序列为空"
            return result

        try:
            result["Topology"] = str(sgff.sequence.topology)
        except Exception:
            result["Topology"] = ""

        length = len(original)
        feature_count = count_features(sgff)
        primer_count = count_primers(sgff)
        result["原始长度_bp"] = length
        result["Feature数量"] = feature_count
        result["Primer数量"] = primer_count

        if length < 3:
            result["状态"] = "FAIL"
            result["备注"] = "序列长度小于3 bp，无法判断密码子"
            return result

        remainder = length % 3
        result["长度除以3余数"] = remainder
        result["长度是否3的倍数"] = "是" if remainder == 0 else "否"

        original_start_exact = original[:3]
        original_end_exact = original[-3:]
        start_upper = original_start_exact.upper()
        end_upper = original_end_exact.upper()
        result["原始开头3bp"] = original_start_exact
        result["原始结尾3bp"] = original_end_exact

        start_ok = start_upper == "ATG"
        stop_ok = end_upper in VALID_STOP_CODONS
        needs_start = not start_ok
        needs_stop = not stop_ok
        planned_added = (3 if needs_start else 0) + (3 if needs_stop else 0)

        result["是否ATG开头"] = "是" if start_ok else "否"
        result["是否正常终止密码子"] = "是" if stop_ok else "否"
        result["是否补ATG"] = "否" if start_ok else "是"
        result["是否补TAA"] = "否" if stop_ok else "是"
        result["补入起始序列"] = "" if start_ok else ADDED_START_CODON
        result["补入终止序列"] = "" if stop_ok else ADDED_STOP_CODON
        result["理论补入后长度_bp"] = length + planned_added

        if remainder != 0:
            copy_unchanged(dna_file, output_file)
            result["修改后开头6bp"] = original[:6]
            result["修改后结尾6bp"] = original[-6:]
            result["修改后长度_bp"] = length
            result["增加碱基数"] = 0
            result["输出文件"] = output_file.name
            result["小写补入序列验证"] = "未修改"
            result["状态"] = "CHECK"
            result["备注"] = (
                f"原始长度 {length} bp，除以3余 {remainder}；"
                f"如果仅按起止密码子规则补入，理论长度为 {length + planned_added} bp，"
                f"余数仍为 {(length + planned_added) % 3}。"
                f"原始开头={original_start_exact}，原始结尾={original_end_exact}。"
                "存在阅读框问题，因此不自动补atg/taa；原文件已复制到输出目录。"
            )
            return result

        needs_edit = needs_start or needs_stop

        if needs_edit and (feature_count > 0 or primer_count > 0):
            copy_unchanged(dna_file, output_file)
            result["修改后开头6bp"] = original[:6]
            result["修改后结尾6bp"] = original[-6:]
            result["修改后长度_bp"] = length
            result["增加碱基数"] = 0
            result["输出文件"] = output_file.name
            result["小写补入序列验证"] = "未修改"
            result["状态"] = "SKIP"
            result["备注"] = (
                f"需要补入碱基，但检测到 {feature_count} 个Feature、{primer_count} 个Primer。"
                "为避免注释/引物坐标错位，未自动修改；原文件已复制到输出目录。"
            )
            return result

        if not needs_edit:
            copy_unchanged(dna_file, output_file)
            result["修改后开头6bp"] = original[:6]
            result["修改后结尾6bp"] = original[-6:]
            result["修改后长度_bp"] = length
            result["增加碱基数"] = 0
            result["输出文件"] = output_file.name
            result["小写补入序列验证"] = "无需补入"
            result["状态"] = "PASS"
            result["备注"] = f"ATG起始且以合法终止密码子 {end_upper} 结束，无需修改。"
            return result

        new_sequence = original
        notes: list[str] = []
        if needs_start:
            new_sequence = ADDED_START_CODON + new_sequence
            notes.append(f"原5'端={original_start_exact}，已补小写{ADDED_START_CODON}")
        if needs_stop:
            new_sequence = new_sequence + ADDED_STOP_CODON
            notes.append(f"原3'端={original_end_exact}，已补小写{ADDED_STOP_CODON}")

        # Keep the original SnapGene object and only replace the sequence.
        # This preserves topology and unrelated metadata/blocks better than SgffObject.new().
        sgff.set_sequence(new_sequence, operation="replace", record_history=False)
        SgffWriter.to_file(sgff, output_file, preserve=True)
        verify_sgff = SgffReader.from_file(output_file)
        verified = str(verify_sgff.sequence.value)

        if verified != new_sequence:
            raise RuntimeError("输出.dna重新读取后与预期序列不完全一致（含大小写）")
        if verified[:3].upper() != "ATG":
            raise RuntimeError("输出序列仍不是ATG开头")
        if verified[-3:].upper() not in VALID_STOP_CODONS:
            raise RuntimeError("输出序列仍没有合法终止密码子")
        if needs_start and verified[:3] != ADDED_START_CODON:
            raise RuntimeError("补入的5' atg未保持小写")
        if needs_stop and verified[-3:] != ADDED_STOP_CODON:
            raise RuntimeError("补入的3' taa未保持小写")

        try:
            original_topology = str(result["Topology"])
            verified_topology = str(verify_sgff.sequence.topology)
            if original_topology and verified_topology != original_topology:
                raise RuntimeError(
                    f"Topology发生变化：原={original_topology}，输出={verified_topology}"
                )
        except AttributeError:
            pass

        checks: list[str] = []
        if needs_start:
            checks.append("5' atg小写保留")
        if needs_stop:
            checks.append("3' taa小写保留")

        result["修改后开头6bp"] = verified[:6]
        result["修改后结尾6bp"] = verified[-6:]
        result["修改后长度_bp"] = len(verified)
        result["增加碱基数"] = planned_added
        result["输出文件"] = output_file.name
        result["小写补入序列验证"] = "；".join(checks)
        result["状态"] = "PASS"
        result["备注"] = "；".join(notes) + "；保留原SnapGene对象并验证序列/Topology。"
        return result

    except Exception as exc:
        if debug:
            traceback.print_exc()
        result["状态"] = "FAIL"
        result["备注"] = f"{type(exc).__name__}: {exc}"
        return result


def write_report(results: list[dict[str, object]], report_file: Path) -> None:
    headers = [
        "文件名", "原始长度_bp", "长度除以3余数", "长度是否3的倍数",
        "原始开头3bp", "是否ATG开头", "是否补ATG", "补入起始序列",
        "原始结尾3bp", "是否正常终止密码子", "是否补TAA", "补入终止序列",
        "理论补入后长度_bp", "修改后开头6bp", "修改后结尾6bp", "修改后长度_bp",
        "增加碱基数", "Feature数量", "Primer数量", "Topology", "输出文件",
        "小写补入序列验证", "状态", "备注",
    ]
    wb = Workbook()
    ws = wb.active
    ws.title = "ATG_Stop检查"
    ws.append(headers)

    header_fill = PatternFill("solid", fgColor="D9EAF7")
    status_fills = {
        "PASS": PatternFill("solid", fgColor="C6EFCE"),
        "CHECK": PatternFill("solid", fgColor="FFEB9C"),
        "SKIP": PatternFill("solid", fgColor="FCE4D6"),
        "FAIL": PatternFill("solid", fgColor="FFC7CE"),
    }
    for cell in ws[1]:
        cell.font = Font(bold=True)
        cell.fill = header_fill
        cell.alignment = Alignment(horizontal="center", vertical="center")

    for result in results:
        ws.append([result.get(h, "") for h in headers])
        row = ws.max_row
        for column_name in ("补入起始序列", "补入终止序列"):
            col = headers.index(column_name) + 1
            if ws.cell(row, col).value:
                ws.cell(row, col).font = Font(bold=True, color="FF0000")
        status_col = headers.index("状态") + 1
        status = str(result.get("状态", ""))
        if status in status_fills:
            ws.cell(row, status_col).fill = status_fills[status]

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    for column_cells in ws.columns:
        letter = get_column_letter(column_cells[0].column)
        max_len = max(len(str(c.value or "")) for c in column_cells)
        ws.column_dimensions[letter].width = min(max(max_len + 3, 12), 60)
    wb.save(report_file)


def main() -> None:
    args = parse_args()
    base_dir = Path(__file__).resolve().parent

    input_path = args.input if args.input is not None else prompt_path(
        "请输入需要检查 / 修正 ATG 和终止密码子的 .dna 文件夹：",
        base_dir / "DNA_input",
    )
    output_path = args.output if args.output is not None else prompt_path(
        "请输入修正后 .dna 的输出文件夹：",
        base_dir / "DNA_fixed",
    )

    input_dir = input_path.expanduser().resolve()
    output_dir = output_path.expanduser().resolve()
    if not input_dir.is_dir():
        print(f"ERROR: input folder does not exist: {input_dir}")
        return
    if input_dir == output_dir:
        print("ERROR: input and output folders must be different to protect source files.")
        return
    output_dir.mkdir(parents=True, exist_ok=True)
    report_file = output_dir / "ATG_stop_check_report.xlsx"
    dna_files = sorted(input_dir.glob("*.dna"))
    if not dna_files:
        print(f"No .dna files found in: {input_dir}")
        return

    results = []
    counts = {"PASS": 0, "CHECK": 0, "SKIP": 0, "FAIL": 0}
    for i, dna_file in enumerate(dna_files, start=1):
        result = process_file(dna_file, output_dir, debug=args.debug)
        results.append(result)
        counts[str(result["状态"])] = counts.get(str(result["状态"]), 0) + 1
        print(f"[{i}/{len(dna_files)}] {dna_file.name}: {result['状态']} | {result['备注']}")

    write_report(results, report_file)
    print("\n" + "=" * 72)
    print(f"Total: {len(dna_files)} | PASS {counts['PASS']} | CHECK {counts['CHECK']} | "
          f"SKIP {counts['SKIP']} | FAIL {counts['FAIL']}")
    print(f"Output: {output_dir}")
    print(f"Report: {report_file}")
    print("=" * 72)


if __name__ == "__main__":
    main()
