# -*- coding: utf-8 -*-
"""
05_extract_primers.py

SnapGene .dna Primer 批量提取与 Excel 导出
Batch Primer Extraction and Excel Export from SnapGene .dna Files

用途 / Purpose
--------------
快速从任意 SnapGene .dna 文件中提取 Primer，既方便引物合成下单，也保留技术核对信息。
Extract ANY primers stored in SnapGene .dna files for fast ordering and technical QC.
本脚本不要求 Primer 名称必须以 _F / _R 结尾，也不要求每个文件只有两条 Primer。
No _F/_R naming convention or fixed primer count is required.

大小写 / Case preservation
--------------------------
Primer 序列和 Annealed bases 完全保留 SnapGene 中的原始大小写，绝不自动 upper()。
Primer sequences and annealed bases preserve the exact stored letter case; no automatic upper().

SnapGene Tm
-----------
本脚本不重新计算 Tm。
This script does NOT recalculate Tm.
只有当 .dna 中保存了可读取的 melting_temperature 时，才导出 SnapGene Tm。
SnapGene Tm is exported only when a readable stored melting_temperature exists in the .dna file.

输出 / Output
-------------
snapgene_primers.xlsx，共两个 Sheet / two sheets:

1. Primer summary
   简洁下单主表 / concise order-friendly table:
   DNA文件 | Primer名称 | 序列 | 长度 | SnapGene Tm (℃)

2. Primer details
   更详细的核对表 / detailed QC table:
   binding-site 数量、链方向、结合范围、Annealed bases、全部 binding sites、状态、备注等。
   binding-site count, strand, range, annealed bases, all sites, status, notes, etc.

使用 / Usage
------------
    python 05_extract_primers.py
    python 05_extract_primers.py --input DNA_input --output D:\\reports

交互模式只需要选择 Excel 保存“文件夹”，文件名自动生成为 snapgene_primers.xlsx。
Interactive mode asks only for the output folder; the Excel file name is generated automatically.

依赖 / Dependencies
-------------------
    pip install -U sgffp openpyxl

API 测试目标 / Tested API target: sgffp 0.22.1
"""

from __future__ import annotations

import argparse
import sys
import traceback
from collections import Counter
from pathlib import Path

try:
    from sgffp import SgffReader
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
        description="Export all Primer information from SnapGene .dna files."
    )
    parser.add_argument(
        "--input", type=Path, default=None,
        help="Input folder. If omitted, the script asks interactively.",
    )
    parser.add_argument(
        "--output", type=Path, default=None,
        help=(
            "Optional output folder or Excel file path. In interactive mode the script "
            "asks only for an output folder and always creates snapgene_primers.xlsx. "
            "If omitted on the command line, the input folder is used."
        ),
    )
    parser.add_argument("--recursive", action="store_true", help="Also scan subfolders")
    parser.add_argument("--debug", action="store_true", help="Print full traceback when a file fails")
    return parser.parse_args()


def safe_string(value) -> str:
    if value is None:
        return ""
    try:
        return str(value)
    except Exception:
        return ""


def format_tm(value) -> float | str:
    if value is None:
        return ""
    try:
        return round(float(value), 2)
    except Exception:
        return ""


def strand_text(strand) -> str:
    if strand == "+":
        return "Top/+"
    if strand == "-":
        return "Bottom/-"
    return safe_string(strand)


def site_range(site) -> str:
    try:
        start = int(site.start)
        end = int(site.end)
    except Exception:
        return ""
    if end >= start:
        return f"{start + 1}-{end}"
    return f"{start + 1}->origin->{end}"


def get_sites(primer) -> list:
    try:
        return list(primer.binding_sites)
    except Exception:
        return []


def site_tm(site) -> float | str:
    try:
        return format_tm(site.melting_temperature)
    except Exception:
        return ""


def primary_site(sites: list):
    if not sites:
        return None
    for site in sites:
        try:
            if not bool(site.simplified):
                return site
        except Exception:
            return site
    return sites[0]


def primary_tm(primer, site) -> float | str:
    if site is not None:
        tm_value = site_tm(site)
        if tm_value != "":
            return tm_value
    try:
        return format_tm(primer.melting_temperature)
    except Exception:
        return ""


def summarize_all_sites(sites: list) -> str:
    parts = []
    for index, site in enumerate(sites, start=1):
        strand = ""
        annealed = ""
        simplified = ""
        try:
            strand = strand_text(site.bound_strand)
        except Exception:
            pass
        try:
            annealed = safe_string(site.annealed_bases)  # preserve case
        except Exception:
            pass
        try:
            simplified = "simplified" if bool(site.simplified) else "detailed"
        except Exception:
            pass
        tm_value = site_tm(site)
        fields = [f"site{index}", strand, site_range(site)]
        if tm_value != "":
            fields.append(f"Tm={tm_value}C")
        if annealed:
            fields.append(f"annealed={annealed}")
        if simplified:
            fields.append(simplified)
        parts.append("; ".join(x for x in fields if x))
    return " | ".join(parts)


def empty_status_row(dna_file: Path, relative_path: str, status: str, note: str) -> dict[str, object]:
    return {
        "DNA文件": dna_file.name,
        "相对路径": relative_path,
        "DNA名称": dna_file.stem,
        "Primer序号": "",
        "Primer名称": "",
        "序列": "",
        "长度": "",
        "Binding site数量": "",
        "主要结合链": "",
        "主要结合范围": "",
        "主要Annealed bases": "",
        "SnapGene stored Tm (C)": "",
        "全部Binding sites": "",
        "状态": status,
        "备注": note,
    }


def extract_file(dna_file: Path, relative_path: str) -> list[dict[str, object]]:
    sgff = SgffReader.from_file(dna_file)
    if not sgff.has_primers:
        return [empty_status_row(dna_file, relative_path, "NO_PRIMER", "该.dna文件中没有Primer")]

    primers = list(sgff.primers)
    rows: list[dict[str, object]] = []
    for index, primer in enumerate(primers, start=1):
        name = safe_string(getattr(primer, "name", "")) or f"Unnamed_Primer_{index}"
        sequence = safe_string(getattr(primer, "sequence", ""))  # DO NOT upper()
        sites = get_sites(primer)
        psite = primary_site(sites)

        strand = ""
        binding_range = ""
        annealed = ""
        if psite is not None:
            try:
                strand = strand_text(psite.bound_strand)
            except Exception:
                pass
            binding_range = site_range(psite)
            try:
                annealed = safe_string(psite.annealed_bases)  # DO NOT upper()
            except Exception:
                pass

        tm_value = primary_tm(primer, psite)
        notes = []
        if not sequence:
            notes.append("Primer序列为空")
        if not sites:
            notes.append("没有可读取的binding site")
        if tm_value == "":
            notes.append("没有可读取的SnapGene stored Tm")

        rows.append({
            "DNA文件": dna_file.name,
            "相对路径": relative_path,
            "DNA名称": dna_file.stem,
            "Primer序号": index,
            "Primer名称": name,
            "序列": sequence,
            "长度": len(sequence),
            "Binding site数量": len(sites),
            "主要结合链": strand,
            "主要结合范围": binding_range,
            "主要Annealed bases": annealed,
            "SnapGene stored Tm (C)": tm_value,
            "全部Binding sites": summarize_all_sites(sites),
            "状态": "OK" if not notes else "WARNING",
            "备注": "；".join(notes),
        })

    return rows


def write_excel(rows: list[dict[str, object]], output_file: Path) -> None:
    """
    Create two sheets:

    Primer summary
        concise table for checking/copying Primer orders;

    Primer details
        full technical information for QC and troubleshooting.
    """
    wb = Workbook()

    # ========================================================
    # Sheet 1: Primer summary
    # ========================================================
    ws_summary = wb.active
    ws_summary.title = "Primer summary"

    summary_headers = [
        "DNA文件",
        "Primer名称",
        "序列",
        "长度",
        "SnapGene Tm (℃)",
    ]
    ws_summary.append(summary_headers)

    # Only actual primers go into the concise summary sheet.
    primer_rows = [
        row for row in rows
        if row.get("Primer名称") and row.get("序列")
    ]

    for row in primer_rows:
        ws_summary.append([
            row.get("DNA文件", ""),
            row.get("Primer名称", ""),
            row.get("序列", ""),
            row.get("长度", ""),
            row.get("SnapGene stored Tm (C)", ""),
        ])

    # ========================================================
    # Sheet 2: Primer details
    # ========================================================
    ws_details = wb.create_sheet("Primer details")

    detail_headers = [
        "DNA文件",
        "相对路径",
        "DNA名称",
        "Primer序号",
        "Primer名称",
        "序列",
        "长度",
        "SnapGene Tm (℃)",
        "Binding site数量",
        "主要结合链",
        "主要结合范围",
        "主要Annealed bases",
        "全部Binding sites",
        "状态",
        "备注",
    ]
    ws_details.append(detail_headers)

    detail_key_map = {
        "SnapGene Tm (℃)": "SnapGene stored Tm (C)",
    }

    for row in rows:
        ws_details.append([
            row.get(detail_key_map.get(header, header), "")
            for header in detail_headers
        ])

    # ========================================================
    # Styles
    # ========================================================
    header_fill = PatternFill("solid", fgColor="D9EAF7")
    warn_fill = PatternFill("solid", fgColor="FFF2CC")
    error_fill = PatternFill("solid", fgColor="F4CCCC")
    no_primer_fill = PatternFill("solid", fgColor="E7E6E6")
    duplicate_fill = PatternFill("solid", fgColor="FCE4D6")
    warn_font = Font(color="C65911", bold=True)
    error_font = Font(color="9C0006", bold=True)

    for ws in (ws_summary, ws_details):
        for cell in ws[1]:
            cell.font = Font(bold=True)
            cell.fill = header_fill
            cell.alignment = Alignment(horizontal="center", vertical="center")
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions

    # Duplicate Primer names are worth flagging before ordering.
    name_counts = Counter(
        str(row.get("Primer名称", ""))
        for row in primer_rows
        if row.get("Primer名称")
    )

    for row_number in range(2, ws_summary.max_row + 1):
        primer_name = ws_summary.cell(row=row_number, column=2).value
        if primer_name and name_counts.get(str(primer_name), 0) > 1:
            for cell in ws_summary[row_number]:
                cell.fill = duplicate_fill

    status_col = detail_headers.index("状态") + 1
    for row_number in range(2, ws_details.max_row + 1):
        status = ws_details.cell(row=row_number, column=status_col).value

        if status == "WARNING":
            for cell in ws_details[row_number]:
                cell.fill = warn_fill
                cell.font = warn_font
        elif status == "ERROR":
            for cell in ws_details[row_number]:
                cell.fill = error_fill
                cell.font = error_font
        elif status == "NO_PRIMER":
            for cell in ws_details[row_number]:
                cell.fill = no_primer_fill

    # Tm formatting.
    summary_tm_col = summary_headers.index("SnapGene Tm (℃)") + 1
    for row_number in range(2, ws_summary.max_row + 1):
        cell = ws_summary.cell(row=row_number, column=summary_tm_col)
        if isinstance(cell.value, float):
            cell.number_format = "0.00"

    detail_tm_col = detail_headers.index("SnapGene Tm (℃)") + 1
    for row_number in range(2, ws_details.max_row + 1):
        cell = ws_details.cell(row=row_number, column=detail_tm_col)
        if isinstance(cell.value, float):
            cell.number_format = "0.00"

    # Summary sheet deliberately stays compact for fast copy/paste.
    ws_summary.column_dimensions["A"].width = 34
    ws_summary.column_dimensions["B"].width = 34
    ws_summary.column_dimensions["C"].width = 55
    ws_summary.column_dimensions["D"].width = 12
    ws_summary.column_dimensions["E"].width = 20

    # Details sheet may be wider because it is for QC.
    for column_cells in ws_details.columns:
        letter = get_column_letter(column_cells[0].column)
        max_len = max(len(str(c.value or "")) for c in column_cells)
        ws_details.column_dimensions[letter].width = min(max(max_len + 3, 12), 70)

    output_file.parent.mkdir(parents=True, exist_ok=True)
    wb.save(output_file)


def main() -> None:
    args = parse_args()
    base_dir = Path(__file__).resolve().parent

    input_path = args.input if args.input is not None else prompt_path(
        "请输入包含 Primer 的 .dna 文件夹：",
        base_dir / "DNA_input",
    )
    input_dir = input_path.expanduser().resolve()
    if not input_dir.is_dir():
        print(f"ERROR: input folder does not exist: {input_dir}")
        return

    # --------------------------------------------------------
    # Excel 输出位置
    #
    # 交互模式：
    #   只询问“保存文件夹”，默认就是输入 .dna 的文件夹。
    #   文件名固定自动生成：snapgene_primers.xlsx
    #
    # 命令行模式：
    #   --output 可以给文件夹；为了兼容旧用法，也允许直接给 .xlsx。
    # --------------------------------------------------------
    if args.output is None:
        output_dir = prompt_path(
            "请输入 Excel 保存文件夹：",
            input_dir,
        ).expanduser().resolve()
        output_file = output_dir / "snapgene_primers.xlsx"
    else:
        output_path = args.output.expanduser()

        # 明确给了 .xlsx 文件名：兼容高级用户旧用法。
        if output_path.suffix.lower() == ".xlsx":
            output_file = output_path.resolve()
        else:
            # 其他情况一律按“输出文件夹”处理，文件名自动生成。
            output_dir = output_path.resolve()
            output_file = output_dir / "snapgene_primers.xlsx"

    output_file.parent.mkdir(parents=True, exist_ok=True)

    print(f"Excel 输出：{output_file}")

    dna_files = sorted(input_dir.rglob("*.dna") if args.recursive else input_dir.glob("*.dna"))
    if not dna_files:
        print(f"No .dna files found in: {input_dir}")
        return

    rows: list[dict[str, object]] = []
    primer_count = 0
    no_primer_count = 0
    error_count = 0

    for i, dna_file in enumerate(dna_files, start=1):
        relative_path = str(dna_file.relative_to(input_dir))
        try:
            file_rows = extract_file(dna_file, relative_path)
            rows.extend(file_rows)
            if file_rows and file_rows[0]["状态"] == "NO_PRIMER":
                no_primer_count += 1
                print(f"[{i}/{len(dna_files)}] {dna_file.name}: NO_PRIMER")
            else:
                this_count = len(file_rows)
                primer_count += this_count
                print(f"[{i}/{len(dna_files)}] {dna_file.name}: OK | {this_count} Primer(s)")
        except Exception as exc:
            if args.debug:
                traceback.print_exc()
            error_count += 1
            message = f"{type(exc).__name__}: {exc}"
            rows.append(empty_status_row(dna_file, relative_path, "ERROR", message))
            print(f"[{i}/{len(dna_files)}] ERROR {dna_file.name}: {message}")

    write_excel(rows, output_file)
    print("\n" + "=" * 72)
    print(f"DNA files : {len(dna_files)}")
    print(f"Primers   : {primer_count}")
    print(f"No primer : {no_primer_count}")
    print(f"Errors    : {error_count}")
    print(f"Excel     : {output_file}")
    print("Sheet 1   : Primer summary（下单/快速复制）")
    print("Sheet 2   : Primer details（详细核对/QC）")
    print("=" * 72)


if __name__ == "__main__":
    main()
