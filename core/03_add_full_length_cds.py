# -*- coding: utf-8 -*-
"""
03_add_full_length_cds.py

SnapGene .dna 全长 CDS 标注 + Translation ON + QC
Full-Length CDS Annotation + Translation ON + QC

适用场景 / Intended use
-----------------------
每个输入 .dna 文件本身代表一条完整 CDS：从起始密码子到合法终止密码子。
Each input .dna file is expected to represent one complete CDS from start codon to stop codon.

主要行为 / Main behavior
------------------------
- 无 CDS：添加覆盖整条序列的 + 链 CDS，名称默认使用文件名。
  No CDS: add one full-length plus-strand CDS named from the file stem.
- 添加 CDS 后默认开启 SnapGene 的“在序列视图中翻译此特征”。
  Newly added CDS is set to Translate this feature in Sequence view.
- 已有 1 个全长 + 链 CDS：不重复添加，只确保 Translation 为 ON。
  One existing full-length plus-strand CDS: keep it and ensure Translation is ON.
- 已有多个 CDS，或唯一 CDS 不是全长 + 链：CHECK，不擅自修改。
  Multiple CDSs, or a non-full-length/non-plus CDS: mark CHECK and do not guess.
- 写出后重新读取，验证 DNA 序列、CDS 和 Translation 标志。
  Re-open output files and verify sequence, CDS, and Translation flag.

使用 / Usage
------------
    python 03_add_full_length_cds.py
    python 03_add_full_length_cds.py --input DNA_input --output DNA_CDS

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

STOP_CODONS = {"TAA", "TAG", "TGA"}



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
        description="Add full-length CDS features and enable CDS translation display."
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


def get_cds_features(sgff) -> list:
    try:
        if not sgff.has_features:
            return []
        return [f for f in sgff.features if str(f.type).strip().upper() == "CDS"]
    except Exception:
        return []


def feature_name(feature) -> str:
    try:
        return str(feature.name)
    except Exception:
        return ""


def feature_bounds(feature) -> tuple[int | None, int | None]:
    try:
        segments = list(feature.segments)
        if not segments:
            return None, None
        return min(int(s.start) for s in segments), max(int(s.end) for s in segments)
    except Exception:
        return None, None


def feature_is_full_length_plus(feature, sequence_length: int) -> bool:
    start, end = feature_bounds(feature)
    try:
        strand = str(feature.strand)
    except Exception:
        return False
    return start == 0 and end == sequence_length and strand == "+"


def translation_is_on(feature) -> bool:
    try:
        segments = list(feature.segments)
    except Exception:
        return False
    if not segments:
        return False
    for segment in segments:
        try:
            if not bool(segment.translated):
                return False
        except Exception:
            return False
    return True


def enable_translation(feature) -> int:
    """Set translated=True on every segment; return number of changed segments."""
    changed = 0
    for segment in feature.segments:
        try:
            already = bool(segment.translated)
        except Exception:
            already = False
        if not already:
            segment.translated = True
            changed += 1
    return changed


def resync_features_via_public_api(sgff) -> None:
    """Persist nested Feature/Segment edits without calling private _sync()."""
    features = list(sgff.features)
    sgff.features.clear()
    for feature in features:
        sgff.features.add(feature)


def fill_existing_cds_summary(result: dict[str, object], feature, length: int) -> None:
    start, end = feature_bounds(feature)
    result["CDS名称"] = feature_name(feature)
    result["CDS范围"] = (
        f"{start + 1}-{end}" if start is not None and end is not None else ""
    )
    try:
        result["CDS方向"] = str(feature.strand)
    except Exception:
        result["CDS方向"] = ""
    result["CDS完整覆盖"] = "是" if feature_is_full_length_plus(feature, length) else "否"
    result["Translation"] = "ON" if translation_is_on(feature) else "OFF"


def process_file(dna_file: Path, output_dir: Path, debug: bool = False) -> dict[str, object]:
    output_file = output_dir / dna_file.name
    result: dict[str, object] = {
        "文件名": dna_file.name,
        "序列长度_bp": "",
        "开头3bp": "",
        "结尾3bp": "",
        "ATG开头": "",
        "合法终止密码子": "",
        "长度为3的倍数": "",
        "原有CDS数量": "",
        "CDS名称": "",
        "CDS范围": "",
        "CDS方向": "",
        "CDS完整覆盖": "",
        "Translation": "",
        "本次动作": "",
        "序列一致性验证": "",
        "CDS验证": "",
        "输出文件": "",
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

        sequence_upper = original.upper()
        length = len(original)
        start = sequence_upper[:3] if length >= 3 else sequence_upper
        end = sequence_upper[-3:] if length >= 3 else sequence_upper
        start_ok = start == "ATG"
        stop_ok = end in STOP_CODONS
        frame_ok = length % 3 == 0

        result["序列长度_bp"] = length
        result["开头3bp"] = original[:3] if length >= 3 else original
        result["结尾3bp"] = original[-3:] if length >= 3 else original
        result["ATG开头"] = "是" if start_ok else "否"
        result["合法终止密码子"] = "是" if stop_ok else "否"
        result["长度为3的倍数"] = "是" if frame_ok else "否"

        problems = []
        if not start_ok:
            problems.append("不是ATG开头")
        if not stop_ok:
            problems.append("末端不是TAA/TAG/TGA")
        if not frame_ok:
            problems.append("序列长度不是3的倍数")

        cds_features = get_cds_features(sgff)
        result["原有CDS数量"] = len(cds_features)

        if problems:
            if len(cds_features) == 1:
                fill_existing_cds_summary(result, cds_features[0], length)
            elif len(cds_features) > 1:
                result["CDS名称"] = " | ".join(feature_name(f) for f in cds_features)
            shutil.copy2(dna_file, output_file)
            result["本次动作"] = "未修改，原样复制"
            result["输出文件"] = output_file.name
            result["状态"] = "CHECK"
            result["备注"] = "；".join(problems) + "。未自动添加/修改CDS。"
            return result

        if len(cds_features) > 1:
            shutil.copy2(dna_file, output_file)
            result["CDS名称"] = " | ".join(feature_name(f) for f in cds_features)
            result["本次动作"] = "未修改，原样复制"
            result["输出文件"] = output_file.name
            result["状态"] = "CHECK"
            result["备注"] = (
                f"检测到 {len(cds_features)} 个CDS：{result['CDS名称']}。"
                "脚本不会猜测应修改哪一个。"
            )
            return result

        changed_file = False

        if len(cds_features) == 0:
            cds_name = dna_file.stem
            # add_feature is a public builder API and immediately adds the feature to
            # the cached SgffFeatureList; no extra sync is required for the add itself.
            sgff.add_feature(cds_name, "CDS", 0, length, strand="+")
            cds_features = get_cds_features(sgff)
            if len(cds_features) != 1:
                raise RuntimeError("添加CDS后，内存中CDS数量不是1")
            cds = cds_features[0]
            changed_segments = enable_translation(cds)
            if changed_segments:
                resync_features_via_public_api(sgff)
            changed_file = True
            action = "添加全长CDS并开启Translation"
        else:
            cds = cds_features[0]
            fill_existing_cds_summary(result, cds, length)
            if not feature_is_full_length_plus(cds, length):
                shutil.copy2(dna_file, output_file)
                result["本次动作"] = "未修改，原样复制"
                result["输出文件"] = output_file.name
                result["状态"] = "CHECK"
                result["备注"] = (
                    "检测到唯一CDS，但它不是覆盖整条序列的+链全长CDS；"
                    "为避免擅自重命名/改范围/改方向，未修改。"
                )
                return result

            changed_segments = enable_translation(cds)
            if changed_segments:
                resync_features_via_public_api(sgff)
                changed_file = True
                action = "保留现有全长CDS，仅开启Translation"
            else:
                action = "现有全长CDS已开启Translation"

        if changed_file:
            SgffWriter.to_file(sgff, output_file, preserve=True)
        else:
            shutil.copy2(dna_file, output_file)

        verify = SgffReader.from_file(output_file)
        verified_sequence = str(verify.sequence.value)
        if verified_sequence != original:
            raise RuntimeError("写出后DNA序列发生变化")
        result["序列一致性验证"] = "PASS"

        verify_cds = get_cds_features(verify)
        if len(verify_cds) != 1:
            raise RuntimeError(f"重新读取后CDS数量为{len(verify_cds)}，预期1")
        verified_cds = verify_cds[0]
        if not feature_is_full_length_plus(verified_cds, length):
            raise RuntimeError("重新读取后CDS不是预期的全长+链CDS")
        if not translation_is_on(verified_cds):
            raise RuntimeError("重新读取后CDS Translation仍未开启")

        fill_existing_cds_summary(result, verified_cds, length)
        result["本次动作"] = action
        result["CDS验证"] = "PASS"
        result["输出文件"] = output_file.name
        result["状态"] = "PASS"
        result["备注"] = "CDS全长/+链与Translation验证通过，DNA序列未改变。"
        return result

    except Exception as exc:
        if debug:
            traceback.print_exc()
        result["状态"] = "FAIL"
        result["备注"] = f"{type(exc).__name__}: {exc}"
        return result


def write_report(results: list[dict[str, object]], report_file: Path) -> None:
    headers = [
        "文件名", "序列长度_bp", "开头3bp", "结尾3bp", "ATG开头",
        "合法终止密码子", "长度为3的倍数", "原有CDS数量", "CDS名称",
        "CDS范围", "CDS方向", "CDS完整覆盖", "Translation", "本次动作",
        "序列一致性验证", "CDS验证", "输出文件", "状态", "备注",
    ]
    wb = Workbook()
    ws = wb.active
    ws.title = "CDS_annotation"
    ws.append(headers)

    header_fill = PatternFill("solid", fgColor="D9EAF7")
    status_fills = {
        "PASS": PatternFill("solid", fgColor="C6EFCE"),
        "CHECK": PatternFill("solid", fgColor="FFEB9C"),
        "FAIL": PatternFill("solid", fgColor="FFC7CE"),
    }
    for cell in ws[1]:
        cell.font = Font(bold=True)
        cell.fill = header_fill
        cell.alignment = Alignment(horizontal="center", vertical="center")

    for result in results:
        ws.append([result.get(h, "") for h in headers])
        row = ws.max_row
        status = str(result.get("状态", ""))
        col = headers.index("状态") + 1
        if status in status_fills:
            ws.cell(row, col).fill = status_fills[status]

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
        "请输入需要添加 / 检查 CDS 的 .dna 文件夹：",
        base_dir / "DNA_input",
    )
    output_path = args.output if args.output is not None else prompt_path(
        "请输入添加 CDS 后 .dna 的输出文件夹：",
        base_dir / "DNA_CDS",
    )

    input_dir = input_path.expanduser().resolve()
    output_dir = output_path.expanduser().resolve()
    if not input_dir.is_dir():
        print(f"ERROR: input folder does not exist: {input_dir}")
        return
    if input_dir == output_dir:
        print("ERROR: input and output folders must be different.")
        return
    output_dir.mkdir(parents=True, exist_ok=True)
    report_file = output_dir / "CDS_annotation_report.xlsx"
    dna_files = sorted(input_dir.glob("*.dna"))
    if not dna_files:
        print(f"No .dna files found in: {input_dir}")
        return

    results = []
    counts: dict[str, int] = {"PASS": 0, "CHECK": 0, "FAIL": 0}
    for i, dna_file in enumerate(dna_files, start=1):
        result = process_file(dna_file, output_dir, debug=args.debug)
        results.append(result)
        status = str(result["状态"])
        counts[status] = counts.get(status, 0) + 1
        print(f"[{i}/{len(dna_files)}] {dna_file.name}: {status} | {result['本次动作']} | {result['备注']}")

    write_report(results, report_file)
    print("\n" + "=" * 72)
    print(f"Total {len(dna_files)} | PASS {counts.get('PASS',0)} | "
          f"CHECK {counts.get('CHECK',0)} | FAIL {counts.get('FAIL',0)}")
    print(f"Output: {output_dir}")
    print(f"Report: {report_file}")
    print("=" * 72)


if __name__ == "__main__":
    main()
