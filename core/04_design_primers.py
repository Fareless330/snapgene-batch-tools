# -*- coding: utf-8 -*-
"""
04_design_primers.py

完整 CDS 两端 F/R Primer 批量设计工具
Batch Terminal F/R Primer Designer for Complete CDS Sequences

重要限制 / Important limitation
-------------------------------
本脚本不是通用 Primer3 替代品，只用于“整条 DNA 序列就是待扩增完整 CDS”的情况。
This is NOT a general Primer3 replacement. It is intentionally restricted to files
where the entire DNA sequence is the complete CDS to be amplified.

引物规则 / Primer rules
-----------------------
Forward primer (F)
- 从序列第 1 bp 开始，因此包含起始密码子。
  Starts at the first base and therefore includes the start codon.
- Top / + strand；名称 = <file_stem>_F。
  Binds Top/+; name = <file_stem>_F.

Reverse primer (R)
- 覆盖序列末端真实终止密码子 TAA/TAG/TGA。
  Covers the terminal region including the actual stop codon.
- Bottom / - strand；输出序列始终按 5'→3' 反向互补表示。
  Binds Bottom/-; output sequence is always written 5'→3' as reverse complement.
- 名称 = <file_stem>_R。
  Name = <file_stem>_R.

候选范围 / Candidate range
--------------------------
- 长度 / Length: 19–35 bp
- 目标 Tm / Target Tm: 60 °C
- 理想 Tm / Ideal Tm: 59–61 °C（F、R 均需满足 / both primers）
- F/R ΔTm ≤ 2 °C
- 3' G/C：优先但非硬性要求 / preferred, not mandatory
- GC 40–60%：优先但非硬性要求 / preferred, not mandatory
- Hairpin / homodimer / heterodimer：作为后级排序条件 / lower-priority ranking criteria

Tm 计算 / Tm calculation
------------------------
报告中的 Tm 是 Calculated Tm，不是 SnapGene Desktop 原生 Tm。
Reported Tm values are computationally calculated and are NOT SnapGene Desktop Tm.

Biopython MeltingTemp.Tm_NN:
- nn_table = DNA_NN4 (SantaLucia & Hicks 2004)
- primer concentration / dnac1 = 250 nM
- template approximation / dnac2 = 0 nM
- Na+ = 50 mM
- Mg2+ = 0 mM
- dNTP = 0 mM
- saltcorr = 5

最终实验使用前，建议在 SnapGene 中人工复核最终引物及 Tm。
Final primers/Tm should be manually verified in SnapGene before experimental use.

二级结构 / Secondary structure
------------------------------
Primer3-py 用于 hairpin、homodimer、heterodimer 估算。
Primer3-py is used for hairpin, homodimer, and heterodimer estimates.
若 Primer3 明确报告未发现结构，则 Excel 显示 N/A。
If Primer3 reports no structure found, Excel shows N/A.

状态 / Status
-------------
PASS    = 两条 Calculated Tm 均在 59–61 °C 且 ΔTm ≤ 2 °C。
          Both calculated Tm values are 59–61 °C and ΔTm ≤ 2 °C.
WARNING = 没有理想组合，仍选择最佳候选并写入 .dna，需人工核对。
          No ideal pair; best candidate is still written for manual review.
ERROR   = 输入不适用于该设计模式，不添加新的 F/R。
          Input is unsuitable for this constrained design mode; no new F/R added.

大小写 / Case handling
----------------------
模板及输出引物保留原始大小写；计算时忽略大小写。
Template/primer case is preserved; calculations are case-insensitive.
因此 02 中人工补入的小写 atg / taa 会继续保留在引物序列中。
Lowercase atg / taa added by script 02 remain lowercase in primer sequences.

依赖 / Dependencies
-------------------
    pip install -U sgffp primer3-py biopython openpyxl

API 测试目标 / Tested API target: sgffp 0.22.1 / primer3-py 2.3.0
"""

from __future__ import annotations

import argparse
import shutil
import sys
import traceback
from pathlib import Path

try:
    import primer3
except ImportError:
    print("ERROR: primer3-py is not installed. Run: pip install -U primer3-py")
    sys.exit(1)

try:
    from Bio.SeqUtils import MeltingTemp as mt
except ImportError:
    print("ERROR: biopython is not installed. Run: pip install -U biopython")
    sys.exit(1)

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

# ----------------------------- configurable design parameters -----------------
MIN_PRIMER_LEN = 19
MAX_PRIMER_LEN = 35
TARGET_TM = 60.0
IDEAL_TM_LOW = 59.0
IDEAL_TM_HIGH = 61.0
MAX_PAIR_TM_DIFF = 2.0
PREFERRED_GC_LOW = 40.0
PREFERRED_GC_HIGH = 60.0

# Tm conditions
PRIMER_CONC_NM = 250.0
NA_CONC_MM = 50.0

# Primer3 secondary-structure conditions
MV_CONC = 50.0
DV_CONC = 0.0
DNTP_CONC = 0.0
DNA_CONC = 250.0

STOP_CODONS = {"TAA", "TAG", "TGA"}
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
TM_METHOD_LABEL = "Biopython Tm_NN; DNA_NN4; 250 nM primer; 50 mM Na+; saltcorr=5"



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
    parser = argparse.ArgumentParser(description="Batch-design terminal F/R primers for complete CDS .dna files.")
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


def reverse_complement(sequence: str) -> str:
    """Reverse-complement while preserving letter case."""
    return sequence.translate(COMPLEMENT)[::-1]


def gc_percent(sequence: str) -> float:
    seq = sequence.upper()
    return 0.0 if not seq else (seq.count("G") + seq.count("C")) / len(seq) * 100.0


def has_gc_clamp(sequence: str) -> bool:
    return bool(sequence) and sequence[-1].upper() in {"G", "C"}


def calc_tm(sequence: str) -> float:
    return float(
        mt.Tm_NN(
            sequence.upper(),
            nn_table=mt.DNA_NN4,
            dnac1=PRIMER_CONC_NM,
            dnac2=0,
            selfcomp=False,
            Na=NA_CONC_MM,
            K=0,
            Tris=0,
            Mg=0,
            dNTPs=0,
            saltcorr=5,
        )
    )


def _thermo_result_tm(result) -> float | None:
    """Return structure Tm only when Primer3 reports that a structure was found."""
    try:
        if not bool(result.structure_found):
            return None
    except Exception:
        # Older primer3-py builds may not expose structure_found consistently.
        pass
    return float(result.tm)


def calc_hairpin_tm(sequence: str) -> float | None:
    result = primer3.calc_hairpin(
        sequence.upper(), mv_conc=MV_CONC, dv_conc=DV_CONC,
        dntp_conc=DNTP_CONC, dna_conc=DNA_CONC,
    )
    return _thermo_result_tm(result)


def calc_homodimer_tm(sequence: str) -> float | None:
    result = primer3.calc_homodimer(
        sequence.upper(), mv_conc=MV_CONC, dv_conc=DV_CONC,
        dntp_conc=DNTP_CONC, dna_conc=DNA_CONC,
    )
    return _thermo_result_tm(result)


def calc_heterodimer_tm(seq1: str, seq2: str) -> float | None:
    result = primer3.calc_heterodimer(
        seq1.upper(), seq2.upper(), mv_conc=MV_CONC, dv_conc=DV_CONC,
        dntp_conc=DNTP_CONC, dna_conc=DNA_CONC,
    )
    return _thermo_result_tm(result)


def structure_penalty_value(value: float | None) -> float:
    """For ranking, no structure/negative Tm should not create a positive penalty."""
    if value is None:
        return 0.0
    return max(0.0, float(value))


def structure_tm_for_excel(value: float | None) -> float | str:
    """Display N/A only when Primer3 reports no structure; keep real negative Tm values."""
    if value is None:
        return "N/A"
    return round(float(value), 2)


def tm_range_penalty(value: float) -> float:
    if IDEAL_TM_LOW <= value <= IDEAL_TM_HIGH:
        return 0.0
    return IDEAL_TM_LOW - value if value < IDEAL_TM_LOW else value - IDEAL_TM_HIGH


def gc_range_penalty(value: float) -> float:
    if PREFERRED_GC_LOW <= value <= PREFERRED_GC_HIGH:
        return 0.0
    return PREFERRED_GC_LOW - value if value < PREFERRED_GC_LOW else value - PREFERRED_GC_HIGH


def make_candidate(sequence: str, primer_type: str, binding_start: int, binding_end: int) -> dict[str, object]:
    return {
        "type": primer_type,
        "sequence": sequence,  # case preserved
        "length": len(sequence),
        "tm": calc_tm(sequence),
        "gc": gc_percent(sequence),
        "three_prime": sequence[-1],
        "gc_clamp": has_gc_clamp(sequence),
        "hairpin_tm": calc_hairpin_tm(sequence),
        "homodimer_tm": calc_homodimer_tm(sequence),
        "binding_start": binding_start,
        "binding_end": binding_end,
        "range_text": f"{binding_start + 1}-{binding_end}",
    }


def generate_forward_candidates(template: str) -> list[dict[str, object]]:
    max_len = min(MAX_PRIMER_LEN, len(template))
    return [make_candidate(template[:length], "F", 0, length)
            for length in range(MIN_PRIMER_LEN, max_len + 1)]


def generate_reverse_candidates(template: str) -> list[dict[str, object]]:
    n = len(template)
    max_len = min(MAX_PRIMER_LEN, n)
    candidates = []
    for length in range(MIN_PRIMER_LEN, max_len + 1):
        start = n - length
        binding_sequence = template[start:n]
        candidates.append(make_candidate(
            reverse_complement(binding_sequence), "R", start, n
        ))
    return candidates


def is_ideal_pair(f: dict[str, object], r: dict[str, object]) -> bool:
    f_tm = float(f["tm"])
    r_tm = float(r["tm"])
    return (
        IDEAL_TM_LOW <= f_tm <= IDEAL_TM_HIGH
        and IDEAL_TM_LOW <= r_tm <= IDEAL_TM_HIGH
        and abs(f_tm - r_tm) <= MAX_PAIR_TM_DIFF
    )


def pair_score(f: dict[str, object], r: dict[str, object], heterodimer_tm: float | None) -> tuple:
    f_tm = float(f["tm"])
    r_tm = float(r["tm"])
    delta = abs(f_tm - r_tm)
    ideal = is_ideal_pair(f, r)
    target_penalty = abs(f_tm - TARGET_TM) + abs(r_tm - TARGET_TM)
    range_penalty = tm_range_penalty(f_tm) + tm_range_penalty(r_tm)
    outside_count = int(not IDEAL_TM_LOW <= f_tm <= IDEAL_TM_HIGH) + int(not IDEAL_TM_LOW <= r_tm <= IDEAL_TM_HIGH)
    delta_excess = max(0.0, delta - MAX_PAIR_TM_DIFF)
    clamp_penalty = int(not bool(f["gc_clamp"])) + int(not bool(r["gc_clamp"]))
    gc_penalty = gc_range_penalty(float(f["gc"])) + gc_range_penalty(float(r["gc"]))
    structure_penalty = max(
        structure_penalty_value(f["hairpin_tm"]),
        structure_penalty_value(f["homodimer_tm"]),
        structure_penalty_value(r["hairpin_tm"]),
        structure_penalty_value(r["homodimer_tm"]),
        structure_penalty_value(heterodimer_tm),
    )
    total_length = int(f["length"]) + int(r["length"])
    if ideal:
        return (0, delta, target_penalty, clamp_penalty, gc_penalty,
                structure_penalty, total_length, int(f["length"]), int(r["length"]))
    return (1, outside_count, range_penalty, delta_excess, target_penalty,
            delta, clamp_penalty, gc_penalty, structure_penalty, total_length)


def select_best_pair(forwards: list[dict[str, object]], reverses: list[dict[str, object]]) -> dict[str, object]:
    best = None
    best_score = None
    for f in forwards:
        for r in reverses:
            hetero = calc_heterodimer_tm(str(f["sequence"]), str(r["sequence"]))
            score = pair_score(f, r, hetero)
            if best_score is None or score < best_score:
                best_score = score
                best = {"forward": f, "reverse": r, "heterodimer_tm": hetero}
    if best is None:
        raise RuntimeError("No primer pair candidate could be generated")
    return best


def get_existing_primers(sgff) -> dict[str, str]:
    try:
        if not sgff.has_primers:
            return {}
        return {str(p.name): str(p.sequence) for p in sgff.primers}
    except Exception:
        return {}


def add_pair(sgff, gene_name: str, pair: dict[str, object]) -> None:
    f = pair["forward"]
    r = pair["reverse"]
    sgff.add_primer(
        name=f"{gene_name}_F",
        sequence=str(f["sequence"]),
        bind_position=int(f["binding_start"]),
        bind_end=int(f["binding_end"]),
        bind_strand="+",
    )
    sgff.add_primer(
        name=f"{gene_name}_R",
        sequence=str(r["sequence"]),
        bind_position=int(r["binding_start"]),
        bind_end=int(r["binding_end"]),
        bind_strand="-",
    )


def verify_output(output_file: Path, original_sequence: str, f_name: str, f_seq: str, r_name: str, r_seq: str) -> None:
    verify = SgffReader.from_file(output_file)
    if str(verify.sequence.value) != original_sequence:
        raise RuntimeError("写入Primer后DNA序列发生变化")
    primers = get_existing_primers(verify)
    if primers.get(f_name) != f_seq:
        raise RuntimeError(f"{f_name} 写入/回读验证失败（含大小写）")
    if primers.get(r_name) != r_seq:
        raise RuntimeError(f"{r_name} 写入/回读验证失败（含大小写）")


def warning_reasons(f: dict[str, object], r: dict[str, object]) -> str:
    reasons = []
    f_tm = float(f["tm"])
    r_tm = float(r["tm"])
    delta = abs(f_tm - r_tm)
    if not IDEAL_TM_LOW <= f_tm <= IDEAL_TM_HIGH:
        reasons.append(f"F Calculated Tm {f_tm:.2f}C不在{IDEAL_TM_LOW:.0f}-{IDEAL_TM_HIGH:.0f}C")
    if not IDEAL_TM_LOW <= r_tm <= IDEAL_TM_HIGH:
        reasons.append(f"R Calculated Tm {r_tm:.2f}C不在{IDEAL_TM_LOW:.0f}-{IDEAL_TM_HIGH:.0f}C")
    if delta > MAX_PAIR_TM_DIFF:
        reasons.append(f"Delta Tm {delta:.2f}C > {MAX_PAIR_TM_DIFF:.1f}C")
    return "；".join(reasons)


def empty_row(gene_name: str) -> dict[str, object]:
    return {
        "Gene": gene_name,
        "F名称": "", "F序列": "", "F长度": "", "F Calculated Tm (C)": "", "F GC%": "",
        "F 3'端": "", "F GC clamp": "", "F Hairpin Tm (C)": "", "F Homodimer Tm (C)": "",
        "R名称": "", "R序列": "", "R长度": "", "R Calculated Tm (C)": "", "R GC%": "",
        "R 3'端": "", "R GC clamp": "", "R Hairpin Tm (C)": "", "R Homodimer Tm (C)": "",
        "Delta Tm (C)": "", "Heterodimer Tm (C)": "", "F/R结合区重叠": "", "Tm方法": TM_METHOD_LABEL,
        "SnapGene写入": "", "状态": "", "备注": "", "PCR结果": "",
    }


def copy_unmodified(dna_file: Path, output_dir: Path) -> None:
    shutil.copy2(dna_file, output_dir / dna_file.name)


def process_file(dna_file: Path, output_dir: Path, debug: bool = False) -> dict[str, object]:
    gene_name = dna_file.stem
    row = empty_row(gene_name)
    output_file = output_dir / dna_file.name
    try:
        sgff = SgffReader.from_file(dna_file)
        original = str(sgff.sequence.value)
        if not original:
            raise ValueError("DNA序列为空")

        seq_upper = original.upper()
        invalid = sorted(set(seq_upper) - set("ACGT"))
        if invalid:
            raise ValueError("Primer设计仅支持ACGT序列；发现: " + ", ".join(invalid))
        if len(original) < MIN_PRIMER_LEN:
            raise ValueError(f"序列短于最短Primer长度 {MIN_PRIMER_LEN} bp")
        if not seq_upper.startswith("ATG"):
            raise ValueError("完整CDS模式要求序列以ATG开头")
        if seq_upper[-3:] not in STOP_CODONS:
            raise ValueError(f"完整CDS模式要求末端为TAA/TAG/TGA；实际={original[-3:]}")
        if len(original) % 3 != 0:
            raise ValueError(f"序列长度 {len(original)} bp 不是3的倍数")

        pair = select_best_pair(
            generate_forward_candidates(original),
            generate_reverse_candidates(original),
        )
        f = pair["forward"]
        r = pair["reverse"]
        f_name = f"{gene_name}_F"
        r_name = f"{gene_name}_R"
        existing = get_existing_primers(sgff)
        duplicates = [name for name in (f_name, r_name) if name in existing]

        row.update({
            "F名称": f_name,
            "F序列": f["sequence"],
            "F长度": f["length"],
            "F Calculated Tm (C)": round(float(f["tm"]), 2),
            "F GC%": round(float(f["gc"]), 2),
            "F 3'端": f["three_prime"],
            "F GC clamp": "是" if f["gc_clamp"] else "否",
            "F Hairpin Tm (C)": structure_tm_for_excel(f["hairpin_tm"]),
            "F Homodimer Tm (C)": structure_tm_for_excel(f["homodimer_tm"]),
            "R名称": r_name,
            "R序列": r["sequence"],
            "R长度": r["length"],
            "R Calculated Tm (C)": round(float(r["tm"]), 2),
            "R GC%": round(float(r["gc"]), 2),
            "R 3'端": r["three_prime"],
            "R GC clamp": "是" if r["gc_clamp"] else "否",
            "R Hairpin Tm (C)": structure_tm_for_excel(r["hairpin_tm"]),
            "R Homodimer Tm (C)": structure_tm_for_excel(r["homodimer_tm"]),
            "Delta Tm (C)": round(abs(float(f["tm"]) - float(r["tm"])), 2),
            "Heterodimer Tm (C)": structure_tm_for_excel(pair["heterodimer_tm"]),
            "F/R结合区重叠": "是" if int(f["binding_end"]) > int(r["binding_start"]) else "否",
        })

        if duplicates:
            copy_unmodified(dna_file, output_dir)
            row["状态"] = "WARNING"
            row["SnapGene写入"] = "未重复添加"
            row["备注"] = "原文件已有同名Primer: " + ", ".join(duplicates) + "；原文件已复制，请人工检查。"
            return row

        add_pair(sgff, gene_name, pair)
        SgffWriter.to_file(sgff, output_file, preserve=True)
        verify_output(output_file, original, f_name, str(f["sequence"]), r_name, str(r["sequence"]))

        binding_overlap = int(f["binding_end"]) > int(r["binding_start"])

        if is_ideal_pair(f, r) and not binding_overlap:
            row["状态"] = "PASS"
            row["SnapGene写入"] = "已添加F/R"
            preferences = []
            if not f["gc_clamp"]:
                preferences.append("F 3'端非G/C（偏好项）")
            if not r["gc_clamp"]:
                preferences.append("R 3'端非G/C（偏好项）")
            if not PREFERRED_GC_LOW <= float(f["gc"]) <= PREFERRED_GC_HIGH:
                preferences.append("F GC%不在偏好范围40-60%")
            if not PREFERRED_GC_LOW <= float(r["gc"]) <= PREFERRED_GC_HIGH:
                preferences.append("R GC%不在偏好范围40-60%")
            row["备注"] = "；".join(preferences) if preferences else "满足Tm/Delta Tm硬性PASS条件。"
        else:
            row["状态"] = "WARNING"
            row["SnapGene写入"] = "已添加最佳候选F/R"
            reasons = warning_reasons(f, r)
            if binding_overlap:
                reasons = (reasons + "；" if reasons else "") + "模板较短，F/R结合区域发生重叠"
            row["备注"] = reasons + "；已写入最佳候选，请在SnapGene人工复核。"
        return row

    except Exception as exc:
        if debug:
            traceback.print_exc()
        try:
            if dna_file.exists():
                copy_unmodified(dna_file, output_dir)
        except Exception:
            pass
        row["状态"] = "ERROR"
        row["SnapGene写入"] = "未添加"
        row["备注"] = f"{type(exc).__name__}: {exc}；原文件已尽量复制到输出目录。"
        return row


def write_report(rows: list[dict[str, object]], report_file: Path) -> None:
    headers = list(empty_row("").keys())
    wb = Workbook()
    ws = wb.active
    ws.title = "Primer design"
    ws.append(headers)

    header_fill = PatternFill("solid", fgColor="D9EAF7")
    pass_fill = PatternFill("solid", fgColor="C6EFCE")
    warn_fill = PatternFill("solid", fgColor="FFF2CC")
    error_fill = PatternFill("solid", fgColor="F4CCCC")
    warn_font = Font(color="FF0000", bold=True)
    error_font = Font(color="9C0006", bold=True)

    for cell in ws[1]:
        cell.font = Font(bold=True)
        cell.fill = header_fill
        cell.alignment = Alignment(horizontal="center", vertical="center")

    status_col = headers.index("状态") + 1
    for result in rows:
        ws.append([result.get(h, "") for h in headers])
        rnum = ws.max_row
        status = result.get("状态")
        if status == "PASS":
            ws.cell(rnum, status_col).fill = pass_fill
        elif status == "WARNING":
            for cell in ws[rnum]:
                cell.fill = warn_fill
                cell.font = warn_font
        elif status == "ERROR":
            for cell in ws[rnum]:
                cell.fill = error_fill
                cell.font = error_font

    for row in ws.iter_rows():
        for cell in row:
            if isinstance(cell.value, float):
                cell.number_format = "0.00"
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions
    for column_cells in ws.columns:
        letter = get_column_letter(column_cells[0].column)
        max_len = max(len(str(c.value or "")) for c in column_cells)
        ws.column_dimensions[letter].width = min(max(max_len + 3, 12), 55)
    wb.save(report_file)


def main() -> None:
    args = parse_args()
    base_dir = Path(__file__).resolve().parent

    input_path = args.input if args.input is not None else prompt_path(
        "请输入需要设计 F/R Primer 的完整 CDS .dna 文件夹：",
        base_dir / "DNA_input",
    )
    output_path = args.output if args.output is not None else prompt_path(
        "请输入写入 Primer 后 .dna 的输出文件夹：",
        base_dir / "DNA_primers",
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
    report_file = output_dir / "primer_design_report.xlsx"
    dna_files = sorted(input_dir.glob("*.dna"))
    if not dna_files:
        print(f"No .dna files found in: {input_dir}")
        return

    print("=" * 80)
    print("Complete-CDS terminal F/R primer design")
    print(f"Length: {MIN_PRIMER_LEN}-{MAX_PRIMER_LEN} bp | Target Tm: {TARGET_TM} C")
    print("Tm values in this report are CALCULATED values, not SnapGene Desktop Tm.")
    print("=" * 80)

    rows = []
    counts: dict[str, int] = {"PASS": 0, "WARNING": 0, "ERROR": 0}
    for i, dna_file in enumerate(dna_files, start=1):
        row = process_file(dna_file, output_dir, debug=args.debug)
        rows.append(row)
        status = str(row["状态"])
        counts[status] = counts.get(status, 0) + 1
        print(f"[{i}/{len(dna_files)}] {dna_file.name}: {status} | {row['备注']}")

    write_report(rows, report_file)
    print("\n" + "=" * 80)
    print(f"Total {len(dna_files)} | PASS {counts.get('PASS',0)} | WARNING {counts.get('WARNING',0)} | ERROR {counts.get('ERROR',0)}")
    print(f"Output: {output_dir}")
    print(f"Report: {report_file}")
    print("=" * 80)


if __name__ == "__main__":
    main()
