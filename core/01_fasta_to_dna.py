# -*- coding: utf-8 -*-
"""
01_fasta_to_dna.py

FASTA → SnapGene .dna 批量转换工具
Batch FASTA → SnapGene .dna Converter

功能 / Features
---------------
- 将 .fa / .fasta / .fna / .fas 批量转换为原生 SnapGene .dna 文件。
  Batch-convert FASTA files into native SnapGene .dna files.
- 支持一个 FASTA 中包含多条序列。
  Supports multi-record FASTA files.
- 支持标准 DNA 及 IUPAC 模糊碱基。
  Accepts standard DNA bases and IUPAC ambiguity codes.
- 严格保留原始序列大小写。
  Preserves the original upper/lower case exactly.
- 写出后重新读取 .dna，并逐字符验证序列一致性。
  Re-opens each output .dna file and verifies sequence identity.
- 不修改原始 FASTA；输入与输出目录相同时拒绝运行。
  Never modifies source FASTA files and refuses input == output.

使用 / Usage
------------
直接运行后按提示输入路径 / Interactive mode:
    python 01_fasta_to_dna.py

命令行示例 / Command-line example:
    python 01_fasta_to_dna.py --input "D:\\FASTA" --output "D:\\DNA"

默认 topology 为 linear；质粒等环状 DNA 可使用 circular。
Default topology is linear; use circular for circular DNA/plasmids.

依赖 / Dependencies
-------------------
    pip install -U sgffp

API 测试目标 / Tested API target: sgffp 0.22.1
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import traceback
from pathlib import Path

try:
    from sgffp import SgffObject, SgffReader, SgffWriter
except ImportError:
    print("ERROR: sgffp is not installed.")
    print("Run: pip install -U sgffp")
    sys.exit(1)

FASTA_EXTENSIONS = {".fa", ".fasta", ".fna", ".fas"}
DEFAULT_TOPOLOGY = "linear"
DEFAULT_STRANDEDNESS = "double"
MAX_UNIQUE_NAME_ATTEMPTS = 10_000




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
        description="Batch convert FASTA files to native SnapGene .dna files."
    )
    parser.add_argument(
        "--input", type=Path, default=None,
        help="Folder containing FASTA files. If omitted, the script asks interactively.",
    )
    parser.add_argument(
        "--output", type=Path, default=None,
        help="Output folder for .dna files. If omitted, the script asks interactively.",
    )
    parser.add_argument(
        "--topology", choices=["linear", "circular"], default=DEFAULT_TOPOLOGY,
        help="DNA topology stored in output .dna files (default: linear)",
    )
    parser.add_argument(
        "--encoding", default="utf-8-sig",
        help="FASTA text encoding (default: utf-8-sig; legacy Chinese files may use gb18030)",
    )
    parser.add_argument(
        "--debug", action="store_true",
        help="Print full traceback when a file fails",
    )
    return parser.parse_args()


def safe_filename(name: str) -> str:
    """Convert arbitrary FASTA text into a Windows-safe file name."""
    name = (name or "").strip() or "unnamed"
    name = re.sub(r'[<>:"/\\|?*]', "_", name)
    name = name.rstrip(" .")
    return (name or "unnamed")[:120]


def make_unique_path(path: Path) -> Path:
    """Avoid overwriting an existing output file."""
    if not path.exists():
        return path
    for i in range(2, MAX_UNIQUE_NAME_ATTEMPTS + 2):
        candidate = path.with_name(f"{path.stem}_{i}{path.suffix}")
        if not candidate.exists():
            return candidate
    raise RuntimeError(
        f"Could not create a unique output name after {MAX_UNIQUE_NAME_ATTEMPTS} attempts: {path}"
    )


def read_fasta(path: Path, encoding: str) -> list[dict[str, str]]:
    """Read one FASTA file without changing sequence letter case."""
    records: list[dict[str, str]] = []
    header: str | None = None
    chunks: list[str] = []

    with path.open("r", encoding=encoding) as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append({"header": header, "sequence": "".join(chunks)})
                header = line[1:].strip() or f"sequence_{len(records) + 1}"
                chunks = []
            else:
                if header is None:
                    raise ValueError(
                        f"Line {line_no}: sequence found before the first FASTA header (>)."
                    )
                chunks.append(re.sub(r"\s+", "", line))

    if header is not None:
        records.append({"header": header, "sequence": "".join(chunks)})
    return records


def validate_dna_sequence(sequence: str) -> tuple[bool, str]:
    """Allow standard DNA plus IUPAC ambiguity codes; preserve original case."""
    if not sequence:
        return False, "empty sequence"
    allowed = set("ACGTRYSWKMBDHVN")
    illegal = sorted(set(sequence.upper()) - allowed)
    if illegal:
        return False, "non-DNA/IUPAC characters: " + ", ".join(illegal)
    return True, ""


def convert_sequence(sequence: str, output_file: Path, topology: str) -> tuple[bool, str]:
    sgff = SgffObject.new(
        sequence,
        topology=topology,
        strandedness=DEFAULT_STRANDEDNESS,
        sequence_type="dna",
    )
    SgffWriter.to_file(sgff, output_file)
    reloaded = SgffReader.from_file(output_file)
    written_sequence = str(reloaded.sequence.value)
    return written_sequence == sequence, written_sequence


def maybe_traceback(debug: bool) -> None:
    if debug:
        traceback.print_exc()


def main() -> None:
    args = parse_args()
    base_dir = Path(__file__).resolve().parent

    input_path = args.input if args.input is not None else prompt_path(
        "请输入 FASTA 文件所在文件夹：",
        base_dir / "FASTA_input",
    )
    output_path = args.output if args.output is not None else prompt_path(
        "请输入转换后的 .dna 输出文件夹：",
        base_dir / "DNA_output",
    )

    input_dir = input_path.expanduser().resolve()
    output_dir = output_path.expanduser().resolve()

    if input_dir == output_dir:
        print("ERROR: input and output folders must be different.")
        return

    if not input_dir.is_dir():
        print(f"ERROR: input folder does not exist: {input_dir}")
        return

    report_file = output_dir / "conversion_report.csv"
    output_dir.mkdir(parents=True, exist_ok=True)

    fasta_files = sorted(
        p for p in input_dir.iterdir()
        if p.is_file() and p.suffix.lower() in FASTA_EXTENSIONS
    )

    print("=" * 72)
    print("FASTA -> SnapGene .dna batch converter")
    print("=" * 72)
    print(f"Input    : {input_dir}")
    print(f"Output   : {output_dir}")
    print(f"Topology : {args.topology}")
    print(f"Encoding : {args.encoding}")

    if not fasta_files:
        print("No FASTA files found. Supported: .fa .fasta .fna .fas")
        return

    results: list[dict[str, object]] = []
    success = 0
    failed = 0
    total_records = 0

    for fasta_file in fasta_files:
        print(f"\n[{fasta_file.name}]")
        try:
            records = read_fasta(fasta_file, args.encoding)
        except Exception as exc:
            maybe_traceback(args.debug)
            failed += 1
            results.append({
                "FASTA文件": fasta_file.name,
                "FASTA标题": "",
                "序列长度_bp": "",
                "DNA文件": "",
                "Topology": args.topology,
                "序列核对": "FAIL",
                "备注": f"FASTA读取失败: {type(exc).__name__}: {exc}",
            })
            print(f"  FAIL: {exc}")
            continue

        if not records:
            failed += 1
            results.append({
                "FASTA文件": fasta_file.name,
                "FASTA标题": "",
                "序列长度_bp": "",
                "DNA文件": "",
                "Topology": args.topology,
                "序列核对": "FAIL",
                "备注": "没有找到FASTA序列",
            })
            continue

        for record in records:
            total_records += 1
            header = record["header"]
            sequence = record["sequence"]
            valid, reason = validate_dna_sequence(sequence)
            if not valid:
                failed += 1
                results.append({
                    "FASTA文件": fasta_file.name,
                    "FASTA标题": header,
                    "序列长度_bp": len(sequence),
                    "DNA文件": "",
                    "Topology": args.topology,
                    "序列核对": "FAIL",
                    "备注": reason,
                })
                print(f"  FAIL {header}: {reason}")
                continue

            if len(records) == 1:
                filename = safe_filename(fasta_file.stem) + ".dna"
            else:
                filename = safe_filename(fasta_file.stem) + "__" + safe_filename(header) + ".dna"

            output_file = make_unique_path(output_dir / filename)
            try:
                verified, written_sequence = convert_sequence(sequence, output_file, args.topology)
                if not verified:
                    failed += 1
                    results.append({
                        "FASTA文件": fasta_file.name,
                        "FASTA标题": header,
                        "序列长度_bp": len(sequence),
                        "DNA文件": output_file.name,
                        "Topology": args.topology,
                        "序列核对": "FAIL",
                        "备注": (
                            f"写入后序列不一致: FASTA {len(sequence)} bp, "
                            f"DNA {len(written_sequence)} bp"
                        ),
                    })
                    print(f"  FAIL {header}: sequence verification failed")
                else:
                    success += 1
                    results.append({
                        "FASTA文件": fasta_file.name,
                        "FASTA标题": header,
                        "序列长度_bp": len(sequence),
                        "DNA文件": output_file.name,
                        "Topology": args.topology,
                        "序列核对": "PASS",
                        "备注": "FASTA与DNA序列完全一致（含大小写）",
                    })
                    print(f"  PASS {header} -> {output_file.name}")
            except Exception as exc:
                maybe_traceback(args.debug)
                failed += 1
                results.append({
                    "FASTA文件": fasta_file.name,
                    "FASTA标题": header,
                    "序列长度_bp": len(sequence),
                    "DNA文件": "",
                    "Topology": args.topology,
                    "序列核对": "FAIL",
                    "备注": f"{type(exc).__name__}: {exc}",
                })
                print(f"  FAIL {header}: {exc}")

    fieldnames = [
        "FASTA文件", "FASTA标题", "序列长度_bp", "DNA文件",
        "Topology", "序列核对", "备注",
    ]
    with report_file.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print("\n" + "=" * 72)
    print(f"FASTA files : {len(fasta_files)}")
    print(f"Sequences   : {total_records}")
    print(f"PASS        : {success}")
    print(f"FAIL        : {failed}")
    print(f"Report      : {report_file}")
    print("=" * 72)


if __name__ == "__main__":
    main()
