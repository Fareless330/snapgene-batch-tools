# -*- coding: utf-8 -*-
"""
batch_insert_dna.py

SnapGene .dna 批量插入/替换工具
Batch Insert/Replace Tool for SnapGene .dna Files

用途 / Purpose
--------------
将一个文件夹中的多个“插入片段 .dna”逐个替换到同一个 SnapGene 载体的指定区域。
Batch-replace a defined region of one SnapGene vector with multiple insert .dna files.

这里使用“插入片段 / insert fragment”，而不是强制限定为 gene 或 CDS：
The input is intentionally called an "insert fragment" rather than gene/CDS:
- 可以是完整 CDS，也可以是其他 DNA 片段；
  It may be a complete CDS or another DNA fragment.
- 插入片段中的 Feature 和 Primer 会随片段一起复制到新载体；
  Features and Primers stored in the insert .dna are copied into the new construct.
- DNA 序列保持原始 5'→3' 顺序和大小写。
  Insert sequence orientation and letter case are preserved exactly.

插入位置 / Replacement region
-----------------------------
支持两种方式 / Two modes are supported:

1. feature（推荐 / recommended）
   按载体中的 Feature 名称寻找占位区域，例如 INSERT_CDS。
   Locate a placeholder region by Feature name, e.g. INSERT_CDS.

2. coordinate
   直接输入 SnapGene 界面中的 1-based inclusive 起点和终点。
   Enter 1-based inclusive coordinates as displayed in SnapGene.

安全限制：feature 模式目前只接受一个连续 segment 的占位 Feature。
Safety limitation: feature mode currently accepts one contiguous placeholder segment only.
跨 origin 或复杂多 segment 占位区域不会被程序猜测处理。
Cross-origin or complex multi-segment placeholders are rejected rather than guessed.

输出命名 / Output naming
------------------------
支持三种命名模式 / Three naming modes:

1. simple（默认 / default）
   完全不解析插入文件名：
   Does not parse the insert file name:
       {insert_name}_{vector_name}.dna

2. legacy
   兼容原有实验室命名：按最后一个下划线拆分文件名。
   Compatible with the original lab convention: split at the LAST underscore.

   例如 / Example:
       GeneA_EXP001.dna
       gene_id       = GeneA
       experiment_id = EXP001

   可选 promoter 标签后，默认输出：
   With an optional promoter label, output is:
       {experiment_id}_{promoter}_{gene_id}_{vector_name}.dna

3. custom
   用户自行提供模板 / User-defined template.
   可用占位符 / Available placeholders:
       {insert_name}
       {vector_name}
       {gene_id}
       {experiment_id}
       {promoter}

   {gene_id}/{experiment_id} 会尝试按“最后一个下划线”解析；
   {gene_id}/{experiment_id} are parsed by the last underscore when possible.

Primer 注意事项 / Primer note
-----------------------------
序列替换后，原 binding-site 坐标可能失效。本工具会清除被保留 Primer 的旧 binding sites，
避免把旧坐标错误地带入新载体；与替换区域重叠的载体 Primer 默认删除。
After sequence replacement, old Primer binding-site coordinates may be stale. The script clears
old binding sites for retained Primers and, by default, removes vector Primers overlapping the
replacement region.

因此输出 .dna 打开后，应在 SnapGene 中人工检查 Primer 的重新匹配/结合位置。
After opening the output .dna, verify Primer matching/binding positions in SnapGene manually.

输入源安全 / Input safety
-------------------------
- 不修改原载体文件。
  The source vector is never modified.
- 不修改原插入片段文件。
  Source insert files are never modified.
- 每个构建都重新读取原始载体，样本之间不会串改。
  The original vector is re-read for every construct.
- 输出后自动回读并验证长度和插入序列。
  Each output is re-opened and checked for expected length and exact inserted sequence.

使用 / Usage
------------
交互式 / Interactive:
    python batch_insert_dna.py

命令行示例 / Command-line example:
    python batch_insert_dna.py \
        --vector vector.dna \
        --insert-dir inserts \
        --output-dir constructs \
        --insert-feature INSERT_CDS \
        --name-mode simple

兼容原命名 / Legacy naming:
    python batch_insert_dna.py \
        --vector vector.dna \
        --insert-dir inserts \
        --output-dir constructs \
        --name-mode legacy \
        --promoter PROM1

依赖 / Dependency
-----------------
    pip install -U sgffp

API 测试目标 / Tested API target: sgffp 0.22.1
"""

from __future__ import annotations

import argparse
import copy
import csv
import re
import sys
import traceback
from pathlib import Path

try:
    from sgffp import SgffReader, SgffWriter
except ImportError:
    print("错误 / ERROR: sgffp 未安装 / is not installed.")
    print("请运行 / Run: pip install -U sgffp")
    sys.exit(1)


# =============================================================================
# 通用小工具 / General helpers
# =============================================================================

def clean_path_text(text: str) -> str:
    """清理 Windows 复制路径的首尾引号。 / Remove surrounding quotes from pasted paths."""
    text = text.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in {'"', "'"}:
        text = text[1:-1].strip()
    return text


def prompt_path(prompt: str, default: Path | None = None) -> Path:
    """交互式询问路径。 / Ask for a path interactively."""
    print()
    print(prompt)
    if default is not None:
        print(f"直接按 Enter 使用默认路径 / Press Enter for default: {default}")
    raw = clean_path_text(input("> "))
    if raw:
        return Path(raw)
    if default is not None:
        return default
    raise ValueError("未提供路径 / No path provided")


def prompt_choice(prompt: str, choices: dict[str, str], default: str) -> str:
    """显示简单编号菜单。 / Display a simple numbered menu."""
    print()
    print(prompt)
    for key, text in choices.items():
        mark = " [default]" if key == default else ""
        print(f"  {key}. {text}{mark}")
    raw = input("> ").strip()
    return raw if raw in choices else default


def prompt_yes_no(prompt: str, default: bool = False) -> bool:
    suffix = "[Y/n]" if default else "[y/N]"
    raw = input(f"{prompt} {suffix}: ").strip().lower()
    if not raw:
        return default
    return raw in {"y", "yes", "1", "true"}


def safe_output_filename(name: str) -> str:
    """生成 Windows 兼容输出文件名，同时尽量保留可读性。 / Make a Windows-safe file name."""
    name = re.sub(r'[<>:"/\\|?*]', "_", name).strip().rstrip(" .")
    return name or "construct.dna"


def parse_last_underscore(stem: str) -> tuple[str, str]:
    """
    按最后一个下划线拆分 gene_id / experiment_id。
    Split gene_id / experiment_id at the LAST underscore.
    """
    if "_" not in stem:
        raise ValueError(
            f"文件名无法按最后一个下划线拆分 / Cannot split by last underscore: {stem}"
        )
    gene_id, experiment_id = stem.rsplit("_", 1)
    gene_id = gene_id.strip()
    experiment_id = experiment_id.strip()
    if not gene_id or not experiment_id:
        raise ValueError(f"文件名拆分结果为空 / Empty parsed field: {stem}")
    return gene_id, experiment_id


def optional_last_underscore(stem: str) -> tuple[str, str]:
    """自定义模板使用：能拆就拆，不能拆时 gene_id=stem。 / Best-effort parsing for custom templates."""
    try:
        return parse_last_underscore(stem)
    except ValueError:
        return stem, ""


# =============================================================================
# 参数 / Arguments
# =============================================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Batch replace a SnapGene vector region with insert .dna files."
    )
    parser.add_argument("--vector", type=Path, default=None, help="Vector .dna file")
    parser.add_argument("--insert-dir", type=Path, default=None, help="Folder containing insert .dna files")
    parser.add_argument("--output-dir", type=Path, default=None, help="Output folder")

    parser.add_argument(
        "--insert-mode",
        choices=["feature", "coordinate"],
        default=None,
        help="Locate replacement region by feature or coordinate",
    )
    parser.add_argument(
        "--insert-feature",
        default=None,
        help="Placeholder Feature name in feature mode (default: INSERT_CDS)",
    )
    parser.add_argument("--start", type=int, default=None, help="1-based inclusive start in coordinate mode")
    parser.add_argument("--end", type=int, default=None, help="1-based inclusive end in coordinate mode")

    parser.add_argument(
        "--name-mode",
        choices=["simple", "legacy", "custom"],
        default=None,
        help="Output naming mode",
    )
    parser.add_argument("--promoter", default=None, help="Optional promoter label for legacy/custom naming")
    parser.add_argument("--template", default=None, help="Custom output name template")

    parser.add_argument("--limit", type=int, default=None, help="Process only the first N insert files")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing output files")
    parser.add_argument(
        "--keep-overlap-vector-primers",
        action="store_true",
        help="Keep vector Primers overlapping the replaced region (old binding sites are still cleared)",
    )
    parser.add_argument("--debug", action="store_true", help="Print full traceback on failure")
    return parser.parse_args()


# =============================================================================
# 插入区域 / Replacement region
# =============================================================================

def find_insert_feature(vector, feature_name: str):
    """按名称唯一定位占位 Feature（忽略大小写和首尾空格）。 / Find one placeholder Feature by name."""
    if not vector.has_features:
        raise ValueError("载体没有 Feature / Vector has no Features")

    target = feature_name.strip().casefold()
    matches = [
        feature
        for feature in vector.features
        if str(feature.name).strip().casefold() == target
    ]

    if not matches:
        raise ValueError(f"载体中未找到 Feature / Feature not found: {feature_name}")
    if len(matches) > 1:
        raise ValueError(
            f"找到多个同名 Feature，无法唯一定位 / Multiple matching Features: {feature_name} ({len(matches)})"
        )
    return matches[0]


def get_replace_region(
    vector,
    insert_mode: str,
    feature_name: str,
    start_1based: int | None,
    end_1based: int | None,
):
    """返回 0-based half-open 区间 [start, end)。 / Return a 0-based half-open replacement interval."""
    sequence_length = len(str(vector.sequence.value))

    if insert_mode == "feature":
        feature = find_insert_feature(vector, feature_name)
        segments = list(feature.segments)
        if len(segments) != 1:
            raise ValueError(
                "占位 Feature 必须只有一个连续 segment；复杂/跨 origin Feature 请改用坐标模式。\n"
                "Placeholder Feature must contain one contiguous segment; use coordinate mode otherwise."
            )
        start = int(segments[0].start)
        end = int(segments[0].end)
        if not (0 <= start < end <= sequence_length):
            raise ValueError("占位 Feature 坐标无效 / Invalid placeholder Feature coordinates")
        return start, end, feature

    if start_1based is None or end_1based is None:
        raise ValueError("坐标模式需要 start/end / Coordinate mode requires --start and --end")
    if start_1based < 1 or end_1based < start_1based:
        raise ValueError("坐标范围无效 / Invalid coordinate range")
    if end_1based > sequence_length:
        raise ValueError(
            f"终点超过载体长度 / End exceeds vector length: {end_1based} > {sequence_length}"
        )

    return start_1based - 1, end_1based, None


def interval_overlaps(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    """判断两个 half-open 区间是否相交。 / Test overlap between two half-open intervals."""
    return a_start < b_end and a_end > b_start


# =============================================================================
# Feature 坐标 / Feature coordinates
# =============================================================================

def shift_vector_feature_after_replacement(feature, start: int, end: int, delta: int):
    """
    替换区前的载体 Feature 不动；替换区后的整体平移；其他重叠 Feature 直接报错。
    Keep Features before the region, shift Features after it, and reject other overlaps.
    """
    new_feature = copy.deepcopy(feature)

    for segment in new_feature.segments:
        if int(segment.end) <= start:
            continue
        if int(segment.start) >= end:
            segment.start = int(segment.start) + delta
            segment.end = int(segment.end) + delta
            continue
        raise ValueError(
            f"载体 Feature 与替换区域重叠 / Vector Feature overlaps replacement region: "
            f"{feature.name} (type={feature.type})"
        )

    return new_feature


def shift_insert_feature_into_vector(feature, insert_start: int):
    """将插入片段 Feature 整体平移到载体位置。 / Shift an insert Feature into vector coordinates."""
    new_feature = copy.deepcopy(feature)
    for segment in new_feature.segments:
        segment.start = int(segment.start) + insert_start
        segment.end = int(segment.end) + insert_start
    return new_feature


def rebuild_vector_features(vector, placeholder_feature, feature_name: str, start: int, end: int, delta: int):
    """删除占位 Feature，并重建其他载体 Feature。 / Remove placeholder and rebuild vector Features."""
    if not vector.has_features:
        return

    old_features = [copy.deepcopy(f) for f in vector.features]
    vector.features.clear()
    removed_placeholder = placeholder_feature is None

    for feature in old_features:
        is_placeholder = (
            placeholder_feature is not None
            and str(feature.name).strip().casefold() == feature_name.strip().casefold()
        )
        if is_placeholder:
            removed_placeholder = True
            continue

        vector.features.add(
            shift_vector_feature_after_replacement(feature, start, end, delta)
        )

    if not removed_placeholder:
        raise RuntimeError("未能移除占位 Feature / Failed to remove placeholder Feature")


def add_insert_features(vector, insert_obj, insert_start: int) -> list[str]:
    """复制插入片段中的所有 Feature。 / Copy all Features from the insert fragment."""
    if not insert_obj.has_features:
        return []

    added: list[str] = []
    for feature in insert_obj.features:
        new_feature = shift_insert_feature_into_vector(feature, insert_start)
        vector.features.add(new_feature)
        added.append(str(new_feature.name))
    return added


# =============================================================================
# Primer 处理 / Primer handling
# =============================================================================

def site_intervals(binding_site, sequence_length: int) -> list[tuple[int, int]]:
    """将可能跨 origin 的 binding site 转为普通区间。 / Expand a possible cross-origin binding site."""
    start = int(binding_site.start)
    end = int(binding_site.end)
    if start <= end:
        return [(start, end)]
    return [(start, sequence_length), (0, end)]


def primer_overlaps_region(primer, start: int, end: int, sequence_length: int) -> bool:
    try:
        sites = list(primer.binding_sites)
    except Exception:
        return False

    for site in sites:
        for site_start, site_end in site_intervals(site, sequence_length):
            if interval_overlaps(site_start, site_end, start, end):
                return True
    return False


def rebuild_vector_primers(
    vector,
    start: int,
    end: int,
    original_vector_length: int,
    remove_overlapping: bool,
) -> list[str]:
    """
    清除保留 Primer 的旧 binding sites；默认删除跨替换区的载体 Primer。
    Clear stale binding sites and, by default, remove vector Primers overlapping the replaced region.
    """
    if not vector.has_primers:
        return []

    old_primers = [copy.deepcopy(p) for p in vector.primers]
    vector.primers.clear()
    removed: list[str] = []

    for primer in old_primers:
        overlaps = primer_overlaps_region(
            primer, start, end, original_vector_length
        )
        if overlaps and remove_overlapping:
            removed.append(str(primer.name))
            continue

        primer.clear_binding_sites()
        vector.primers.add(primer)

    return removed


def add_insert_primers(vector, insert_obj) -> list[str]:
    """复制插入片段 Primer，但清除原片段中的旧 binding-site 坐标。 / Copy insert Primers without stale sites."""
    if not insert_obj.has_primers:
        return []

    added: list[str] = []
    for primer in insert_obj.primers:
        new_primer = copy.deepcopy(primer)
        new_primer.clear_binding_sites()
        vector.primers.add(new_primer)
        added.append(str(new_primer.name))
    return added


# =============================================================================
# 输出命名 / Output naming
# =============================================================================

def build_output_name(
    insert_file: Path,
    vector_file: Path,
    name_mode: str,
    promoter: str,
    custom_template: str | None,
) -> str:
    insert_name = insert_file.stem
    vector_name = vector_file.stem
    gene_id, experiment_id = optional_last_underscore(insert_name)

    values = {
        "insert_name": insert_name,
        "vector_name": vector_name,
        "gene_id": gene_id,
        "experiment_id": experiment_id,
        "promoter": promoter,
    }

    if name_mode == "simple":
        raw = f"{insert_name}_{vector_name}"

    elif name_mode == "legacy":
        gene_id, experiment_id = parse_last_underscore(insert_name)
        pieces = [experiment_id]
        if promoter:
            pieces.append(promoter)
        pieces.extend([gene_id, vector_name])
        raw = "_".join(pieces)

    else:
        template = custom_template or "{insert_name}_{vector_name}"
        try:
            raw = template.format(**values)
        except KeyError as exc:
            raise ValueError(
                f"自定义模板包含未知占位符 / Unknown placeholder in custom template: {exc}"
            ) from exc

    if not raw.lower().endswith(".dna"):
        raw += ".dna"
    return safe_output_filename(raw)


# =============================================================================
# 单个构建 / One construct
# =============================================================================

def build_one_construct(
    insert_file: Path,
    vector_file: Path,
    output_dir: Path,
    insert_mode: str,
    feature_name: str,
    start_1based: int | None,
    end_1based: int | None,
    name_mode: str,
    promoter: str,
    custom_template: str | None,
    overwrite: bool,
    remove_overlap_vector_primers: bool,
) -> tuple[Path, dict[str, object]]:
    vector = SgffReader.from_file(vector_file)
    insert_obj = SgffReader.from_file(insert_file)

    original_vector_seq = str(vector.sequence.value)
    insert_seq = str(insert_obj.sequence.value)

    if not insert_seq:
        raise ValueError("插入片段序列为空 / Insert sequence is empty")

    start, end, placeholder_feature = get_replace_region(
        vector,
        insert_mode,
        feature_name,
        start_1based,
        end_1based,
    )

    replaced_length = end - start
    delta = len(insert_seq) - replaced_length

    # 1. 重建载体 Feature / rebuild vector Features
    rebuild_vector_features(
        vector,
        placeholder_feature,
        feature_name,
        start,
        end,
        delta,
    )

    # 2. 处理载体 Primer / handle vector Primers
    removed_vector_primers = rebuild_vector_primers(
        vector,
        start,
        end,
        len(original_vector_seq),
        remove_overlap_vector_primers,
    )

    # 3. 替换序列 / replace sequence
    new_sequence = original_vector_seq[:start] + insert_seq + original_vector_seq[end:]
    vector.set_sequence(
        new_sequence,
        operation="replace",
        record_history=False,
    )

    # 4. 搬入插入片段注释 / copy insert Features and Primers
    added_features = add_insert_features(vector, insert_obj, start)
    added_primers = add_insert_primers(vector, insert_obj)

    # 5. 输出命名 / output naming
    output_name = build_output_name(
        insert_file,
        vector_file,
        name_mode,
        promoter,
        custom_template,
    )
    output_path = output_dir / output_name

    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"输出已存在；使用 --overwrite 才会覆盖 / Output exists: {output_path}"
        )

    SgffWriter.to_file(vector, output_path, preserve=True)

    # 6. 回读 QC / re-open QC
    check = SgffReader.from_file(output_path)
    expected_length = len(original_vector_seq) - replaced_length + len(insert_seq)

    if len(str(check.sequence.value)) != expected_length:
        raise RuntimeError(
            f"QC 长度失败 / Length QC failed: {len(str(check.sequence.value))} != {expected_length}"
        )

    inserted_check = str(check.sequence.value)[start : start + len(insert_seq)]
    if inserted_check != insert_seq:
        raise RuntimeError("QC 插入序列不一致 / Insert sequence QC failed")

    info = {
        "输入文件": insert_file.name,
        "插入片段": insert_file.stem,
        "插入长度_bp": len(insert_seq),
        "替换区域": f"{start + 1}-{end}",
        "替换区长度_bp": replaced_length,
        "载体长度变化_bp": delta,
        "加入Feature数": len(added_features),
        "加入Primer数": len(added_primers),
        "删除载体Primer数": len(removed_vector_primers),
        "输出文件": output_path.name,
        "状态": "PASS",
        "备注": "Primer binding sites需在SnapGene中复核",
    }
    return output_path, info


# =============================================================================
# 报告 / Report
# =============================================================================

def write_report(rows: list[dict[str, object]], output_dir: Path) -> Path:
    report = output_dir / "batch_insert_report.csv"
    headers = [
        "输入文件",
        "插入片段",
        "插入长度_bp",
        "替换区域",
        "替换区长度_bp",
        "载体长度变化_bp",
        "加入Feature数",
        "加入Primer数",
        "删除载体Primer数",
        "输出文件",
        "状态",
        "备注",
    ]
    with report.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in headers})
    return report


# =============================================================================
# Main
# =============================================================================

def main() -> None:
    args = parse_args()
    base_dir = Path(__file__).resolve().parent

    print()
    print("=" * 80)
    print("SnapGene .dna 批量插入/替换工具")
    print("Batch Insert/Replace Tool for SnapGene .dna")
    print("=" * 80)

    vector_file = (
        args.vector
        if args.vector is not None
        else prompt_path("请输入载体 .dna 文件 / Vector .dna file:")
    ).expanduser().resolve()

    insert_dir = (
        args.insert_dir
        if args.insert_dir is not None
        else prompt_path("请输入插入片段 .dna 文件夹 / Insert .dna folder:", base_dir / "DNA_inserts")
    ).expanduser().resolve()

    output_dir = (
        args.output_dir
        if args.output_dir is not None
        else prompt_path("请输入输出文件夹 / Output folder:", base_dir / "Construct_output")
    ).expanduser().resolve()

    if not vector_file.is_file():
        print(f"错误 / ERROR: 找不到载体文件 / Vector not found: {vector_file}")
        return
    if not insert_dir.is_dir():
        print(f"错误 / ERROR: 找不到插入文件夹 / Insert folder not found: {insert_dir}")
        return
    if insert_dir == output_dir:
        print("错误 / ERROR: 输入片段文件夹和输出文件夹不能相同 / input and output folders must differ")
        return

    output_dir.mkdir(parents=True, exist_ok=True)

    # 插入区域模式 / region mode
    if args.insert_mode is not None:
        insert_mode = args.insert_mode
    else:
        choice = prompt_choice(
            "请选择插入区域定位方式 / Choose replacement-region mode:",
            {"1": "feature（按占位 Feature 名称 / by placeholder Feature name）",
             "2": "coordinate（按 SnapGene 坐标 / by SnapGene coordinates）"},
            "1",
        )
        insert_mode = "feature" if choice == "1" else "coordinate"

    feature_name = args.insert_feature or "INSERT_CDS"
    start_1based = args.start
    end_1based = args.end

    if insert_mode == "feature" and args.insert_feature is None:
        print()
        raw = input(f"占位 Feature 名称 / Placeholder Feature name [{feature_name}]: ").strip()
        if raw:
            feature_name = raw
    elif insert_mode == "coordinate":
        if start_1based is None:
            start_1based = int(input("SnapGene 起点（1-based）/ Start: ").strip())
        if end_1based is None:
            end_1based = int(input("SnapGene 终点（inclusive）/ End: ").strip())

    # 命名模式 / naming mode
    if args.name_mode is not None:
        name_mode = args.name_mode
    else:
        choice = prompt_choice(
            "请选择输出命名方式 / Choose output naming mode:",
            {"1": "simple（默认，不解析文件名 / default, no filename parsing）",
             "2": "legacy（最后一个下划线拆 gene_id / experiment_id）",
             "3": "custom（自定义模板 / custom template）"},
            "1",
        )
        name_mode = {"1": "simple", "2": "legacy", "3": "custom"}[choice]

    promoter = args.promoter or ""
    custom_template = args.template

    if name_mode in {"legacy", "custom"} and args.promoter is None:
        promoter = input("Promoter 标签（可留空 / optional）: ").strip()

    if name_mode == "custom" and custom_template is None:
        print("可用占位符 / Available: {insert_name} {vector_name} {gene_id} {experiment_id} {promoter}")
        custom_template = input(
            "输出模板 / Template [{insert_name}_{vector_name}.dna]: "
        ).strip() or "{insert_name}_{vector_name}.dna"

    overwrite = args.overwrite
    if not args.overwrite:
        overwrite = prompt_yes_no("已有同名输出时是否覆盖？ / Overwrite existing outputs?", default=False)

    remove_overlap_vector_primers = not args.keep_overlap_vector_primers

    insert_files = sorted(
        [
            path
            for path in insert_dir.iterdir()
            if path.is_file()
            and path.suffix.lower() == ".dna"
            and path.resolve() != vector_file
        ],
        key=lambda p: p.name.casefold(),
    )

    if args.limit is not None:
        if args.limit < 1:
            print("错误 / ERROR: --limit 必须 >= 1")
            return
        insert_files = insert_files[: args.limit]

    if not insert_files:
        print(f"没有找到插入 .dna / No insert .dna files found: {insert_dir}")
        return

    print()
    print(f"载体 / Vector       : {vector_file}")
    print(f"插入文件夹 / Inserts: {insert_dir}")
    print(f"输出 / Output       : {output_dir}")
    print(f"定位模式 / Region   : {insert_mode}")
    if insert_mode == "feature":
        print(f"占位 Feature        : {feature_name}")
    else:
        print(f"坐标 / Coordinates  : {start_1based}-{end_1based}")
    print(f"命名模式 / Naming   : {name_mode}")
    print(f"数量 / Files        : {len(insert_files)}")
    print()

    rows: list[dict[str, object]] = []
    success = 0
    failed = 0

    for index, insert_file in enumerate(insert_files, start=1):
        print("-" * 80)
        print(f"[{index}/{len(insert_files)}] {insert_file.name}")

        try:
            output_path, info = build_one_construct(
                insert_file=insert_file,
                vector_file=vector_file,
                output_dir=output_dir,
                insert_mode=insert_mode,
                feature_name=feature_name,
                start_1based=start_1based,
                end_1based=end_1based,
                name_mode=name_mode,
                promoter=promoter,
                custom_template=custom_template,
                overwrite=overwrite,
                remove_overlap_vector_primers=remove_overlap_vector_primers,
            )
            rows.append(info)
            success += 1
            print(f"PASS -> {output_path.name}")

        except Exception as exc:
            failed += 1
            message = f"{type(exc).__name__}: {exc}"
            rows.append({
                "输入文件": insert_file.name,
                "插入片段": insert_file.stem,
                "状态": "FAIL",
                "备注": message,
            })
            print(f"FAIL -> {message}")
            if args.debug:
                traceback.print_exc()

    report = write_report(rows, output_dir)

    print()
    print("=" * 80)
    print(f"完成 / Done: PASS={success}, FAIL={failed}")
    print(f"报告 / Report: {report}")
    print("提醒 / Reminder: 请在 SnapGene 中复核输出载体的 Primer binding sites。")
    print("Verify Primer binding sites in SnapGene after opening the output constructs.")
    print("=" * 80)


if __name__ == "__main__":
    main()
