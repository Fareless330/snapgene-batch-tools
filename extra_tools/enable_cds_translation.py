# ============================================================
# 批量开启 SnapGene CDS Translation / Batch-enable CDS Translation:
#
# "Translate this feature in Sequence view"
# "在序列视图中翻译此特征"
#
# 功能：
#
# 1. 批量读取 .dna
# 2. 查找所有 CDS Feature
# 3. 不修改：
#       - DNA序列
#       - CDS名称
#       - CDS范围
#       - CDS方向
#       - 其他 Feature
#       - Primer
#
# 4. 只把 CDS 每个 segment 的：
#
#       translated = True
#
# 5. 写入新的文件夹
# 6. 重新读取验证
# 7. 输出 Excel 报告
#
#
# 状态：
#
# PASS
#   找到 CDS，并成功开启翻译
#
# ALREADY_ON
#   原文件 CDS 已经开启翻译
#   原文件直接复制到输出文件夹
#
# NO_CDS
#   没有 CDS
#   不做修改，但仍复制到输出文件夹
#
# FAIL
#   文件处理失败
#
#
# 安装 / Installation:
#
# pip install -U sgffp openpyxl
#
# ============================================================


from pathlib import Path
import shutil
import sys


# ============================================================
# 导入 sgffp
# ============================================================

try:

    from sgffp import (
        SgffReader,
        SgffWriter,
    )

except ImportError:

    print("=" * 75)

    print("错误：没有安装 sgffp")

    print()

    print("请运行：")

    print()

    print("pip install -U sgffp")

    print("=" * 75)

    input("\n按 Enter 键退出...")

    sys.exit(1)


# ============================================================
# 导入 Excel
# ============================================================

try:

    from openpyxl import Workbook

    from openpyxl.styles import (
        Font,
        PatternFill,
        Alignment,
    )

    from openpyxl.utils import (
        get_column_letter,
    )

except ImportError:

    print("=" * 75)

    print("错误：没有安装 openpyxl")

    print()

    print("请运行：")

    print()

    print("pip install -U openpyxl")

    print("=" * 75)

    input("\n按 Enter 键退出...")

    sys.exit(1)


# ============================================================
# 默认路径 / Default paths
#
# 这是一个旧文件修复工具，不属于 01-05 主流程。
# This is a legacy repair utility and is not required by the 01-05 core workflow.
#
# 默认从脚本旁边的 DNA_input 读取，并写入 translation_enabled_DNA。
# By default it reads from DNA_input beside this script and writes to
# translation_enabled_DNA. Change these two paths if needed.
# ============================================================

BASE_DIR = Path(__file__).resolve().parent
INPUT_DIR = BASE_DIR / "DNA_input"
OUTPUT_DIR = BASE_DIR / "translation_enabled_DNA"


# ============================================================
# Excel
# ============================================================

REPORT_FILE = (
    OUTPUT_DIR
    / "CDS_translation_report.xlsx"
)


# ============================================================
# 获取所有 CDS
# ============================================================

def get_cds_features(sgff):

    cds_features = []

    try:

        if not sgff.has_features:

            return cds_features


        for feature in sgff.features:

            feature_type = (
                str(feature.type)
                .strip()
                .upper()
            )

            if feature_type == "CDS":

                cds_features.append(
                    feature
                )


    except Exception:

        pass


    return cds_features


# ============================================================
# 判断一个 CDS 是否已经全部开启 translation
# ============================================================

def cds_translation_is_on(
    feature
):

    # 没有 segment 就不能认为正常开启
    if not feature.segments:

        return False


    for segment in feature.segments:

        try:

            if not bool(
                segment.translated
            ):

                return False

        except Exception:

            return False


    return True


# ============================================================
# 开启一个 CDS 的 translation
# ============================================================

def enable_feature_translation(
    feature
):

    changed_segments = 0


    for segment in feature.segments:

        try:

            if not bool(
                segment.translated
            ):

                segment.translated = True

                changed_segments += 1

        except Exception:

            # 如果属性读取异常，
            # 仍尝试直接设为 True
            segment.translated = True

            changed_segments += 1


    return changed_segments


# ============================================================
# 获取 CDS 名称
# ============================================================

def get_feature_name(feature):

    try:

        name = str(
            feature.name
        )

        if name:

            return name

    except Exception:

        pass


    return "未命名CDS"


# ============================================================
# 处理单个文件
# ============================================================

def process_file(
    dna_file
):

    result = {

        "文件名":
            dna_file.name,

        "序列长度_bp":
            "",

        "CDS数量":
            "",

        "CDS名称":
            "",

        "原已开启翻译的CDS数":
            "",

        "本次开启翻译的CDS数":
            "",

        "修改Segment数":
            "",

        "序列一致性验证":
            "",

        "翻译标志验证":
            "",

        "输出文件":
            "",

        "状态":
            "",

        "备注":
            "",
    }


    output_file = (
        OUTPUT_DIR
        / dna_file.name
    )


    try:

        # ====================================================
        # 读取
        # ====================================================

        sgff = SgffReader.from_file(
            dna_file
        )


        original_sequence = str(
            sgff.sequence.value
        )


        result[
            "序列长度_bp"
        ] = len(
            original_sequence
        )


        # ====================================================
        # CDS
        # ====================================================

        cds_features = (
            get_cds_features(
                sgff
            )
        )


        result[
            "CDS数量"
        ] = len(
            cds_features
        )


        # ====================================================
        # 没有 CDS
        #
        # 不修改，但仍然复制文件
        # ====================================================

        if not cds_features:

            shutil.copy2(
                dna_file,
                output_file
            )


            result[
                "CDS名称"
            ] = ""


            result[
                "原已开启翻译的CDS数"
            ] = 0


            result[
                "本次开启翻译的CDS数"
            ] = 0


            result[
                "修改Segment数"
            ] = 0


            result[
                "序列一致性验证"
            ] = "PASS"


            result[
                "翻译标志验证"
            ] = "N/A"


            result[
                "输出文件"
            ] = output_file.name


            result[
                "状态"
            ] = "NO_CDS"


            result[
                "备注"
            ] = (
                "未检测到 CDS；"
                "原 .dna 文件已原样复制到输出文件夹。"
            )


            return result


        # ====================================================
        # CDS names
        # ====================================================

        cds_names = [

            get_feature_name(
                feature
            )

            for feature
            in cds_features
        ]


        result[
            "CDS名称"
        ] = " | ".join(
            cds_names
        )


        # ====================================================
        # 看原来多少个已经开启
        # ====================================================

        already_on_count = sum(

            1

            for feature
            in cds_features

            if cds_translation_is_on(
                feature
            )
        )


        result[
            "原已开启翻译的CDS数"
        ] = already_on_count


        # ====================================================
        # 如果所有 CDS 已经开启
        #
        # 不重新编码文件
        # 直接原样复制
        # ====================================================

        if (
            already_on_count
            == len(cds_features)
        ):

            shutil.copy2(
                dna_file,
                output_file
            )


            result[
                "本次开启翻译的CDS数"
            ] = 0


            result[
                "修改Segment数"
            ] = 0


            result[
                "序列一致性验证"
            ] = "PASS"


            result[
                "翻译标志验证"
            ] = "PASS"


            result[
                "输出文件"
            ] = output_file.name


            result[
                "状态"
            ] = "ALREADY_ON"


            result[
                "备注"
            ] = (
                "所有 CDS 原本已经开启"
                "“在序列视图中翻译此特征”；"
                "原文件已直接复制。"
            )


            return result


        # ====================================================
        # 开启 translation
        # ====================================================

        changed_cds_count = 0

        changed_segment_count = 0


        for feature in cds_features:

            was_on = (
                cds_translation_is_on(
                    feature
                )
            )


            changed_segments = (
                enable_feature_translation(
                    feature
                )
            )


            changed_segment_count += (
                changed_segments
            )


            if (
                not was_on
                and
                cds_translation_is_on(
                    feature
                )
            ):

                changed_cds_count += 1


        result[
            "本次开启翻译的CDS数"
        ] = changed_cds_count


        result[
            "修改Segment数"
        ] = changed_segment_count


        # ====================================================
        # 非常重要
        #
        # sgffp 的 Feature 是解析后的 model。
        #
        # 直接修改：
        #
        # segment.translated = True
        #
        # 后，需要把 Feature model 同步回
        # SnapGene Block 10。
        # ====================================================

        sgff.features._sync()


        # ====================================================
        # 写出新文件
        #
        # preserve=True：
        # 尽可能保留原 SnapGene 文件版本和其他内容
        # ====================================================

        SgffWriter.to_file(

            sgff,

            output_file,

            preserve=True,
        )


        # ====================================================
        # 重新读取验证
        # ====================================================

        verify_sgff = (
            SgffReader.from_file(
                output_file
            )
        )


        verify_sequence = str(
            verify_sgff.sequence.value
        )


        # ====================================================
        # 验证 1：
        # DNA 序列绝对不能变化
        # ====================================================

        if (
            verify_sequence
            == original_sequence
        ):

            result[
                "序列一致性验证"
            ] = "PASS"


        else:

            result[
                "序列一致性验证"
            ] = "FAIL"


            result[
                "翻译标志验证"
            ] = "未执行"


            result[
                "输出文件"
            ] = output_file.name


            result[
                "状态"
            ] = "FAIL"


            result[
                "备注"
            ] = (
                "严重错误：修改 translation flag 后"
                " DNA 序列发生变化。"
            )


            return result


        # ====================================================
        # 验证 2：
        # CDS数量
        # ====================================================

        verify_cds = (
            get_cds_features(
                verify_sgff
            )
        )


        if (
            len(verify_cds)
            != len(cds_features)
        ):

            result[
                "翻译标志验证"
            ] = "FAIL"


            result[
                "输出文件"
            ] = output_file.name


            result[
                "状态"
            ] = "FAIL"


            result[
                "备注"
            ] = (
                "重新读取后 CDS 数量发生变化。"
            )


            return result


        # ====================================================
        # 验证 3：
        # 每个 CDS 的每个 segment
        # translated 都必须为 True
        # ====================================================

        failed_cds = []


        for feature in verify_cds:

            if not cds_translation_is_on(
                feature
            ):

                failed_cds.append(
                    get_feature_name(
                        feature
                    )
                )


        if failed_cds:

            result[
                "翻译标志验证"
            ] = "FAIL"


            result[
                "输出文件"
            ] = output_file.name


            result[
                "状态"
            ] = "FAIL"


            result[
                "备注"
            ] = (

                "以下 CDS 的 translation flag "
                "重新读取后仍未开启："

                + " | ".join(
                    failed_cds
                )
            )


            return result


        # ====================================================
        # PASS
        # ====================================================

        result[
            "翻译标志验证"
        ] = "PASS"


        result[
            "输出文件"
        ] = output_file.name


        result[
            "状态"
        ] = "PASS"


        result[
            "备注"
        ] = (

            f"已成功开启 "
            f"{changed_cds_count} 个 CDS 的"

            "“在序列视图中翻译此特征”；"

            f"共修改 "
            f"{changed_segment_count} 个 segment。"

            "DNA 序列未改变。"
        )


        return result


    # ========================================================
    # Error
    # ========================================================

    except Exception as e:

        # ----------------------------------------------------
        # 尽量保证输出文件夹里仍然有对应文件
        #
        # 但明确标记它没有被成功修复
        # ----------------------------------------------------

        try:

            if not output_file.exists():

                shutil.copy2(
                    dna_file,
                    output_file
                )

                copied_text = (
                    "；处理失败，原文件已原样复制到输出目录"
                )

            else:

                copied_text = ""

        except Exception:

            copied_text = ""


        result[
            "状态"
        ] = "FAIL"


        result[
            "备注"
        ] = (

            f"{type(e).__name__}: {e}"

            + copied_text
        )


        result[
            "输出文件"
        ] = (
            output_file.name
            if output_file.exists()
            else ""
        )


        return result


# ============================================================
# Excel
# ============================================================

HEADER_FILL = PatternFill(
    fill_type="solid",
    fgColor="D9EAF7",
)


PASS_FILL = PatternFill(
    fill_type="solid",
    fgColor="C6EFCE",
)


ALREADY_FILL = PatternFill(
    fill_type="solid",
    fgColor="DDEBF7",
)


NO_CDS_FILL = PatternFill(
    fill_type="solid",
    fgColor="E7E6E6",
)


FAIL_FILL = PatternFill(
    fill_type="solid",
    fgColor="FFC7CE",
)


FAIL_FONT = Font(
    color="9C0006",
    bold=True,
)


# ============================================================
# 自动列宽
# ============================================================

def auto_width(ws):

    for column_cells in ws.columns:

        column_letter = (
            get_column_letter(
                column_cells[0].column
            )
        )


        max_length = 0


        for cell in column_cells:

            value = (
                ""
                if cell.value is None
                else str(cell.value)
            )


            max_length = max(
                max_length,
                len(value)
            )


        ws.column_dimensions[
            column_letter
        ].width = min(

            max(
                max_length + 3,
                12
            ),

            60
        )


# ============================================================
# 创建报告
# ============================================================

def create_excel_report(
    results
):

    wb = Workbook()

    ws = wb.active

    ws.title = (
        "CDS translation"
    )


    headers = [

        "文件名",

        "序列长度_bp",

        "CDS数量",

        "CDS名称",

        "原已开启翻译的CDS数",

        "本次开启翻译的CDS数",

        "修改Segment数",

        "序列一致性验证",

        "翻译标志验证",

        "输出文件",

        "状态",

        "备注",
    ]


    ws.append(
        headers
    )


    # ========================================================
    # Header
    # ========================================================

    for cell in ws[1]:

        cell.font = Font(
            bold=True
        )

        cell.fill = (
            HEADER_FILL
        )

        cell.alignment = Alignment(
            horizontal="center",
            vertical="center",
        )


    # ========================================================
    # Rows
    # ========================================================

    for result in results:

        ws.append(

            [
                result.get(
                    header,
                    ""
                )

                for header
                in headers
            ]
        )


    # ========================================================
    # Status color
    # ========================================================

    status_col = (
        headers.index(
            "状态"
        )
        + 1
    )


    for row_number in range(
        2,
        ws.max_row + 1
    ):

        status_cell = ws.cell(
            row=row_number,
            column=status_col,
        )


        status = (
            status_cell.value
        )


        if status == "PASS":

            status_cell.fill = (
                PASS_FILL
            )


        elif status == "ALREADY_ON":

            status_cell.fill = (
                ALREADY_FILL
            )


        elif status == "NO_CDS":

            for cell in ws[
                row_number
            ]:

                cell.fill = (
                    NO_CDS_FILL
                )


        elif status == "FAIL":

            for cell in ws[
                row_number
            ]:

                cell.fill = (
                    FAIL_FILL
                )

                cell.font = (
                    FAIL_FONT
                )


    ws.freeze_panes = "A2"

    ws.auto_filter.ref = (
        ws.dimensions
    )


    auto_width(
        ws
    )


    wb.save(
        REPORT_FILE
    )


# ============================================================
# Main
# ============================================================

def main():

    print()

    print("=" * 80)

    print(
        "SnapGene CDS Translation 批量修复工具"
    )

    print("=" * 80)

    print()

    print(
        "功能："
    )

    print(
        "批量勾选 CDS 的"
        "“在序列视图中翻译此特征”"
    )

    print()

    print(
        f"输入：{INPUT_DIR}"
    )

    print(
        f"输出：{OUTPUT_DIR}"
    )

    print()


    # ========================================================
    # Input
    # ========================================================

    if not INPUT_DIR.exists():

        print(
            "错误：输入文件夹不存在"
        )

        print()

        print(
            INPUT_DIR
        )

        input(
            "\n按 Enter 键退出..."
        )

        return


    # ========================================================
    # Output
    # ========================================================

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )


    # ========================================================
    # DNA files
    # ========================================================

    dna_files = sorted(
        INPUT_DIR.glob(
            "*.dna"
        )
    )


    if not dna_files:

        print(
            "没有找到 .dna 文件"
        )

        input(
            "\n按 Enter 键退出..."
        )

        return


    print(
        f"找到 {len(dna_files)} 个 .dna 文件"
    )

    print()


    # ========================================================
    # Process
    # ========================================================

    results = []


    pass_count = 0

    already_count = 0

    no_cds_count = 0

    fail_count = 0


    for index, dna_file in enumerate(
        dna_files,
        start=1,
    ):

        print(
            "-" * 80
        )


        print(
            f"[{index}/{len(dna_files)}] "
            f"{dna_file.name}"
        )


        result = process_file(
            dna_file
        )


        results.append(
            result
        )


        print(
            f"CDS数量："
            f"{result['CDS数量']}"
        )


        print(
            f"CDS："
            f"{result['CDS名称']}"
        )


        print(
            f"状态："
            f"{result['状态']}"
        )


        print(
            f"备注："
            f"{result['备注']}"
        )

        print()


        if (
            result["状态"]
            == "PASS"
        ):

            pass_count += 1


        elif (
            result["状态"]
            == "ALREADY_ON"
        ):

            already_count += 1


        elif (
            result["状态"]
            == "NO_CDS"
        ):

            no_cds_count += 1


        else:

            fail_count += 1


    # ========================================================
    # Excel
    # ========================================================

    try:

        create_excel_report(
            results
        )

    except PermissionError:

        print()

        print(
            "无法保存 Excel。"
        )

        print(
            "请先关闭："
        )

        print(
            REPORT_FILE
        )

        input(
            "\n按 Enter 键退出..."
        )

        return


    # ========================================================
    # Summary
    # ========================================================

    print("=" * 80)

    print(
        "全部完成"
    )

    print("=" * 80)

    print()

    print(
        f"总文件："
        f"{len(dna_files)}"
    )

    print(
        f"成功开启："
        f"{pass_count}"
    )

    print(
        f"原本已开启："
        f"{already_count}"
    )

    print(
        f"没有CDS："
        f"{no_cds_count}"
    )

    print(
        f"失败："
        f"{fail_count}"
    )

    print()

    print(
        "修复后的 .dna："
    )

    print(
        OUTPUT_DIR
    )

    print()

    print(
        "报告："
    )

    print(
        REPORT_FILE
    )

    print()

    input(
        "按 Enter 键退出..."
    )


# ============================================================
# Run
# ============================================================

if __name__ == "__main__":

    main()