# ============================================================
# SnapGene CDS 批量重命名工具 / Batch CDS Rename Utility
#
# 用途 / Purpose:
# 将每个 .dna 文件中“唯一一个 CDS feature”的名称修改为文件名（去掉 .dna）。
# Rename the single CDS feature in each .dna file to the file stem.
#
# 安全规则 / Safety rules:
# 1. 恰好 1 个 CDS 才修改 / modify only when exactly one CDS exists.
# 2. 0 个或多个 CDS 均跳过 / skip zero or multiple CDS features.
# 3. 不覆盖原文件 / source files are not overwritten.
# 4. 写出后重新读取并验证序列与 CDS 名称。
#    Re-open outputs and verify sequence integrity and the CDS name.
#
# 默认路径 / Default folders:
#   input : extra_tools/DNA_input
#   output: extra_tools/renamed_DNA
#
# 依赖 / Dependency:
#   pip install -U sgffp
# ============================================================

from pathlib import Path
import csv
import sys

try:
    from sgffp import SgffReader, SgffWriter
except ImportError:
    print("=" * 70)
    print("错误：没有安装 sgffp")
    print()
    print("请先激活 dna_tools 环境，然后运行：")
    print()
    print("pip install -U sgffp")
    print("=" * 70)
    input("\n按 Enter 键退出...")
    sys.exit(1)


# ============================================================
# 路径
# ============================================================

# 当前脚本所在目录
BASE_DIR = Path(__file__).resolve().parent

# 把需要处理的 .dna 放这里
INPUT_DIR = BASE_DIR / "DNA_input"

# 修改后的 .dna 输出到这里
OUTPUT_DIR = BASE_DIR / "renamed_DNA"

# 操作报告
REPORT_FILE = OUTPUT_DIR / "rename_report.csv"


# ============================================================
# 辅助函数
# ============================================================

def get_cds_features(sgff):
    """
    获取所有 type 为 CDS 的 feature。
    忽略大小写，例如 CDS / cds 都算。
    """

    if not sgff.has_features:
        return []

    cds_features = []

    for feature in sgff.features:

        feature_type = str(feature.type).strip()

        if feature_type.lower() == "cds":
            cds_features.append(feature)

    return cds_features


# ============================================================
# 主程序
# ============================================================

def main():

    print()
    print("=" * 70)
    print("SnapGene CDS 批量重命名工具")
    print("=" * 70)

    print()
    print(f"输入目录：{INPUT_DIR}")
    print(f"输出目录：{OUTPUT_DIR}")
    print()

    # 自动创建目录
    INPUT_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 查找 DNA 文件
    dna_files = sorted(INPUT_DIR.glob("*.dna"))

    if not dna_files:

        print("没有找到 .dna 文件。")
        print()
        print("请把需要处理的 .dna 文件放进：")
        print(INPUT_DIR)
        print()
        input("按 Enter 键退出...")
        return

    print(f"找到 {len(dna_files)} 个 .dna 文件。")
    print()

    results = []

    success_count = 0
    skipped_count = 0
    failed_count = 0

    # ========================================================
    # 逐文件处理
    # ========================================================

    for dna_file in dna_files:

        print("-" * 70)
        print(f"文件：{dna_file.name}")

        # 文件名去掉 .dna
        new_cds_name = dna_file.stem

        try:

            # =================================================
            # 读取 DNA
            # =================================================

            sgff = SgffReader.from_file(dna_file)

            # 原始序列保存下来，用于后面核对
            original_sequence = sgff.sequence.value

            # 找 CDS
            cds_features = get_cds_features(sgff)

            cds_count = len(cds_features)

            print(f"CDS 数量：{cds_count}")

            # =================================================
            # 没有 CDS
            # =================================================

            if cds_count == 0:

                print("跳过：没有 CDS feature")

                results.append({
                    "原文件": dna_file.name,
                    "CDS数量": 0,
                    "原CDS名称": "",
                    "新CDS名称": "",
                    "输出文件": "",
                    "状态": "SKIP",
                    "备注": "没有 CDS feature",
                })

                skipped_count += 1
                continue

            # =================================================
            # 多个 CDS
            # =================================================

            if cds_count > 1:

                cds_names = [
                    str(feature.name)
                    for feature in cds_features
                ]

                print("跳过：存在多个 CDS")
                print("CDS 名称：")

                for name in cds_names:
                    print(f"  - {name}")

                results.append({
                    "原文件": dna_file.name,
                    "CDS数量": cds_count,
                    "原CDS名称": " | ".join(cds_names),
                    "新CDS名称": "",
                    "输出文件": "",
                    "状态": "SKIP",
                    "备注": "存在多个 CDS，未自动修改",
                })

                skipped_count += 1
                continue

            # =================================================
            # 恰好一个 CDS
            # =================================================

            cds = cds_features[0]

            old_name = str(cds.name)

            print(f"原 CDS 名称：{old_name}")
            print(f"新 CDS 名称：{new_cds_name}")

            # =================================================
            # 修改名称
            # =================================================

            cds.name = new_cds_name

            # 输出文件保持原文件名
            output_file = OUTPUT_DIR / dna_file.name

            # 写入新的 SnapGene 文件
            SgffWriter.to_file(
                sgff,
                output_file,
            )

            # =================================================
            # 写完以后重新读取验证
            # =================================================

            verify_sgff = SgffReader.from_file(output_file)

            verify_sequence = verify_sgff.sequence.value

            verify_cds = get_cds_features(verify_sgff)

            # =================================================
            # 验证 1：DNA sequence 是否变化
            # =================================================

            if original_sequence != verify_sequence:

                print("× ERROR：DNA 序列发生变化！")

                results.append({
                    "原文件": dna_file.name,
                    "CDS数量": 1,
                    "原CDS名称": old_name,
                    "新CDS名称": new_cds_name,
                    "输出文件": output_file.name,
                    "状态": "FAIL",
                    "备注": "严重错误：修改后 DNA 序列与原序列不一致",
                })

                failed_count += 1
                continue

            # =================================================
            # 验证 2：是否仍然只有一个 CDS
            # =================================================

            if len(verify_cds) != 1:

                print("× ERROR：修改后 CDS 数量异常")

                results.append({
                    "原文件": dna_file.name,
                    "CDS数量": 1,
                    "原CDS名称": old_name,
                    "新CDS名称": new_cds_name,
                    "输出文件": output_file.name,
                    "状态": "FAIL",
                    "备注": "修改后 CDS 数量异常",
                })

                failed_count += 1
                continue

            # =================================================
            # 验证 3：名称是否真的改成功
            # =================================================

            verified_name = str(verify_cds[0].name)

            if verified_name != new_cds_name:

                print("× ERROR：CDS 名称验证失败")
                print(f"重新读取后的名称：{verified_name}")

                results.append({
                    "原文件": dna_file.name,
                    "CDS数量": 1,
                    "原CDS名称": old_name,
                    "新CDS名称": new_cds_name,
                    "输出文件": output_file.name,
                    "状态": "FAIL",
                    "备注": (
                        f"重新读取后的 CDS 名称为："
                        f"{verified_name}"
                    ),
                })

                failed_count += 1
                continue

            # =================================================
            # 全部验证通过
            # =================================================

            print("✓ CDS 重命名成功")
            print("✓ DNA 序列完全未改变")
            print(f"✓ 验证名称：{verified_name}")

            results.append({
                "原文件": dna_file.name,
                "CDS数量": 1,
                "原CDS名称": old_name,
                "新CDS名称": new_cds_name,
                "输出文件": output_file.name,
                "状态": "PASS",
                "备注": "CDS名称修改成功，DNA序列一致",
            })

            success_count += 1

        except Exception as e:

            print(f"× 处理失败：{e}")

            results.append({
                "原文件": dna_file.name,
                "CDS数量": "",
                "原CDS名称": "",
                "新CDS名称": "",
                "输出文件": "",
                "状态": "FAIL",
                "备注": str(e),
            })

            failed_count += 1

    # ========================================================
    # 写报告
    # ========================================================

    with open(
        REPORT_FILE,
        "w",
        newline="",
        encoding="utf-8-sig",
    ) as csvfile:

        fieldnames = [
            "原文件",
            "CDS数量",
            "原CDS名称",
            "新CDS名称",
            "输出文件",
            "状态",
            "备注",
        ]

        writer = csv.DictWriter(
            csvfile,
            fieldnames=fieldnames,
        )

        writer.writeheader()
        writer.writerows(results)

    # ========================================================
    # 最终统计
    # ========================================================

    print()
    print("=" * 70)
    print("处理完成")
    print("=" * 70)

    print()
    print(f"DNA 文件数：{len(dna_files)}")
    print(f"成功修改：{success_count}")
    print(f"跳过：{skipped_count}")
    print(f"失败：{failed_count}")

    print()
    print("修改后的 DNA 文件：")
    print(OUTPUT_DIR)

    print()
    print("操作报告：")
    print(REPORT_FILE)

    print()
    print("=" * 70)

    input("\n按 Enter 键退出...")


# ============================================================
# 程序入口
# ============================================================

if __name__ == "__main__":
    main()