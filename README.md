# SnapGene Batch Tools

一组面向分子生物学日常工作的 **SnapGene `.dna` 批量处理 Python 小工具**。  
A collection of small Python utilities for batch-processing SnapGene `.dna` files in routine molecular biology workflows.

> **非官方项目 / Unofficial project**  
> 本项目与 SnapGene / Dotmatics 无隶属或官方合作关系。  
> This project is not affiliated with or endorsed by SnapGene or Dotmatics.

## 功能 / Features

核心脚本彼此独立，可以按 `01 → 05` 顺序使用，也可以只使用其中某一个。  
The core scripts are standalone tools. They can be used as a workflow (`01 → 05`) or independently.

| Script | 中文说明 | English |
|---|---|---|
| `01_fasta_to_dna.py` | FASTA 批量转换为原生 SnapGene `.dna`，写出后回读核对序列 | Batch FASTA → native SnapGene `.dna` with read-back verification |
| `02_check_fix_atg_stop.py` | 检查完整 CDS；缺 ATG 时补小写 `atg`，缺合法 stop 时补小写 `taa` | Check complete CDS; prepend lowercase `atg` or append lowercase `taa` when needed |
| `03_add_full_length_cds.py` | 添加全长 CDS feature，默认开启 Translation，并回读 QC | Add full-length CDS, enable Translation, and verify output |
| `04_design_primers.py` | 按固定规则设计完整 CDS 两端 F/R Primer 并写入 `.dna` | Design terminal F/R primers for complete CDS sequences |
| `05_extract_primers.py` | 从 `.dna` 批量导出 Primer、长度及 SnapGene 中保存的 Tm 到 Excel | Export primers, lengths, and stored SnapGene Tm values to Excel |

### Extra tools / 额外工具

| Script | 用途 / Purpose |
|---|---|
| `batch_insert_dna.py` | 将多个不同插入片段分别替换到同一模板载体的指定区域，批量生成多个独立构建体；支持 feature / coordinate 定位以及 simple / legacy / custom 输出命名 |
| `rename_cds_by_filename.py` | 将文件中唯一 CDS 的名称批量改为 `.dna` 文件名 |
| `enable_cds_translation.py` | 修复旧 `.dna`：批量开启 CDS 的 “Translate this feature in Sequence view” |

## 适用环境 / Requirements

- Python 3.10+
- `sgffp 0.22.1`
- `openpyxl`
- `biopython`
- `primer3-py 2.3.0`（仅 `04_design_primers.py` 需要 / required only for script 04）

安装 / Install:

```bash
pip install -r requirements.txt
```

本项目主要在 Windows + Conda 环境中实测；路径处理使用 `pathlib`，脚本本身也兼容其他常见桌面系统。  
The project has primarily been tested on Windows with Conda; path handling uses `pathlib` for portability.

## 快速开始 / Quick start

进入脚本所在目录后，用 **Python** 运行，而不是直接双击 `.py` 文件：  
Run the scripts through Python instead of opening the `.py` file directly:

```bash
python 01_fasta_to_dna.py
python 02_check_fix_atg_stop.py
python 03_add_full_length_cds.py
python 04_design_primers.py
python 05_extract_primers.py
```

直接运行时，程序会询问输入/输出文件夹；也可以通过命令行参数指定路径。  
Interactive mode asks for input/output folders; command-line paths are also supported.

例如 / Example:

```bash
python 01_fasta_to_dna.py --input "D:\\FASTA" --output "D:\\DNA"
```

## 推荐流程 / Suggested workflow

```text
FASTA
  ↓
01 FASTA → .dna
  ↓
02 ATG / Stop check & safe fix
  ↓
03 Full-length CDS + Translation ON
  ↓
04 Terminal F/R primer design
  ↓
SnapGene manual review
  ↓
05 Primer export → Excel
```

这不是强制 pipeline。每个脚本都可以独立运行。  
This is not a mandatory pipeline; every script can be used independently.

## 02 — ATG / Stop 修正规则

对于完整 CDS：

- 如果序列不是 `ATG` 开头，记录实际开头 3 bp，并在 5' 端添加小写 `atg`。
- 如果末端不是 `TAA / TAG / TGA`，记录实际结尾 3 bp，并在 3' 端添加小写 `taa`。
- 如果原始序列长度不是 3 的倍数，标记为 `CHECK`，不自动修改。
- 如果需要插入碱基，但 `.dna` 已经含 Feature 或 Primer，则标记为 `SKIP`，避免静默造成坐标偏移。
- 原输入文件不会被覆盖。

For complete CDS sequences:

- non-ATG start → record the actual first 3 bp and prepend lowercase `atg`;
- invalid terminal codon → record the actual last 3 bp and append lowercase `taa`;
- original length not divisible by 3 → `CHECK`, no automatic edit;
- existing Features/Primers + required sequence insertion → `SKIP` to avoid silent coordinate shifts;
- source files are never overwritten.

## 04 — Primer 设计规则与 Tm / Primer design and Tm

`04_design_primers.py` **不是通用 Primer3 替代品**。它只用于“整个 `.dna` 序列就是待扩增完整 CDS”的情况。  
It is **not a general Primer3 replacement**; the whole `.dna` sequence must represent the complete CDS to amplify.

### F primer

- 从第 1 bp 开始，包含起始密码子
- Top / `+` strand
- 名称：`<file_stem>_F`

### R primer

- 覆盖末端真实终止密码子
- Bottom / `-` strand
- 以标准 5'→3' 反向互补序列输出
- 名称：`<file_stem>_R`

### Candidate rules

- Length: **19–35 bp**
- Target calculated Tm: **60 °C**
- Ideal calculated Tm: **59–61 °C**
- F/R `ΔTm ≤ 2 °C`
- 3' G/C: preferred, not mandatory
- GC% 40–60%: preferred, not mandatory
- Hairpin / homodimer / heterodimer: lower-priority ranking criteria

### Tm calculation

报告中的 Tm 是 **Calculated Tm**，不是 SnapGene Desktop 原生 Tm。最终实验使用前建议在 SnapGene 中人工复核。  
Reported Tm is a **calculated value**, not the native SnapGene Desktop Tm. Manual verification in SnapGene is recommended before experimental use.

Biopython `MeltingTemp.Tm_NN` parameters:

```text
nn_table = DNA_NN4 (SantaLucia & Hicks 2004)
dnac1 = 250 nM
dnac2 = 0 nM
Na+ = 50 mM
K+ = 0
Tris = 0
Mg2+ = 0 mM
dNTP = 0 mM
saltcorr = 5
```

Secondary structures are estimated with `primer3-py`.

## 05 — Excel 输出 / Primer export

`05_extract_primers.py` 不重新计算 Tm，只读取 `.dna` 中已经保存且可读取的 `melting_temperature`。  
Script 05 does not recalculate Tm; it only exports readable `melting_temperature` values already stored in the `.dna` file.

输出 `snapgene_primers.xlsx`，包含两个 Sheet：

### `Primer summary`

用于快速核对和引物合成下单：

```text
DNA文件 | Primer名称 | 序列 | 长度 | SnapGene Tm (℃)
```

### `Primer details`

包含 binding-site 数量、链方向、结合范围、Annealed bases、全部 binding sites、状态和备注等详细信息。

Primer sequence 和 Annealed bases **严格保留 SnapGene 中的原始大小写**。

## batch_insert_dna.py

这是一个更通用的 SnapGene 载体批量构建工具：

- 一个 vector `.dna` + 多个 insert `.dna`
- 插入区域可按 placeholder Feature 或坐标定位
- 插入片段不要求一定是 gene/CDS
- insert 中的 Feature 和 Primer 可随片段复制到新载体
- 支持三种输出命名模式：`simple / legacy / custom`
- 每个构建重新读取原始 vector，不修改源文件
- 输出后回读验证载体长度和插入序列

Primer 的旧 binding-site 坐标在序列替换后可能失效，因此输出构建体仍建议在 SnapGene 中人工核对 Primer matching / binding position。

## 状态 / Status

不同脚本会使用以下状态中的一部分：

- `PASS` / `OK`：自动检查通过
- `CHECK`：存在需要人工判断的情况，脚本不擅自修改
- `SKIP`：基于安全规则跳过自动操作
- `WARNING`：已生成候选/结果，但建议人工检查
- `ERROR` / `FAIL`：文件无法正常处理或回读验证失败

## 数据安全 / Data safety

- 脚本默认不覆盖原始输入文件。
- 不要把真实未公开序列、内部质粒、测序文件或实验数据提交到公开 GitHub 仓库。
- `.gitignore` 已默认忽略常见 FASTA / `.dna` / `.ab1` / Excel / CSV 数据文件。

## Tested version / 测试状态

核心 `01–05` 与 `batch_insert_dna.py` 已使用真实文件进行运行测试。  
Core scripts `01–05` and `batch_insert_dna.py` have been tested with real files.

主要 API 目标：`sgffp 0.22.1`。  
Primary API target: `sgffp 0.22.1`.

## 致谢 / Acknowledgements

本项目的需求定义、实验规则、真实文件测试和最终验证由项目作者完成；部分代码重构、调试和文档整理在 **ChatGPT (OpenAI)** 的辅助下完成。

Project requirements, experimental rules, real-file testing, and final validation were performed by the project author. **ChatGPT (OpenAI)** assisted with parts of code refactoring, debugging, and documentation.

本项目与 OpenAI 无隶属关系，也不代表 OpenAI 对本项目的认可或背书。
This project is not affiliated with or endorsed by OpenAI.

## License

Project code is released under the MIT License. Third-party dependencies remain under their own licenses; see `THIRD_PARTY_NOTICES.md`.
#   s n a p g e n e - b a t c h - t o o l s 
 
 
