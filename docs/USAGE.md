# Usage / 使用说明

## Interactive mode / 交互式运行

Most core scripts can be run directly:

```bash
python 01_fasta_to_dna.py
```

The script will ask for input/output paths. Pasted Windows paths with surrounding quotes are accepted.

大多数核心脚本直接运行后会询问输入/输出路径；从 Windows 资源管理器复制出来、带引号的路径也可直接粘贴。

## Command-line mode / 命令行运行

```bash
python 01_fasta_to_dna.py --input "D:\\FASTA" --output "D:\\DNA"
python 02_check_fix_atg_stop.py --input DNA_input --output DNA_fixed
python 03_add_full_length_cds.py --input DNA_fixed --output DNA_CDS
python 04_design_primers.py --input DNA_CDS --output primer_output
python 05_extract_primers.py --input primer_output --output primer_output
```

`05_extract_primers.py --output` may point to an output folder; the default Excel file name is `snapgene_primers.xlsx`.

## Debug mode / 调试

Core scripts support `--debug` where applicable:

```bash
python 04_design_primers.py --debug
```

This prints a full traceback when a file fails, which is useful when reporting issues.
