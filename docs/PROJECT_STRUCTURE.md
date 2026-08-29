# Project structure / 项目结构

```text
snapgene-batch-tools/
├── core/
│   ├── 01_fasta_to_dna.py
│   ├── 02_check_fix_atg_stop.py
│   ├── 03_add_full_length_cds.py
│   ├── 04_design_primers.py
│   └── 05_extract_primers.py
├── extra_tools/
│   ├── batch_insert_dna.py
│   ├── rename_cds_by_filename.py
│   └── enable_cds_translation.py
├── docs/
│   ├── USAGE.md
│   └── PROJECT_STRUCTURE.md
├── README.md
├── requirements.txt
├── THIRD_PARTY_NOTICES.md
├── CHANGELOG.md
├── LICENSE
└── .gitignore
```

`core/` contains the primary standalone tools.  
`extra_tools/` contains advanced or legacy repair utilities that are not required by the normal 01–05 workflow.

`core/` 是主要工具；`extra_tools/` 是高级或旧文件修复工具，不是正常 01–05 流程的必经步骤。
