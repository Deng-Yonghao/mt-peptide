# Multi-Target Peptide Screening from PDB Data — Design Spec

## Overview

从 RCSB PDB 数据库中筛选能够与多个不同蛋白质靶点结合的肽（peptide），提取其结构数据、结合界面信息及结合亲和力，用于多肽药物设计。

## Key Design Decisions

| 维度 | 决定 |
|------|------|
| 肽/蛋白区分 | PDB chain entity type + 序列长度：< 30 aa = 肽，≥ 30 aa = 蛋白 |
| 靶点定义 | 蛋白质序列 MMseqs2 聚类（seq identity ≥ 30%，双向覆盖 ≥ 80%），不同 cluster = 不同靶点 |
| 多靶点判定 | 严谨模式：肽的靶点 cluster 必须至少来自 2 个不同 PDB 条目 |
| 下游用途 | 多肽药物设计（需结合亲和力 + 结合位点信息） |
| 数据来源 | RCSB PDB REST API（在线查询 + 下载 mmCIF）+ PDBbind/Binding MOAD 补充亲和力 |
| 编程语言 | Python（模块化包结构） |

---

## Architecture

```
mt-peptide/
├── src/
│   ├── api.py           # RCSB PDB API 查询与下载
│   ├── parser.py        # mmCIF 解析，肽/蛋白链提取，结合界面识别
│   ├── cluster.py       # MMseqs2 蛋白序列聚类
│   ├── analyzer.py      # 多靶点肽识别
│   ├── affinity.py      # 结合亲和力提取（PDB + PDBbind/Binding MOAD）
│   ├── reporter.py      # 结果汇总、导出、可视化
│   └── visualize.py     # 图表生成
├── config.yaml          # 全局参数配置
├── main.py              # 主入口，编排完整流水线
├── requirements.txt     # Python 依赖
├── data/                # 中间数据（缓存搜索结果、解析结果等）
├── output/              # 最终输出
│   ├── structures/      # 多靶点肽复合物 mmCIF 文件
│   ├── figures/         # 可视化图表
│   └── ...
└── notebooks/           # 探索性 Jupyter notebooks
```

### Pipeline

```
RCSB PDB REST API
       │
  ┌────▼─────┐
  │ ① api    │  搜索肽-蛋白复合物 → 下载 mmCIF
  └────┬─────┘
       │
  ┌────▼─────┐
  │ ② parser │  提取肽链/蛋白链 → 识别结合界面（≤5Å 残基对）
  └────┬─────┘
       │
  ┌────▼──────┐
  │ ③ cluster │  MMseqs2 聚类蛋白序列 → cluster_id 映射
  └────┬──────┘
       │
  ┌────▼──────┐
  │ ④ analyzer│  每肽 → 收集靶点 cluster → 筛选 ≥2 cluster（严谨模式：跨 PDB）
  └────┬──────┘
       │
  ┌────▼───────┐
  │ ⑤ affinity │  提取 Kd/Ki/IC50（PDB remark + PDBbind/Binding MOAD）
  └────┬───────┘
       │
  ┌────▼───────┐
  │ ⑥ reporter │  汇总输出 + 可视化
  └────────────┘
```

每步产出中间文件（JSON/CSV），支持断点重跑。

---

## Module Details

### ① api — Search & Download

**RCSB Search API (GraphQL):**
- 查询条件：
  - 复合物含至少一条链长度 < 30 aa（肽）
  - 复合物含至少一条链长度 ≥ 30 aa（蛋白）
  - 分辨率 ≤ 3.0 Å（可配置）
  - 实验方法：X-ray, Cryo-EM（可配置）
- 返回：PDB ID、标题、分辨率、方法、各链 entity_id/序列/长度
- 分页获取全量结果

**RCSB Data API:**
- 批量下载 mmCIF 文件
- 支持断点续传

**Config:**
```yaml
api:
  peptide_max_length: 29
  protein_min_length: 30
  resolution_max: 3.0
  methods: ["X-RAY", "ELECTRON_MICROSCOPY"]
  batch_size: 100
```

### ② parser — Structure Parsing & Interface Detection

**输入：** mmCIF 文件目录

**链分类：**
- 读取 `entity_poly`，根据长度将 chain 标记为 peptide（<30aa）或 protein（≥30aa）
- 仅保留同时含两类链的 PDB 条目

**结合界面识别：**
- 肽链-蛋白链 pair 的重原子距离计算
- 阈值：≤ 5.0 Å（可配置）
- 输出接触残基列表、接触数量
- NMR 多模型结构取第一个 model

**输出（per PDB JSON）：**
```json
{
  "pdb_id": "1ABC",
  "resolution": 2.1,
  "method": "X-RAY",
  "peptide_chains": [{"entity_id": 1, "chain_id": "C", "seq": "ACDEFGH...", "length": 12}],
  "protein_chains": [{"entity_id": 2, "chain_id": "A", "seq": "MKT...", "length": 310}],
  "interfaces": [{
    "pep_chain": "C",
    "prot_chain": "A",
    "pep_residues": ["C/3/GLN", "C/7/PHE"],
    "prot_residues": ["A/45/TYR", "A/102/ASP"],
    "contact_count": 28
  }]
}
```

**Config:**
```yaml
parser:
  contact_distance: 5.0
  nmr_model: "first"
```

### ③ cluster — Protein Target Clustering

**流程：**
1. 收集所有蛋白链唯一序列 → 去重（完全相同序列仅保留一条代表）
2. 调用 MMseqs2 `easy-cluster` 对蛋白序列聚类
3. 每个 cluster 分配一个 cluster_id
4. 生成映射表：`{protein_entity_id: cluster_id}`

**Config:**
```yaml
cluster:
  tool: "mmseqs2"
  seq_identity: 0.30
  coverage: 0.80
  cov_mode: 1           # 双向覆盖
```

**依赖：** 系统需安装 MMseqs2（`conda install -c bioconda mmseqs2` 或从源码编译）

### ④ analyzer — Multi-Target Peptide Identification

**流程：**
1. 加载 parser 结果 + cluster 映射
2. 对每条唯一肽序列，收集它结合的所有 protein chain → 映射到 cluster_id → 去重
3. 严谨模式过滤：同一 cluster 内的不同 protein chain 只有当它们来自不同 PDB 条目时才计数
4. 筛选 cluster 数 ≥ 2 的肽 → 多靶点肽

**输出：** `multi_target_peptides.json`
```json
[
  {
    "peptide_seq": "ACDEFGHIKL",
    "peptide_length": 10,
    "target_count": 3,
    "targets": [
      {"cluster_id": "cluster_001", "pdbs": ["1ABC", "2XYZ"], "representative_seq": "MKT..."},
      {"cluster_id": "cluster_005", "pdbs": ["3DEF"], "representative_seq": "QRS..."}
    ],
    "promiscuity_rank": 1
  }
]
```

**Config:**
```yaml
analyzer:
  min_targets: 2
  min_peptide_length: 5
  strict_mode: true      # 不同 PDB 条目
```

### ⑤ affinity — Binding Affinity Extraction

**一级来源 — PDB 内部：**
- 从 mmCIF 的备注字段（`pdbx_database_remark` 等）和 `struct_conn` 表提取 Kd/Ki/IC50
- 记录测量方法（SPR/ITC/FP 等）、条件（pH、温度）

**二级来源 — 补充数据库：**
- PDBbind：查询 `PDBbind_index` 映射 PDB ID → Kd/Ki
- Binding MOAD：API 查询结合亲和力
- 标注数据来源层级

**Config:**
```yaml
affinity:
  extract_from_pdb: true
  supplement_from_pdbbind: true
  supplement_from_binding_moad: true
```

### ⑥ reporter — Output & Visualization

**输出文件：**

| 文件 | 内容 |
|------|------|
| `multi_target_peptides.json` | 完整结构化数据（序列、靶点、亲和力、结合位点） |
| `multi_target_peptides.csv` | 扁平化表格（Excel 可直接打开） |
| `peptide_sequences.fasta` | 多靶点肽序列 |
| `peptide_target_network.csv` | 网络边表（source=peptide, target=cluster, 可导入 Cytoscape） |
| `structures/` | 多靶点肽-蛋白复合物的 mmCIF 文件 |
| `structures/manifest.csv` | 结构文件索引（PDB ID, 肽链, 蛋白链, cluster_id, 亲和力） |
| `figures/` | 可视化图表（PNG/SVG） |
| `summary_report.md` | 汇总统计报告 |

**可视化：**
- 肽-靶点二分网络图（bipartite graph）
- 肽长度 vs 多靶点度散点图
- 靶点 cluster 规模的条形图（被多少多靶点肽靶向）
- 亲和力分布直方图（如果数据充足）

---

## Error Handling

- **API 限流：** 指数退避重试（1s → 2s → 4s → 8s，最多 5 次）
- **mmCIF 解析失败：** 跳过并记录错误 PDB ID 到错误日志
- **无结合界面：** 肽和蛋白无足够近接触 → 标记 `no_interface=true`，不参与后续分析
- **无亲和力数据：** 保留肽记录但 `affinity: null`，报告中统计覆盖率
- **空结果：** 某步无数据时报告清晰信息，不静默

---

## Dependencies

```
biopython
pandas
numpy
requests
pyyaml
networkx          # 网络图
matplotlib
seaborn
mmseqs2           # 系统安装
```

---

## Scope

- **In scope:** PDB 中肽-蛋白复合物数据筛选、多靶点肽识别、结构下载、亲和力收集、可视化
- **Out of scope:** 肽的 de novo 设计、分子对接模拟、ADMET 预测、湿实验验证
