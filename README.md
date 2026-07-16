# MT-peptide: Multi-Target Peptide Screening from PDB

从 RCSB PDB 数据库中筛选能够与多个不同蛋白质靶点结合的肽（peptide），提取其结构数据、结合界面信息及结合亲和力，用于多肽药物设计。

## Pipeline

```
RCSB PDB REST API
       │
  ┌────▼─────┐
  │ ① api    │  搜索肽-蛋白复合物 → 下载 mmCIF
  └────┬─────┘
       │
  ┌────▼─────┐
  │ ② parser │  提取肽链/蛋白链 → 识别结合界面（≤5Å）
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
  │ ⑤ affinity │  提取 Kd/Ki/IC50（PDB + PDBbind + Binding MOAD）
  └────┬───────┘
       │
  ┌────▼───────┐
  │ ⑥ reporter │  汇总输出 + 可视化
  └────────────┘
```

## Quick Start

### Requirements

- Python 3.10+
- [MMseqs2](https://github.com/soedinglab/MMseqs2) (system install)

### Install

```bash
git clone https://github.com/YOUR_USERNAME/mt-peptide.git
cd mt-peptide
python -m venv venv
source venv/bin/activate  # Linux/Mac
# venv\Scripts\activate   # Windows
pip install -r requirements.txt

# Install MMseqs2
conda install -c bioconda mmseqs2
# or: sudo apt install mmseqs2
```

### Run

```bash
python main.py --config config.yaml
```

### Output

| 文件 | 内容 |
|------|------|
| `output/multi_target_peptides.json` | 完整结构化数据 |
| `output/multi_target_peptides.csv` | 扁平化表格 |
| `output/peptide_sequences.fasta` | 多靶点肽序列 |
| `output/peptide_target_network.csv` | 网络边表（Cytoscape） |
| `output/structures/` | 多靶点肽复合物 mmCIF 文件 |
| `output/figures/` | 可视化图表 |
| `output/summary_report.md` | 汇总报告 |

## Configuration

编辑 `config.yaml` 调整参数：

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `api.peptide_max_length` | 29 | 肽最大长度 (aa) |
| `api.resolution_max` | 3.0 | 最高分辨率 (Å) |
| `parser.contact_distance` | 5.0 | 结合界面距离阈值 (Å) |
| `cluster.seq_identity` | 0.30 | 蛋白序列聚类相似度 |
| `analyzer.strict_mode` | true | 严谨模式（跨 PDB 验证） |

## Run Tests

```bash
pytest tests/ -v
```

## License

MIT
