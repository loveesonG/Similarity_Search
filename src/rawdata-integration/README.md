# 靶点药物相互作用数据集

## 一、概述

系统性整合ChemBL、BindingDB、DrugBank三个数据库的信息，通过标准化处理、智能去重与多维度置信度评分，生成统一可复现的关于靶点药物对相互作用的高质量TSV数据集。

## 二、数据来源

- ChemBL数据chembl_36_sqlite.tar.gz
  下载来源于https://www.ebi.ac.uk/chembl/
- BindingDB数据BindingDB_All_202601_tsv.zip
  下载来源于https://www.bindingdb.org/
- DrugBank数据drugbank_all_full_database.xml.gz
  下载来源于https://go.drugbank.com/

- 字段说明：
- 所有文件必须包含 target_uniprot_id（UniProt 靶点ID）和 molecular_smiles（分子SMILES）
- 活性字段支持多列（Ki/IC50/EC50），单位自动转换为 nM
- 脚本会跳过格式错误行（on_bad_lines='skip'）

## 三、环境要求

- Python 版本
Python ≥ 3.8（推荐 3.9+）

- 依赖库
通过 pip 安装所需依赖：
pip install lxml pandas tqdm

- 系统资源
内存：建议 ≥8 GB（解析过程为流式，但大型 XML 仍需一定内存）
磁盘空间：至少 2–3 GB（原始 XML + 输出 TSV）

## 四、整合流程

### 输出单数据库文件

1. 下载数据库全量文件：
以DrugBank为例，下载drugbank_all_full_database.xml.gz

2. 修改fetch_DrugBank.py脚本中的路径：
    xml_gz = "/path/to/your/drugbank_all_full_database.xml.gz"
    out_tsv = "./drugbank_uniprot_smiles.tsv"

3. 运行脚本：
    python fetch_DrugBank.py

4. 输出文件 drugbank_uniprot_smiles.tsv 将包含 (UniProt accession, SMILES) 配对及相关药物/靶点信息。

### 三个数据库整合

1、完成三个单数据库的文件输出后，得到drugbank_uniprot_smiles.tsv、bindingdb_uniprot_smiles.tsv、chembl_uniprot_smiles.tsv

2.运行fetch_RawData.py脚本

3.输出文件

## 五、置信度评分体系

### 输入数据要求

| 文件名 | 来源 | 必需字段 |
|--------|------|----------|
| `drugbank_uniprot_smiles.tsv` | DrugBank | `target_uniprot_id`, `molecular_smiles`, `drug_name`, `drug_inchikey`, `drug_status` |
| `bindingdb_uniprot_smiles.tsv` | BindingDB | `target_uniprot_id`, `molecular_smiles`, `ligand_name`, `ligand_inchikey`, `ki_nm`, `ic50_nm`, `ec50_nm` |
| `chembl_uniprot_smiles.tsv` | ChEMBL | `target_uniprot_id`, `molecular_smiles`, `standard_type`, `standard_value`, `standard_units`, `pchembl_value`, `confidence_score`, `max_phase` |

### 输出参数规范

| 字段 | 类型 | 说明 |
|------|------|------|
| `target_uniprot_id` | str | UniProt 靶点ID |
| `molecular_smiles` | str | 分子SMILES |
| `compound_name` | str | 化合物名称（优先DrugBank） |
| `inchikey` | str | InChIKey（唯一分子标识） |
| `target_name` | str | 靶点蛋白名称 |
| `source_databases` | str | 数据来源（如 `BindingDB,ChEMBL`） |
| `ki_value_nM` | float | 平均 Ki (nM) |
| `ic50_value_nM` | float | 平均 IC50 (nM) |
| `ec50_value_nM` | float | 平均 EC50 (nM) |
| `pchembl_value` | float | pChEMBL 值 |
| `confidence_score` | float | ChEMBL 置信度 (0-9) |
| `development_phase` | float | 研发阶段 (1=临床前, 4=批准) |
| `composite_score` | float | 核心：0-100 综合可信度评分 |
| `confidence_level` | str | ⭐ 至 ⭐⭐⭐⭐⭐ 可信度等级 |
| `p_activity` | float | 活性强度指标 (-log₁₀(min_active)) |
| `source_count` | int | 数据来源数量 (1-3) |
| `activity_count` | int | 有效活性类型数 (0-3) |
| `max_confidence`等 | float | 各维度原始值（用于溯源） |

### 评分公式详解

- 综合可信度得分（composite_score）是一个介于 0 到 100 的标准化分数，计算方式如下：
\text{composite\_score} = \min\left(100,\ \max\left(0,\ \sum_{i=1}^{6} w_i \cdot \text{Norm}(x_i) \times 100 \right)\right)

其中：

- `w_i`是第`i`个指标的预设权重（总和为 1.0）
- `x_i`是第`i`个原始指标值
- `text{Norm}(x_i)`是经过鲁棒归一化后的值（范围 [0, 1]）

### 权重配置说明

| 指标名称 | 符号 | 权重 (  w_i  ) | 说明 |
|--------|------|----------------|------|
| 活性强度 |   x_1   | 0.50 | 核心指标：活性越强（nM越小），得分越高 |
| 数据来源数量 |   x_2   | 0.05 | 降低权重，避免多源低活性压制高活性新靶点 |
| ChEMBL置信度 |   x_3   | 0.15 | 靶点-配体关系可靠性（0–9分） |
| 研发阶段 |   x_4   | 0.10 | 临床阶段越高越可信（1=临床前，4=批准） |
| 活性类型数量 |   x_5   | 0.10 | Ki/IC50/EC50 中有效类型的数量（0–3） |
| pChEMBL值 |   x_6   | 0.10 | 标准化活性指标（pChEMBL = -log₁₀(IC50/Ki)） |

### 鲁棒归一化函数（text{Norm}(x)）

为避免极端值干扰并提升跨数据集可比性，采用以下三步归一化：

步骤 1：数据清洗
- 将非数值（如字符串）转换为 NaN

步骤 2：95% 分位截断
- 计算有效值的 95% 分位数： text{cap} = text{quantile{0.95}(x{text{valid}})
- 截断： x_{text{clipped}} = min(x, text{cap})

步骤 3：Min-Max 归一化
- 填充 NaN 为 0（仅用于归一化计算，不影响原始数据）
- 计算：

  text{Norm}(x) =
  begin{cases}
  0 & text{if } max(x_{text{clipped}}) = min(x_{text{clipped}}) \
  dfrac{x_{text{clipped}} - min(x_{text{clipped}})}{max(x_{text{clipped}}) - min(x_{text{clipped}})} & text{otherwise}
  end{cases}

## 六、注意事项

1. 内存要求：
   - 全库处理需 ≥16GB RAM（ChEMBL 全量约占用 10-15GB）
   - 若内存不足，可先运行小样本测试（临时添加 nrows=10000）

2. 数据质量：
   - 脚本自动跳过格式错误行，但不修正逻辑错误（如活性值单位标注错误）
   - 最终结果含 N/A 表示该字段在所有来源中均缺失

3. 性能优化：
   - 使用 SSD 硬盘可提速 2-3 倍
