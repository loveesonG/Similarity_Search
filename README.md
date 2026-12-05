# README - molecular-similarity

## 一、先导化合物确认（相似性搜索扩充先导化合物库部分）

### 概述

利用 **RDKit** 生成分子的 Morgan 指纹（ECFP4 类似物），并通过计算 **Tanimoto 系数** 来评估化合物库（如 REAL, MCE, Specs, Chemspace）中分子与先导化合物（Query）的结构相似性。

#### 版本说明

+ **v1.1 (当前版本)**：完成了代码的模块化重构，支持多进程并行搜索；优化了数据目录结构（区分 raw 和 processed）；提供了更直观的运行环境。

### 所需依赖

#### 环境依赖

推荐使用 `conda` 创建名为 `mol-sim` 的专属环境隔离依赖：

```bash
# 1. 创建环境
conda create -n mol-sim python=3.12

# 2. 激活环境
conda activate mol-sim

# 3. 安装核心库
pip install -r requirements.txt
```

#### 数据依赖

+ REAL 数据来源于[https://enamine.net/compound-collections/screening-collection](https://enamine.net/compound-collections/screening-collection)中的Download SD files - Screening Collections，数据规模包含4,705,635 compounds in stock
+ ChemSpace 数据来源于[https://chem-space.com/compounds?__cf_chl_rt_tk=PfrYI2ZI77H6tNnQQnjaa.no1MNeY92OromJtGHAftU-1769218158-1.0.1.1-iB_BuJe0KGqg428sw0xaLK7K8iXzK6U1fcgy4akp2Xo#screening-compounds](https://chem-space.com/compounds?__cf_chl_rt_tk=PfrYI2ZI77H6tNnQQnjaa.no1MNeY92OromJtGHAftU-1769218158-1.0.1.1-iB_BuJe0KGqg428sw0xaLK7K8iXzK6U1fcgy4akp2Xo#screening-compounds)中的Download（需要注册/登录账号），数据规模如图
  ![ ](https://cdn.nlark.com/yuque/0/2026/png/61716843/1769218345511-49b435e4-433d-488c-bbef-5dede102d07f.png)
+ MCE 数据来源于[https://www.medchemexpress.cn/screening-list/bioactive-compound-series.html](https://www.medchemexpress.cn/screening-list/bioactive-compound-series.html)（国内网站），需要填写个人信息申请，后续会有工作人员与你对接取得（并不一定开放全部权限）
+ TargetMol来源于[https://www.targetmol.cn/topscience-database/screening-compound-database](https://www.targetmol.cn/topscience-database/screening-compound-database)
+ 25年上海国际计算生物学创新大赛提供的计算生物化合物库[https://www.ibiws.com/2025/SICBC?lan=cn§ion=2](https://www.ibiws.com/2025/SICBC?lan=cn&section=2)
+ 华为云23年上海国际计算生物学创新大赛提供的比赛指定化合物库[https://competition.huaweicloud.com/information/1000042002/circumstance](https://competition.huaweicloud.com/information/1000042002/circumstance)

**下面给出表格更加清晰的说明数据集以及来源：**

| 文件夹/文件名         | 数据源                               |
| --------------------- | ------------------------------------ |
| 23_huawei_data_splits | 华为云23年上海国际计算生物学创新大赛 |
| 25_shanghai_Library   | 25年上海国际计算生物学创新大赛       |
| chemspace             | ChemSpace官网的download              |
| mce                   | MCE官网申请                          |

### 文件结构说明

| 文件/文件夹                   | 功能描述                                                                                    |
| ----------------------------- | ------------------------------------------------------------------------------------------- |
| `main.py`                   | **[核心脚本]** 支持多进程并行搜索，统一入口                                           |
| `src/`                      | **[源码包]** 核心代码包，包含配置、数据处理、搜索核心等模块                           |
| `config/search_params.yaml` | **[配置]** 默认阈值、并发参数、路径等                                                 |
| `data/database/`            | **[输入]** 清洗后的化合物数据库（格式：`SMILES ID`）                                |
| `data/input/raw/`           | **[输入]** 原始集成靶点化合物 TSV（`integrated_core_scored_*.tsv`），用于提取 Query |
| `data/input/processed/`     | **[中间产物]** 自动从 raw 中提取的各靶点先导化合物文件                                |
| `data/output/`              | **[输出]** 相似性搜索结果 TSV（Tanimoto ≥ 阈值的命中化合物）                         |
| `logs/`                     | **[日志]** `nohup` 后台运行时的标准输出重定向                                       |
| `tests/`                    | **[测试]** 单元测试与集成测试（`pytest`），测试数据位于 `tests/fixtures/`         |

### 双靶点标准运行流程

流程固定为两步（可通过 `main.py`一键完成）：

1. 从 `data/input/raw/integrated_core_scored_*.tsv`中提取目标靶点（如 `P04035`和 `Q96RI1`），自动生成：

   + `data/input/processed/query_from_integrated_P04035.tsv`
   + `data/input/processed/query_from_integrated_Q96RI1.tsv`
2. 在指定的 `--database-path`范围内并行扫描数据库，输出命中结果到 `data/output/`。

**命中结果字段：**
`query_target_uniprot_id, query_id, query_smiles, hit_id, hit_smiles, hit_target_uniprot_id, tanimoto_score, source_file, source_database`

### 常用命令示例

请确保当前处于 `mol-sim`环境中：

```bash
# 1. 仅提取并生成双靶点 Query 文件（不进行搜索）
python main.py --prepare-query --target-uniprots P04035,Q96RI1
python main.py --prepare-query --target-uniprots P04035,Q96RI1 --integrated-input data/input/raw/integrated_core_scored_20260324.tsv --query-dir data/input/processed --top-n-query 0

# 2. 完整流程（自动提取 + 多进程搜索，默认使用全部 CPU 核心，threshold=0.7）
python main.py \
  --query-files data/input/processed/query_from_integrated_P04035.tsv data/input/processed/query_from_integrated_Q96RI1.tsv \
  --database-path data/database/coconut_csv-04-2026 \
  --output data/output/similarity_hits_P04035_Q96RI1.tsv \
  --threshold 0.7

# 3. 指定 worker 数量（适合限制资源占用，例如使用 4 核）
python main.py \
  --query-files data/input/processed/query_from_integrated_P04035.tsv \
  --database-path data/database/coconut_csv-04-2026 \
  --output data/output/similarity_hits_P04035.tsv \
  --threshold 0.7 \
  --workers 4

# 4. 指定已提取的 query 文件并扫描多个数据库（例如 coconut + MCE）
python main.py \
  --query-files data/input/processed/query_from_integrated_P04035.tsv data/input/processed/query_from_integrated_Q96RI1.tsv \
  --database-path data/database/coconut_csv-04-2026 database/25_shanghai_library/library1-MCE-BioActive \
  --output data/output/similarity_hits_custom_db.tsv
```

**后台运行与监控（推荐生产环境使用）**
处理超大数据库时，建议挂载在后台运行并将日志重定向：

```bash
nohup python3 main.py \
  --query-files data/input/processed/query_from_integrated_P04035.tsv data/input/processed/query_from_integrated_Q96RI1.tsv \
  --database-path data/database/coconut_csv-04-2026 \
  --output data/output/similarity_hits.tsv \
  --workers 40 \
  --threshold 0.7 > logs/nohup.log 2>&1 &

# 实时查看运行进度日志
tail -f logs/nohup.log

# 查看系统资源及进程状态
htop
```

### 结果字段解读

命中结果输出为 TSV 文件，可直接通过 Excel 或 Pandas 读取。主要包含以下字段：

+ query_target_uniprot_id：先导化合物的所属靶点ID
+ query_id：先导化合物ID
+ query_smiles：先导化合物的SMILES结构
+ hit_id: 在已知库中找到的相似分子的ID
+ hit_smiles：在已知库中找到的相似分子的SMILES结构
+ hit_target_uniprot_id:：在已知库中找到的相似分子的所属靶点ID
+ tanimoto_score：相似度评分（范围 0-1，得分越高越相似）
+ source_file：扩充命中的源文件路径
+ source_database: 扩充的源数据库名称

### 代码测试

```bash
# 确保已安装 pytest
pip install pytest

# 仅运行单元测试（快速，< 5s）
pytest -m "not integration" -v

# 运行全部测试（含集成测试）
pytest -v

# 运行单个测试文件
pytest tests/test_utils.py -v
```

### 背景备注

+ **指纹算法**：Morgan Fingerprint (Radius=2, nBits=2048)，在化学信息学中等同于 `ECFP4`指纹。。
+ **相似性度量**：Tanimoto Coefficient（也称 Jaccard Index），公式为：$
  T(A,B) = \frac{|A \cap B|}{|A \cup B|} $。
