## 一、先导化合物确认（相似性搜索扩充先导化合物库部分）
### 概述
 利用 **RDKit** 生成分子的 Morgan 指纹（ECFP4 类似物），并通过计算 **Tanimoto 系数** 来评估化合物库（如 REAL, MCE, Specs, Chemspace）中分子与先导化合物（Query）的结构相似性。  

**版本说明**

+ version1.0：初始版本，支持先导化合物在已知化合物大库中的相似性搜索

### v4 双靶点标准流程（2026-04）

当前推荐使用 `similarity_search_v4.py`，流程固定为两段：

1. 从 `Input/integrated_core_scored_20260324_160340.tsv` 中提取 `P04035` 和 `Q96RI1`，生成：
   - `Query/query_from_integrated_P04035.tsv`
   - `Query/query_from_integrated_Q96RI1.tsv`
2. 通过 CLI 指定一个或多个 `--database-path`（可传目录或文件），在指定范围内扫描 `.csv/.tsv/.txt/.smi/.smiles`，输出筛选命中到：
   - `Output/similarity_hits_P04035_Q96RI1.tsv`

命中结果字段：
`query_target_uniprot_id, query_id, query_smiles, hit_id, hit_smiles, hit_target_uniprot_id, tanimoto_score, source_file, source_database`

示例命令：

```bash
# 仅生成双靶点 Query
python similarity_search_v4.py --prepare-query-only

# 完整流程（保留 score == 1.0，默认 threshold=0.7）
python similarity_search_v4.py \
  --database-path Database/coconut_csv-04-2026 \
  --output Output/similarity_hits_P04035_Q96RI1.tsv \
  --threshold 0.7

# 同时指定多个数据库路径（例如 coconut + MCE-BioActive）
python similarity_search_v4.py \
  --query-files Query/query_from_integrated_P04035.tsv Query/query_from_integrated_Q96RI1.tsv \
  --database-path Database/coconut_csv-04-2026 Database/25Shanghai_Library/library1-MCE-BioActive \
  --output Output/similarity_hits_custom_db.tsv
```

兼容入口（旧参数风格）：

```bash
python similarity_search_v3.py \
  --query Query/query_from_integrated_P04035.tsv \
  --db Database/coconut_csv-04-2026 Database/25Shanghai_Library/library1-MCE-BioActive \
  --output Output/legacy_v3_hits.tsv
```

### 所需依赖
#### 环境依赖
```python
# 1. 创建环境
conda create -n cheminfo python=3.9

# 2. 激活环境
conda activate cheminfo

# 3. 安装核心库
conda install -c conda-forge rdkit pandas tqdm
```

#### 数据依赖
+ REAL 数据来源于[https://enamine.net/compound-collections/screening-collection](https://enamine.net/compound-collections/screening-collection)中的Download SD files - Screening Collections，数据规模包含4,705,635 compounds in stock
+ ChemSpace 数据来源于[https://chem-space.com/compounds?__cf_chl_rt_tk=PfrYI2ZI77H6tNnQQnjaa.no1MNeY92OromJtGHAftU-1769218158-1.0.1.1-iB_BuJe0KGqg428sw0xaLK7K8iXzK6U1fcgy4akp2Xo#screening-compounds](https://chem-space.com/compounds?__cf_chl_rt_tk=PfrYI2ZI77H6tNnQQnjaa.no1MNeY92OromJtGHAftU-1769218158-1.0.1.1-iB_BuJe0KGqg428sw0xaLK7K8iXzK6U1fcgy4akp2Xo#screening-compounds)中的Download（需要注册/登录账号），数据规模如图<!-- 这是一张图片，ocr 内容为： -->
![](https://cdn.nlark.com/yuque/0/2026/png/61716843/1769218345511-49b435e4-433d-488c-bbef-5dede102d07f.png)
+ MCE 数据来源于[https://www.medchemexpress.cn/screening-list/bioactive-compound-series.html](https://www.medchemexpress.cn/screening-list/bioactive-compound-series.html)（国内网站），需要填写个人信息申请，后续会有工作人员与你对接取得（并不一定开放全部权限）
+ TargetMol来源于[https://www.targetmol.cn/topscience-database/screening-compound-database](https://www.targetmol.cn/topscience-database/screening-compound-database)
+ 25年上海国际计算生物学创新大赛提供的计算生物化合物库[https://www.ibiws.com/2025/SICBC?lan=cn&section=2](https://www.ibiws.com/2025/SICBC?lan=cn&section=2)
+ 华为云23年上海国际计算生物学创新大赛提供的比赛指定化合物库[https://competition.huaweicloud.com/information/1000042002/circumstance](https://competition.huaweicloud.com/information/1000042002/circumstance)

下面给出表格更加清晰的说明数据集以及来源：

| 文件夹/文件名 | 数据源 |
| --- | --- |
| 23huawei_data_splits | 华为云23年上海国际计算生物学创新大赛 |
| 25Shanghai_Library | 25年上海国际计算生物学创新大赛 |
| ChemSpace | ChemSpace官网的download |
| MCE | MCE官网申请 |
| REAL | REAL官网获取 |


### 文件结构说明
| 文件名 | 功能描述 |
| --- | --- |
| similarity_search_v2.py | **[核心脚本]** 执行相似性搜索。读取数据库和 Query，计算相似度并输出 CSV   |
| Trans_data文件夹下的sdf_to_smi.py  / convert_sdf2smi.py | **[数据清洗]** 将 `.sdf` 文件（如 Chemspace/REAL）转换为标准的 `.smi` 格式（后者可以忽略格式错误且带log日志）。   |
| pick_random_query.py   | **[测试工具] **从数据库中随机抽取分子作为 Query，用于验证脚本是否正常运行**  ** |
| Database下的各个子文件夹/子文件 | **[输入] **清洗后的化合物数据库作为已知外部输入（格式：`SMILES ID`）**  ** |
| Query文件夹下的各个子文件夹与子文件 | **[输入] **先导化合物 |
| Results文件夹下的各个子文件 | **[输出] **从已知化合物库中搜到的相似度大于等于阈值的先导化合物的相似化合物 |
| Test文件夹下的各个子文件 | **[测试]**方便自查 |


### 使用指南
#### 数据清洗
原始下载的数据集中的数据格式通常不一致，需要转化为统一的<u>smi</u>格式、<u>csv</u>格式、<u>tsv</u>格式。常用的原始数据格式有sdf、xlsx。修改对应的输入输出文件路径以及列名配置，运行`python sdf_to_smi.py`即可完成数据类型转换。

#### 准备/承接先导化合物
创建一个形如query.smi的文本文件，填写想要搜索的种子分子/承接由靶点对应的先导化合物，如下所示：

```plain
C1CN(CCN1C(=O)C2=CC3=C(C=C2)NC=C3)S(=O)(=O)C4=CC5=C(C=C4)NC(=O)O5 TH1760
Sc1nc2[nH]cnc2c(=O)[nH]1 6-Thiouric_Acid
```

在此，我提供了pick_random_query.py文件，它可以支持在已知库中随机挑选几个化合物作为Query供我们使用，方便我们自查核心代码脚本的错误与造样例。

#### 运行搜索
支持命令行传参（整合支持了不同数据类型的Query输入），不清楚参数类型与含义的可以`python similarity_search_v2.py --help`查看帮助，以下是**单个**文件作为已知库的用法示例：

```python
python similarity_search_v3.py \
  --query Test/query_test.smi \
  --db Test/database_test.smi \
  --output Test/results_test.tsv \
  --threshold 0.7 \
  --smiles-col "SMILES" \
  --id-col "CHEMSPACE_ID" \
  --top-n-query 0
```

要是我们有**多个**文件作为已知数据库，则可以采用以下示例用法：

```python
python similarity_search_v3.py \
  --query Query/Query_TSV/merged_Q96RI1_compounds_deduplicated.tsv \
  --db Database/23huawei_data_splits \
  --output Results/results_tsv.tsv \
  --threshold 0.7 \
  --smiles-col "SMILES" \
  --id-col "hit_id"
  --top-n-query 20
```

#### 查看结果
结果为csv文件，可由Excel打开。文件一般包含：

+ Query_ID：对应的先导化合物
+ Hit_SMILES：在已知库中找到的相似分子结构
+ Tanimoto_Score：相似度评分（正相关）
+ Source_File：来源文件

Note：对于输入的 smi 文件是同一个靶点的多个化合物，即属性为同一个靶点名，理论上目前没有出现问题，但统计时或许应该做好区分。

### 常见问题
1. `SMILES Parse Error`
+ 原因：代码读错列了（例如把 ID 当成了 SMILES），或者数据文件有表头。
+ 解决：
    -  确保 `.smi` 文件中 **第一列** 必须是 SMILES  / 不影响结果的话可以忽略
2. 运行速度慢
+ 对于百万级别的库，单线程python脚本估计要几分钟到几十分钟
+ 若要处理千万级别数据，要么考虑引入并行处理；要么就是提高算力
3. <!-- 这是一张图片，ocr 内容为： -->
![](https://cdn.nlark.com/yuque/0/2026/png/61716843/1769837462026-d09cd115-06dc-4605-87b7-4e1138309c5d.png)之类
+ 一般是由于已知数据库中有脏数据（不符合化学规范之类），Rdkit检测到了这种错误
+ 可以考虑跳过这些数据

### 背景备注
+ **指纹算法**：Morgan Fingerprint (Radius=2, nBits=2048)，相当于 ECFP4。
+ **相似性度量**：Tanimoto Coefficient (Jaccard Index)。$ 
T(A,B) = \frac{|A \cap B|}{|A \cup B|} $



