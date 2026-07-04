# Project 6: blastmini — Mini-BLAST 教学实现

## 课程项目报告

**版本:** v1.0.0 | **日期:** 2026-07-05 | **小组成员:** gwx, xbt

---

## 摘要

blastmini 是一个简化版的 BLAST (Basic Local Alignment Search Tool) 教学实现项目，旨在通过 Python 语言实现 seed-and-extend 启发式序列搜索算法的核心流程。项目基于哈希表构建 k-mer 索引，实现了双链种子搜索、X-dropoff 无间隙扩展、命中评分排序以及经验 E-value 统计显著性估计等关键功能。测试结果表明，系统在处理核酸序列比对时能够正确识别最佳匹配区域，11 项单元测试和集成测试全部通过。项目代码结构清晰、模块化程度高，适合作为生物信息学算法教学示例。

**GitHub 仓库:** [https://github.com/your-username/blastmini](https://github.com/your-username/blastmini)

**Gitee 仓库:** [https://gitee.com/your-username/blastmini](https://gitee.com/your-username/blastmini)

**关键词:** BLAST；序列比对；seed-and-extend；k-mer 索引；生物信息学教学

---

## 1. 背景

### 1.1 序列比对在生物信息学中的地位

生物序列比对是生物信息学中最基础也是最重要的任务之一。通过将未知功能的 DNA 或蛋白质序列与已知数据库进行比对，研究人员可以推断新序列的结构、功能和进化关系。随着高通量测序技术的发展，序列数据呈指数级增长，高效的序列搜索算法变得至关重要。

### 1.2 BLAST 算法概述

BLAST (Basic Local Alignment Search Tool) 由 Altschul 等人于 1990 年提出 [1]，是迄今为止应用最广泛的序列搜索工具。其核心创新在于用**启发式算法**替代传统的动态规划算法（如 Smith-Waterman [5]），在保证较高敏感性的前提下将搜索速度提升数个数量级。

BLAST 的核心思想可以概括为三个阶段：

1. **Seed (种子) 阶段**：将查询序列分解为固定长度的短片段（k-mer），在数据库索引中寻找精确匹配。这些匹配位置称为"种子"。
2. **Extend (扩展) 阶段**：从每个种子向两侧延伸，允许碱基匹配和错配（以及插入缺失），直到分数下降超过阈值。
3. **评估阶段**：对找到的 High-scoring Segment Pairs (HSPs) 进行统计显著性评估，计算 E-value。

### 1.3 教学意义

尽管 BLAST 的官方实现（NCBI BLAST+ [3]）性能极高，但其 C++ 代码庞大复杂，不适合课堂教学。blastmini 项目剥离了 BLAST 的核心算法逻辑，用 Python 实现一个精简但功能完整的版本，帮助学生理解：

- **哈希索引**在序列搜索中的应用
- **启发式搜索**与动态规划算法的权衡
- **X-drop 算法**的工作原理
- **统计显著性**的基本概念

---

## 2. 项目设计

### 2.1 总体架构

blastmini 采用模块化设计，将 BLAST 管线的各个阶段封装为独立的 Python 模块，通过 `blastmini.py` 中的 `run_blastmini()` 函数串联整个流程。

```
blastmini/
├── blastmini/
│   ├── __init__.py       # 统一导出接口
│   ├── blastmini.py      # 主管线 + 命令行入口
│   ├── models.py         # 数据模型（SequenceRecord, Hit, AlignmentConfig）
│   ├── parser.py         # FASTA 解析器（支持 .gz）
│   ├── index.py          # k-mer 哈希索引构建
│   ├── search.py         # 种子搜索与聚类
│   ├── extend.py         # X-drop 扩展 + Smith-Waterman
│   ├── score.py          # 命中评分与排序
│   ├── statistics.py     # E-value / p-value 估计
│   └── output.py         # TSV/CSV/JSON 输出
├── tests/                # 测试套件
│   ├── test_blastmini.py # 11 项 pytest 测试
│   ├── tests_query.fasta # 合成查询序列
│   └── test_db.fasta     # 合成数据库序列
├── data/database/        # 参考基因组数据
├── setup.py              # 包安装配置
└── README.md             # 项目说明文档
```

### 2.2 核心模块详细设计

#### 2.2.1 数据模型 (`models.py`)

定义了三个核心数据类：

- **`SequenceRecord`**: 表示一条生物序列，包含 ID、序列本体和描述信息。在构造时自动将序列转为大写并去除两端空白。
- **`Hit`**: 表示一次比对命中结果，记录 query/subject ID、得分、identity 百分比、比对区间等。包含参数校验（确保起始位置小于结束位置）和 TSV 格式化输出方法。
- **`AlignmentConfig`**: 集中管理所有比对参数（k-mer 长度、匹配/错配分数、X-drop 阈值、top_n 等），并在构造时进行合法性校验。

#### 2.2.2 FASTA 解析器 (`parser.py`)

采用**生成器模式**流式解析 FASTA 文件，避免将整个文件读入内存。支持 gzip 压缩文件（自动检测 `.gz` 后缀），并对空序列 ID、缺失序列数据等异常情况进行错误处理。

#### 2.2.3 k-mer 索引 (`index.py`)

索引核心数据结构为 Python 的 `defaultdict(list)`，将每个 k-mer 映射到其在数据库中出现的位置列表 `[(subject_id, position), ...]`。索引支持两种模式：

- **正链模式** (`canonical=False`): 直接存储原始 k-mer
- **正则模式** (`canonical=True`): 存储 `min(kmer, revcomp(kmer))`，将正向和反向互补视为同一个 k-mer

索引支持 JSON 序列化（`save_index`/`load_index`），可在多次运行间缓存，避免重复构建。

#### 2.2.4 种子搜索 (`search.py`)

- **`extract_kmers()`**: 使用滑动窗口提取序列中的所有 k-mer。
- **`find_seeds_both_strands()`**: 对查询序列的每个 k-mer，分别在索引中搜索正链匹配和反向互补链匹配。匹配结果记录为 `(qpos, kmer, subject_id, subject_pos, is_forward)` 五元组。
- **`cluster_seeds()`**: 对同一 subject 上的种子，按 query 和 subject 坐标排序，将坐标差距 ≤ 2 的种子合并为一个集群，每个集群只进行一次扩展，减少冗余计算和输出。

#### 2.2.5 种子扩展 (`extend.py`)

**X-drop 无间隙扩展算法:**

从种子位置开始，分别向左和向右扩展。在每一步，如果当前碱基匹配则加分 (+5)，不匹配则减分 (−4)。记录扩展过程中达到的最高分数及其位置，当当前分数比最高分数低超过 `x_dropoff` 阈值时停止扩展。

对于反向链种子，先将查询序列反向互补后再进行扩展，确保比对在正确的链上进行。

同时提供 **Smith-Waterman** 精确局部比对算法（带 gap）作为教学对比参考。

#### 2.2.6 打分与统计 (`score.py`, `statistics.py`)

- **`sort_hits()`**: 按原始分数降序排序，取 top_n。
- **`calc_identity()`**: 计算比对区域的 identity 百分比。
- **`calc_bitscore()`**: 简化版 bit score 计算。
- **经验 E-value**: 统计随机背景分数分布中 ≥ 当前分数的比例。
- **正态近似**: 拟合分数分布的正态分布参数，计算右尾概率。

### 2.3 数据流图

```
用户输入
    │
    ├── query.fasta ──────────┐
    │                         ▼
    │                ┌─────────────────┐
    │                │   parse_fasta()  │
    │                └────────┬────────┘
    │                         │ List[SequenceRecord]
    │                         ▼
    ├── db.fasta ────┐ ┌─────────────────┐
    │                ├─│build_index_fasta│──→ index (Dict[str, List])
    │                │ └─────────────────┘
    │                ▼
    │         ┌─────────────────┐
    │         │  find_seeds_    │
    │         │  both_strands() │
    │         └────────┬────────┘
    │                  │ List[Tuple] seeds
    │                  ▼
    │         ┌─────────────────┐
    │         │  cluster_seeds() │
    │         └────────┬────────┘
    │                  │ List[List[Tuple]] clusters
    │                  ▼
    │         ┌─────────────────┐
    │         │ungapped_extend()│
    │         └────────┬────────┘
    │                  │ List[Hit]
    │                  ▼
    │         ┌─────────────────┐
    │         │  sort_hits()    │
    │         └────────┬────────┘
    │                  │ top_n hits
    │                  ▼
    │         ┌─────────────────┐
    │         │ hits_to_tsv/csv │
    │         │   /json()       │
    │         └────────┬────────┘
    │                  │
    └── result.tsv ◄──┘
```

### 2.4 关键技术选择

| 设计决策 | 选择 | 理由 |
|---------|------|------|
| 索引结构 | Python dict (hash table) | 教学清晰，无需外部依赖 |
| 默认 k-mer 长度 | 11 | BLASTN 默认参数，兼顾敏感性和特异性 |
| 扩展策略 | X-dropoff (ungapped) | 简化实现，聚焦核心概念 |
| 统计显著 | 经验分布 | 避免 Karlin-Altschul 理论的数学复杂性 |
| k-mer 正则化 | 默认关闭 | 避免正反链混淆，保持索引简单 |
| 输出格式 | TSV/CSV/JSON | 通用性，便于后续分析 |

---

## 3. 测试结果

### 3.1 测试环境

- **操作系统:** Windows
- **Python 版本:** 3.14.6
- **测试框架:** pytest 9.1.1
- **测试数据:** 合成 FASTA 序列（2 条查询 × 12 bp，2 条数据库序列 × 40 bp / 39 bp）

### 3.2 测试结果总览

| 编号 | 测试用例 | 测试对象 | 状态 |
|------|---------|---------|------|
| 1 | `test_parse_fasta` | FASTA 解析 — 2 条数据库序列 | PASS |
| 2 | `test_parse_fasta_query` | FASTA 解析 — 2 条查询序列 | PASS |
| 3 | `test_build_index` | k-mer 索引构建完整性 | PASS |
| 4 | `test_reverse_complement` | 反向互补函数正确性 | PASS |
| 5 | `test_find_seeds_both_strands` | 双链种子搜索 | PASS |
| 6 | `test_ungapped_extend` | 完美匹配扩展（score=60, identity=100%） | PASS |
| 7 | `test_ungapped_extend_mismatch` | 错配时 identity < 100% | PASS |
| 8 | `test_ungapped_extend_reverse` | 反向链扩展 | PASS |
| 9 | `test_cluster_seeds` | 种子聚类（3 种子 → 2 集群） | PASS |
| 10 | `test_hits_to_tsv` | TSV 输出格式 | PASS |
| 11 | `test_integration` | 端到端管线：解析 → 索引 → 搜索 → 扩展 → 输出 | PASS |

**总结果:** 11/11 测试通过，通过率 100%

### 3.3 集成测试输出示例

```
query_id  subject_id  score  identity  aln_len  q_start  q_end  s_start  s_end
read1     chr1        60     100.00%   12       0        12     0        12
read1     chr1        60     100.00%   12       0        12     4        16
read1     chr1        60     100.00%   12       0        12     8        20
read1     chr1        60     100.00%   12       0        12     12       24
read1     chr1        60     100.00%   12       0        12     16       28
read1     chr1        60     100.00%   12       0        12     20       32
read1     chr1        60     100.00%   12       0        12     24       36
read1     chr1        60     100.00%   12       0        12     28       40
read2     chr2        60     100.00%   12       0        12     1        13
read2     chr2        60     100.00%   12       0        12     5        17
```

测试显示 blastmini 能够在包含重复单元的数据库中正确识别所有匹配位置，且输出格式与设计规范完全一致。

---

## 4. 讨论

### 4.1 与真实 BLAST 的对比

blastmini 实现了 BLAST 的核心启发式逻辑，但在多个方面做了简化：

**种子策略的简化。** 真实 BLAST 采用"两段命中"规则（two-hit rule），要求两条不重叠的 k-mer 在相似的偏移量上同时命中，才能触发扩展。这有效减少了随机匹配导致的假阳性扩展。blastmini 采用单种子触发策略，实现更简单但可能产生更多冗余扩展。

**无间隙扩展。** 真实 BLAST 在 seed 扩展阶段使用 gapped 扩展，允许插入和缺失，并使用 Needleman-Wunsch 算法进行后处理。blastmini 仅实现 ungapped 扩展，无法处理有 gap 的真实序列变异。

**统计模型。** BLAST 使用 Karlin-Altschul 理论计算精确的 E-value，而 blastmini 采用经验分布近似。前者有严格的数学基础，后者计算更简单但需要足够的随机样本才能准确。

**性能差异。** 真实 BLAST 用 C++ 实现，采用多线程、内存映射 I/O 等优化，可在数分钟内搜索数十亿碱基的数据库。blastmini 的 Python 实现在教学场景下足够，不适合大规模生产使用。

### 4.2 教学价值

blastmini 的设计侧重于**可读性**和**教学清晰度**：

- 每个算法步骤对应一个独立模块，便于逐步讲解
- 代码量适中（~25 行 / 模块），适合课堂阅读
- 核心数据结构（哈希索引、种子列表）直接可见，没有复杂的抽象层级
- 提供 Smith-Waterman 作为对比，直观展示启发式搜索与精确算法的差异

### 4.3 局限性与改进方向

1. **性能优化**：当前实现中索引构建和种子搜索均为单线程。可引入多线程或使用更高效的索引结构（如 FM-index [BWT]）。
2. **缺口扩展**：在扩展阶段引入 gap 支持，可提高对真实序列变异的敏感性。
3. **蛋白质序列支持**：增加 BLOSUM/PAM 评分矩阵和蛋白质 k-mer 编码。
4. **两段命中规则**：实现真实 BLAST 的两段命中规则，减少假阳性。
5. **批量查询优化**：对多条查询的索引读取和 seed 搜索进行批量优化。
6. **交互式可视化**：开发 Web 界面或 Jupyter notebook 进行比对结果可视化。

### 4.4 学习收获

通过 blastmini 项目，小组成员深入理解了：

- BLAST 启发式搜索的完整管线
- 哈希索引在大规模序列搜索中的应用
- X-drop 扩展算法的工作原理和参数调优
- 统计显著性评估的基本概念
- Python 包设计、模块化编程和自动化测试的最佳实践

---

## 5. 参考文献

1. Altschul, S. F., Gish, W., Miller, W., Myers, E. W., & Lipman, D. J. (1990). Basic local alignment search tool. *Journal of Molecular Biology*, 215(3), 403–410.

2. Altschul, S. F., Madden, T. L., Schäffer, A. A., Zhang, J., Zhang, Z., Miller, W., & Lipman, D. J. (1997). Gapped BLAST and PSI-BLAST: a new generation of protein database search programs. *Nucleic Acids Research*, 25(17), 3389–3402.

3. Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: architecture and applications. *BMC Bioinformatics*, 10(1), 421.

4. Pearson, W. R. (2013). An introduction to sequence similarity ("homology") searching. *Current Protocols in Bioinformatics*, 42(1), 3.1.1–3.1.8.

5. Smith, T. F., & Waterman, M. S. (1981). Identification of common molecular subsequences. *Journal of Molecular Biology*, 147(1), 195–197.

6. Needleman, S. B., & Wunsch, C. D. (1970). A general method applicable to the search for similarities in the amino acid sequence of two proteins. *Journal of Molecular Biology*, 48(3), 443–453.

7. NCBI BLAST Documentation. https://blast.ncbi.nlm.nih.gov/doc/blast-help/

---

*本文档是 Project 6: blastmini — Mini-BLAST 教学实现 的课程项目报告。*
*项目版本 v1.0.0，报告生成日期 2026-07-05。*
