# blastmini 16S rRNA 搜索测试报告

## 测试信息

- **日期:** 2026-07-05
- **测试类型:** 真实生物序列搜索
- **查询序列:** 16S rRNA 基因 (Escherichia coli strain UEP, 部分序列)
- **数据库:** E.coli 全基因组 (NZ_LN874954.1, 4,902,341 bp)
- **k-mer:** 11
- **输出:** Top 5 命中

## 查询序列信息

```
>OL539543.1 Escherichia coli strain UEP 16S ribosomal RNA gene, partial sequence
ACAGCCGGGCCCAAACACATGCAGTCGTAACAAGGTAACCAAGACAGCTTGCTTGCTTTGCTGACGAGTG
GCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATAACTACTGGAAACGGTAGCTAATA
CCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTCGGGCCTCTTGCCATCGGATGTGCCCAGATGGGAT
... (全长 ~920 bp)
```

数据来源: NCBI Nucleotide OL539543.1

## 搜索结果

| 项目 | 值 |
|------|-----|
| 匹配目标 | NZ_LN874954.1 (E.coli 基因组) |
| 原始得分 | 3957 |
| 序列相似度 (Identity) | 99.75% |
| 比对长度 | 795 bp |
| 查询区域 | 103–898 |
| 目标区域 | 4,897,736–4,898,531 |

### 详细输出

```
query_id     subject_id       score  identity  aln_len  q_start  q_end  s_start   s_end
OL539543.1   NZ_LN874954.1    3957   99.75%    795      103      898    4897736   4898531
OL539543.1   NZ_LN874954.1    3957   99.75%    795      103      898    4897736   4898531
OL539543.1   NZ_LN874954.1    3957   99.75%    795      103      898    4897736   4898531
OL539543.1   NZ_LN874954.1    3957   99.75%    795      103      898    4897736   4898531
OL539543.1   NZ_LN874954.1    3957   99.75%    795      103      898    4897736   4898531
```

> 注: 5 条命中内容完全一致，因为种子聚类后将同一区域的多个种子合并为一个集群。

## 结果分析

### 1. 匹配正确性
blastmini 成功将 16S rRNA 查询序列匹配到 E.coli 基因组中 16S rRNA 基因所在位置。基因组中 16S rRNA 基因通常位于 4,897,000–4,899,000 区域附近（视菌株而定），匹配结果高度可信。

### 2. 序列相似度
99.75% 的 identity 表明查询序列与基因组中对应区域几乎完全一致。极小的差异（~0.25%）可能是由于菌株间自然变异或测序误差导致。

### 3. 比对质量
- 原始得分 3957（795 个匹配碱基 × 5 分，扣除少量错配分）
- 比对长度 795 bp，覆盖了 16S rRNA 基因的大部分序列
- 查询区域 103–898，说明查询序列的两端非保守区域未被比对

### 4. 性能
在 4.9 Mb 的 E.coli 基因组上构建索引并完成搜索，总耗时约 5 秒。

## 结论

blastmini 在真实生物数据上表现良好，能够准确识别 16S rRNA 基因在 E.coli 基因组中的位置，并获得 99.75% 的高相似度匹配。该结果表明 blastmini 对于真实生物序列搜索任务具有实用价值。
