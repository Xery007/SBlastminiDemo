"""
output.py - 结果输出格式化
本模块实现命中结果的TSV、CSV、JSON输出，便于后续分析和可视化。
"""
from typing import List
from .models import Hit
import json

def hits_to_tsv(hits: List[Hit], output_file: str):
    """
    将命中结果写入TSV文件。
    字段：query_id, subject_id, score, identity_percent, alignment_length, query_start, query_end, subject_start, subject_end, evalue, bit_score
    """
    with open(output_file, 'w') as f:
        f.write(Hit.tsv_header() + '\n')
        for hit in hits:
            f.write(hit.to_tsv() + '\n')

def hits_to_csv(hits: List[Hit], output_file: str):
    """
    将命中结果写入CSV文件。
    """
    with open(output_file, 'w') as f:
        f.write(Hit.tsv_header().replace('\t', ',') + '\n')
        for hit in hits:
            f.write(hit.to_tsv().replace('\t', ',') + '\n')

def hits_to_json(hits: List[Hit], output_file: str):
    """
    将命中结果写入JSON文件。
    """
    with open(output_file, 'w') as f:
        json.dump([hit.__dict__ for hit in hits], f, indent=2, ensure_ascii=False)
