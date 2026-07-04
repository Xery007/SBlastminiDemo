"""
score.py - 打分与identity计算
本模块实现比对identity计算、bitscore、命中排序等功能。
"""
from .models import Hit
from typing import List
import math

def calc_identity(hit: Hit) -> float:
    """
    计算比对命中的identity百分比。
    参数：
        hit: Hit对象
    返回：
        identity百分比
    """
    if hit.alignment_length == 0:
        return 0.0
    matches = sum(1 for a, b in zip(hit.query_alignment, hit.subject_alignment) if a == b)
    return matches / hit.alignment_length * 100

def calc_bitscore(raw_score: int, lambda_: float = 1.0, K: float = 1.0) -> float:
    """
    计算bitscore（简化版）。
    bitscore = (lambda * raw_score - lnK) / ln2
    """
    if raw_score <= 0:
        return 0.0
    return (lambda_ * raw_score - math.log(K)) / math.log(2)

def sort_hits(hits: List[Hit], top_n: int = 10) -> List[Hit]:
    """
    按score降序排序命中，并返回前top_n个。
    """
    return sorted(hits, key=lambda h: h.score, reverse=True)[:top_n]
