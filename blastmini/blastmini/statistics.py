"""
statistics.py - E-value估计实现
本模块实现简化版E-value经验估计，支持经验法和正态分布拟合。
"""
from typing import List
from .models import Hit
import random
import math

def empirical_evalue(hit: Hit, random_scores: List[int]) -> float:
    """
    用经验分布估算E-value。
    算法：统计随机分数分布中大于等于当前hit分数的比例。
    参数：
        hit: 当前比对命中
        random_scores: 随机背景分数列表
    返回：
        经验E-value
    """
    if not random_scores:
        return 1.0
    better = sum(1 for s in random_scores if s >= hit.score)
    return better / len(random_scores)

def normal_evalue(hit: Hit, mu: float, sigma: float) -> float:
    """
    用正态分布近似估算E-value。
    参数：
        hit: 当前比对命中
        mu: 背景分数均值
        sigma: 背景分数标准差
    返回：
        正态分布近似E-value
    """
    if sigma == 0:
        return 1.0
    # 右尾概率
    z = (hit.score - mu) / sigma
    p = 0.5 * (1 - math.erf(z / math.sqrt(2)))
    return p

def fit_normal(scores: List[int]) -> (float, float):
    """
    拟合分数的正态分布参数。
    返回均值和标准差。
    """
    if not scores:
        return 0.0, 1.0
    mu = sum(scores) / len(scores)
    sigma = (sum((s - mu) ** 2 for s in scores) / len(scores)) ** 0.5
    return mu, sigma
