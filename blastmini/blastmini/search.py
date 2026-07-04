"""
search.py - 种子搜索（seed search）实现
本模块实现了BLAST的种子阶段：提取query的k-mer并在索引中查找匹配，支持批量查找和种子聚类。
"""
from typing import List, Dict, Tuple
from .models import SequenceRecord, AlignmentConfig, Hit

def extract_kmers(seq: str, k: int) -> List[Tuple[str, int]]:
    """
    提取序列中所有k-mer及其起始位置。
    算法：滑动窗口遍历序列。
    参数：
        seq: 输入序列
        k: k-mer长度
    返回：
        (k-mer字符串, 起始位置)元组列表
    """
    return [(seq[i:i+k], i) for i in range(len(seq) - k + 1)]

def reverse_complement(seq: str) -> str:
    """计算DNA序列的反向互补."""
    complement = str.maketrans('ATCGatcg', 'TAGCtagc')
    return seq.translate(complement)[::-1]

def find_seeds_both_strands(query: SequenceRecord, index: Dict[str, List[Tuple[str, int]]], k: int) -> List[Tuple[int, str, str, int, bool]]:
    """
    在k-mer索引中查找query的双链种子匹配（正链 + 反向互补链）。
    返回 (query_pos, kmer, subject_id, subject_pos, is_forward) 五元组列表。
    is_forward=True 表示正链匹配，is_forward=False 表示反向链匹配。
    """
    seeds = []
    # 正链搜索
    for kmer, qpos in extract_kmers(query.sequence, k):
        if kmer in index:
            for subject_id, subject_pos in index[kmer]:
                seeds.append((qpos, kmer, subject_id, subject_pos, True))
    # 反向互补链搜索：把查询 RC 后提取 k-mer 查索引
    rc_seq = reverse_complement(query.sequence)
    for kmer, rc_pos in extract_kmers(rc_seq, k):
        if kmer in index:
            for subject_id, subject_pos in index[kmer]:
                seeds.append((rc_pos, kmer, subject_id, subject_pos, False))
    return seeds

def find_seeds(query: SequenceRecord, index: Dict[str, List[Tuple[str, int]]], k: int) -> List[Tuple[int, str, str, int]]:
    """
    在k-mer索引中查找query的所有种子匹配。
    算法：对query提取所有k-mer，查找索引，返回所有匹配。
    参数：
        query: 查询序列对象
        index: k-mer索引
        k: k-mer长度
    返回：
        (query_pos, kmer, subject_id, subject_pos)元组列表
    """
    seeds = []
    for kmer, qpos in extract_kmers(query.sequence, k):
        if kmer in index:
            for subject_id, subject_pos in index[kmer]:
                seeds.append((qpos, kmer, subject_id, subject_pos))
    return seeds

def batch_find_seeds(queries: List[SequenceRecord], index: Dict[str, List[Tuple[str, int]]], k: int) -> Dict[str, List[Tuple[int, str, str, int]]]:
    """
    批量查找多条query的所有种子匹配。
    返回每条query的种子列表。
    """
    return {q.id: find_seeds(q, index, k) for q in queries}

def cluster_seeds(seeds: List[Tuple[int, str, str, int]], max_gap: int = 2) -> List[List[Tuple[int, str, str, int]]]:
    """
    对种子进行简单聚类：将query和subject上相邻且距离不超过max_gap的种子合并为一组。
    便于后续扩展阶段只对高密度区域进行比对。
    """
    if not seeds:
        return []
    # 按subject_id分组
    from collections import defaultdict
    grouped = defaultdict(list)
    for s in seeds:
        grouped[s[2]].append(s)
    clusters = []
    for subject_id, s_list in grouped.items():
        s_list.sort()
        cluster = [s_list[0]]
        for s in s_list[1:]:
            last = cluster[-1]
            if abs(s[0] - last[0]) <= max_gap and abs(s[3] - last[3]) <= max_gap:
                cluster.append(s)
            else:
                clusters.append(cluster)
                cluster = [s]
        clusters.append(cluster)
    return clusters
