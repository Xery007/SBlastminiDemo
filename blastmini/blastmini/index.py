"""
index.py - k-mer哈希索引构建与管理
本模块实现了基于哈希表的k-mer索引，支持索引构建、保存、加载、反向互补和频率统计。
"""
from collections import defaultdict, Counter
from typing import Dict, List, Tuple, Union
from .models import SequenceRecord
import json, os

def reverse_complement(seq: str) -> str:
    """
    计算DNA序列的反向互补。
    """
    complement = str.maketrans('ATCGatcg', 'TAGCtagc')
    return seq.translate(complement)[::-1]

def build_index_from_fasta(fasta_path: Union[str, os.PathLike], k: int, canonical: bool = False) -> Dict[str, List[Tuple[str, int]]]:
    """
    从FASTA文件构建k-mer索引。
    支持canonical模式（k-mer与其反向互补视为同一k-mer）。
    参数：
        fasta_path: 数据库FASTA文件路径
        k: k-mer长度
        canonical: 是否使用canonical k-mer
    返回：
        k-mer到(subject_id, position)的映射
    """
    index = defaultdict(list)
    from .parser import parse_fasta
    for record in parse_fasta(fasta_path):
        seq = record.sequence
        for i in range(len(seq) - k + 1):
            kmer = seq[i:i+k]
            if canonical:
                rc = reverse_complement(kmer)
                kmer = min(kmer, rc)
            index[kmer].append((record.id, i))
    return dict(index)

def kmer_frequency(index: Dict[str, List[Tuple[str, int]]]) -> Dict[str, int]:
    """
    统计每个k-mer在数据库中的出现次数。
    """
    return {k: len(v) for k, v in index.items()}

def save_index(index: Dict[str, List[Tuple[str, int]]], index_file: Union[str, os.PathLike]) -> None:
    """
    保存k-mer索引为JSON文件，便于下次快速加载。
    """
    serializable_index = {k: [[sid, pos] for sid, pos in v] for k, v in index.items()}
    with open(index_file, 'w') as f:
        json.dump(serializable_index, f, indent=2, sort_keys=True)

def load_index(index_file: Union[str, os.PathLike]) -> Dict[str, List[Tuple[str, int]]]:
    """
    从JSON文件加载k-mer索引。
    """
    with open(index_file, 'r') as f:
        loaded = json.load(f)
    return {k: [(sid, pos) for sid, pos in v] for k, v in loaded.items()}
