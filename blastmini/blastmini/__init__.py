"""blastmini - Mini-BLAST教学实现包
本包包含FASTA解析、k-mer索引、种子搜索、扩展、打分、统计、输出等模块。
"""
from .parser import parse_fasta, parse_fasta_multi
from .index import build_index_from_fasta, save_index, load_index, kmer_frequency, reverse_complement
from .search import extract_kmers, find_seeds, find_seeds_both_strands, batch_find_seeds, cluster_seeds
from .extend import ungapped_extend, smith_waterman
from .models import SequenceRecord, Hit, AlignmentConfig
from .score import calc_identity, calc_bitscore, sort_hits
from .statistics import empirical_evalue, normal_evalue, fit_normal
from .output import hits_to_tsv, hits_to_csv, hits_to_json
from .blastmini import run_blastmini

__all__ = [
    "parse_fasta", "parse_fasta_multi",
    "build_index_from_fasta", "save_index", "load_index", "kmer_frequency", "reverse_complement",
    "extract_kmers", "find_seeds", "find_seeds_both_strands", "batch_find_seeds", "cluster_seeds",
    "ungapped_extend", "smith_waterman",
    "SequenceRecord", "Hit", "AlignmentConfig",
    "calc_identity", "calc_bitscore", "sort_hits",
    "empirical_evalue", "normal_evalue", "fit_normal",
    "hits_to_tsv", "hits_to_csv", "hits_to_json",
    "run_blastmini",
]
