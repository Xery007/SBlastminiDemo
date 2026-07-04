"""
blastmini.py - 主程序入口
本模块整合各功能模块，实现简化版BLAST的完整流程，支持命令行参数。
"""
from .parser import parse_fasta
from .index import build_index_from_fasta, save_index, load_index
from .search import find_seeds_both_strands, cluster_seeds
from .extend import ungapped_extend, smith_waterman
from .models import SequenceRecord, Hit, AlignmentConfig
from .output import hits_to_tsv, hits_to_csv, hits_to_json
import argparse
import os

def _get_index_path(db_fa):
    base = os.path.splitext(db_fa)[0]
    return base + ".index.json"

def run_blastmini(query_fa, db_fa, k=11, config=None, out_file="result.tsv", fmt="tsv", use_sw=False, top_n=10, cache_index=True):
    if config is None:
        config = AlignmentConfig(kmer_size=k)
    index_path = _get_index_path(db_fa) if cache_index else None
    if cache_index and os.path.exists(index_path):
        index = load_index(index_path)
        print(f"Loaded index from {index_path}")
    else:
        index = build_index_from_fasta(db_fa, k)
        if cache_index:
            save_index(index, index_path)
            print(f"Saved index to {index_path}")
    queries = list(parse_fasta(query_fa))
    db_records = {rec.id: rec for rec in parse_fasta(db_fa)}
    hits = []
    for query in queries:
        seeds = find_seeds_both_strands(query, index, k)
        clusters = cluster_seeds(seeds)
        for cluster in clusters:
            qpos, kmer, subject_id, subject_pos, is_forward = cluster[0]
            subject = db_records[subject_id]
            if use_sw:
                hit = smith_waterman(query, subject, config)
            else:
                hit = ungapped_extend(query, subject, qpos, subject_pos, config, is_forward)
            hits.append(hit)
    hits = sorted(hits, key=lambda h: h.score, reverse=True)[:top_n]
    if fmt == "tsv":
        hits_to_tsv(hits, out_file)
    elif fmt == "csv":
        hits_to_csv(hits, out_file)
    elif fmt == "json":
        hits_to_json(hits, out_file)
    print(f"Results written to {out_file}")

def main():
    parser = argparse.ArgumentParser(description="Mini-BLAST教学实现")
    parser.add_argument("--query", required=True, help="查询FASTA文件")
    parser.add_argument("--db", required=True, help="数据库FASTA文件")
    parser.add_argument("--k", type=int, default=11, help="k-mer长度")
    parser.add_argument("--out", default="result.tsv", help="输出文件名")
    parser.add_argument("--fmt", choices=["tsv", "csv", "json"], default="tsv", help="输出格式")
    parser.add_argument("--sw", action="store_true", help="使用Smith-Waterman比对")
    parser.add_argument("--top", type=int, default=10, help="输出top_n命中")
    parser.add_argument("--no-cache", action="store_true", help="不使用索引缓存")
    args = parser.parse_args()
    run_blastmini(args.query, args.db, args.k, out_file=args.out, fmt=args.fmt, use_sw=args.sw, top_n=args.top, cache_index=not args.no_cache)

if __name__ == "__main__":
    main()
