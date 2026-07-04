"""
generate_query.py — 从参考基因组生成查询序列 + 集成测试

功能:
  1. 从 FASTA 基因组文件中随机提取片段作为 query
  2. 支持自定义片段长度、数量、是否加入随机突变
  3. 自动运行 blastmini 进行搜索验证
  4. 输出测试报告

用法:
  python tests/generate_query.py                        # 默认 E.coli
  python tests/generate_query.py --db other.fasta       # 指定数据库
  python tests/generate_query.py --num 20 --len 150     # 20条 150bp
  python tests/generate_query.py --mutate 0.01          # 1% 突变率
"""

import os, sys, random, argparse, tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

def parse_fasta_simple(filepath):
    records = {}
    cur_id, cur_seq = None, []
    for line in open(filepath, encoding="utf-8"):
        line = line.strip()
        if line.startswith(">"):
            if cur_id and cur_seq:
                records[cur_id] = "".join(cur_seq)
            cur_id = line[1:].split()[0]
            cur_seq = []
        elif line and cur_id:
            cur_seq.append(line.upper())
    if cur_id and cur_seq:
        records[cur_id] = "".join(cur_seq)
    return records

def generate_queries(db_records, num=5, length=100, mutate_rate=0.0, seed=42):
    random.seed(seed)
    queries = []
    ids = list(db_records.keys())
    for i in range(num):
        sid = random.choice(ids)
        seq = db_records[sid]
        if len(seq) < length + 50:
            continue
        start = random.randint(0, len(seq) - length)
        end = start + length
        qseq = seq[start:end]
        if mutate_rate > 0:
            bases = "ACGT"
            qseq = "".join(
                random.choice([b for b in bases if b != base])
                if random.random() < mutate_rate else base
                for base in qseq
            )
        qid = f"query_{i+1}_from_{sid}_pos{start}"
        queries.append((qid, qseq, sid, start, end))
    return queries

def write_fasta(queries, filepath):
    with open(filepath, "w", encoding="utf-8") as f:
        for qid, seq, *_ in queries:
            f.write(f">{qid}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i+80] + "\n")

def validate_results(hits, queries):
    qinfo = {qid: (sid, start, end) for qid, _, sid, start, end in queries}
    ok_source = ok_pos = 0
    for h in hits:
        if h.query_id in qinfo:
            true_sid, ts, te = qinfo[h.query_id]
            if h.subject_id == true_sid:
                ok_source += 1
                overlap = max(0, min(h.subject_end, te) - max(h.subject_start, ts))
                if overlap >= h.alignment_length * 0.5:
                    ok_pos += 1
    n = len(queries)
    return {
        "total": n, "correct_source": ok_source, "correct_position": ok_pos,
        "source_rate": ok_source/n*100 if n else 0,
        "position_rate": ok_pos/n*100 if n else 0,
    }

def run_test(db_path, num=10, length=150, mutate_rate=0.0, k=11, top_n=10):
    print(f"{'='*60}")
    print(f"  blastmini 实际数据集成测试")
    print(f"{'='*60}")
    print(f"  数据库:    {db_path}")
    print(f"  Query:     {num} 条 x {length} bp")
    print(f"  突变率:    {mutate_rate}")
    print(f"  k-mer:     {k}")
    print()

    print("[1/5] 读取参考基因组...")
    db_records = parse_fasta_simple(db_path)
    print(f"  加载 {len(db_records)} 条序列")
    for rid, rseq in sorted(db_records.items())[:2]:
        print(f"    {rid}: {len(rseq):,} bp")

    print(f"\n[2/5] 生成 {num} 条 query...")
    queries = generate_queries(db_records, num, length, mutate_rate)
    print(f"  已生成 {len(queries)} 条")

    print(f"\n[3/5] 写入 query 并运行 blastmini...")
    qdir = Path(__file__).resolve().parent
    qpath = str(qdir / "generated_query.fasta")
    rpath = str(qdir / "generated_result.tsv")
    write_fasta(queries, qpath)

    print(f"\n[4/5] 运行 blastmini...")
    from blastmini.blastmini import run_blastmini
    run_blastmini(query_fa=qpath, db_fa=db_path, k=k,
                  out_file=rpath, fmt="tsv", top_n=top_n, cache_index=True)

    print(f"\n[5/5] 读取并验证结果...")
    from blastmini.models import Hit
    hits = []
    with open(rpath, encoding="utf-8") as f:
        f.readline()
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 5:
                hits.append(Hit(
                    query_id=parts[0], subject_id=parts[1],
                    score=int(parts[2]),
                    identity_percent=float(parts[3]),
                    alignment_length=int(parts[4]),
                    query_start=int(parts[5]) if len(parts) > 5 else -1,
                    query_end=int(parts[6]) if len(parts) > 6 else -1,
                    subject_start=int(parts[7]) if len(parts) > 7 else -1,
                    subject_end=int(parts[8]) if len(parts) > 8 else -1,
                ))
    print(f"  共 {len(hits)} 个命中")

    print(f"\n  Top 5:")
    for h in hits[:5]:
        qs = h.query_id[:28]
        ss = h.subject_id[:28]
        print(f"    {qs:<30} {ss:<30} {h.score:<6} {h.identity_percent:>5.1f}%  {h.alignment_length}bp")

    results = validate_results(hits, queries)
    print(f"\n  验证: 正确源 {results['correct_source']}/{results['total']}"
          f" ({results['source_rate']:.1f}%)")
    print(f"        正确位 {results['correct_position']}/{results['total']}"
          f" ({results['position_rate']:.1f}%)")

    for f in [qpath, rpath]:
        if os.path.exists(f): os.remove(f)
    return results

if __name__ == "__main__":
    p = argparse.ArgumentParser(description="blastmini 集成测试")
    p.add_argument("--db", default=None)
    p.add_argument("--num", type=int, default=10)
    p.add_argument("--len", type=int, default=150)
    p.add_argument("--mutate", type=float, default=0.0)
    p.add_argument("--k", type=int, default=11)
    p.add_argument("--top", type=int, default=10)
    args = p.parse_args()

    if args.db is None:
        td = Path(__file__).resolve().parent.parent
        cands = ["data/database/Ecoli.fasta", "data/database/Ecoli.fna"]
        for c in cands:
            p = td / c
            if p.exists(): args.db = str(p); break
        if args.db is None:
            print("请用 --db 指定基因组文件")
            sys.exit(1)

    results = run_test(args.db, args.num, args.len, args.mutate, args.k, args.top)
    status = "通过" if results["source_rate"] > 50 else "部分通过"
    print(f"\n>>> 集成测试 {status}")
