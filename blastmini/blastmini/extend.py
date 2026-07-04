"""
extend.py - 种子扩展（seed extension）实现
本模块实现了BLAST简化版的X-drop扩展算法（无gap），并提供Smith-Waterman局部比对（带gap，简化版）。
"""
from typing import List
from .models import SequenceRecord, Hit, AlignmentConfig
from .index import reverse_complement as rc_func

def ungapped_extend(query, subject, qpos, spos, config, is_forward=True):
    match = config.match_score
    mismatch = config.mismatch_penalty
    x_drop = config.x_dropoff
    if is_forward:
        qseq = query.sequence
        sseq = subject.sequence
    else:
        # 反向链匹配：用 query 的反向互补进行扩展
        qseq = rc_func(query.sequence)
        sseq = subject.sequence
    max_score = score = 0
    max_q, max_s = qpos, spos
    left = 0
    while qpos-left >= 0 and spos-left >= 0:
        if qseq[qpos-left] == sseq[spos-left]:
            score += match
        else:
            score += mismatch
        if score > max_score:
            max_score = score
            max_q, max_s = qpos-left, spos-left
        if max_score - score > x_drop:
            break
        left += 1
    score = max_score
    qpos_r, spos_r = qpos+1, spos+1
    max_q2, max_s2 = max_q, max_s
    while qpos_r < len(qseq) and spos_r < len(sseq):
        if qseq[qpos_r] == sseq[spos_r]:
            score += match
        else:
            score += mismatch
        if score > max_score:
            max_score = score
            max_q2, max_s2 = qpos_r, spos_r
        if max_score - score > x_drop:
            break
        qpos_r += 1
        spos_r += 1
    aln_len = (max_q2 - max_q + 1)
    identity = sum(1 for i in range(aln_len) if qseq[max_q+i] == sseq[max_s+i]) / aln_len * 100
    return Hit(query_id=query.id, subject_id=subject.id, score=max_score, identity_percent=identity, alignment_length=aln_len, query_start=max_q, query_end=max_q+aln_len, subject_start=max_s, subject_end=max_s+aln_len)

def smith_waterman(query, subject, config):
    m, n = len(query.sequence), len(subject.sequence)
    match = config.match_score
    mismatch = config.mismatch_penalty
    gap_open = config.gap_open_penalty
    score = [[0]*(n+1) for _ in range(m+1)]
    max_score = 0
    max_pos = (0, 0)
    for i in range(1, m+1):
        for j in range(1, n+1):
            s = match if query.sequence[i-1] == subject.sequence[j-1] else mismatch
            score[i][j] = max(0, score[i-1][j-1] + s, score[i-1][j] + gap_open, score[i][j-1] + gap_open)
            if score[i][j] > max_score:
                max_score = score[i][j]
                max_pos = (i, j)
    i, j = max_pos
    aln_q, aln_s = [], []
    while i > 0 and j > 0 and score[i][j] > 0:
        if score[i][j] == score[i-1][j-1] + (match if query.sequence[i-1] == subject.sequence[j-1] else mismatch):
            aln_q.append(query.sequence[i-1])
            aln_s.append(subject.sequence[j-1])
            i -= 1
            j -= 1
        elif score[i][j] == score[i-1][j] + gap_open:
            aln_q.append(query.sequence[i-1])
            aln_s.append("-")
            i -= 1
        else:
            aln_q.append("-")
            aln_s.append(subject.sequence[j-1])
            j -= 1
    aln_q = "".join(reversed(aln_q))
    aln_s = "".join(reversed(aln_s))
    aln_len = len(aln_q)
    identity = sum(1 for a, b in zip(aln_q, aln_s) if a == b) / aln_len * 100 if aln_len > 0 else 0
    return Hit(query_id=query.id, subject_id=subject.id, score=max_score, identity_percent=identity, alignment_length=aln_len, query_start=i, query_end=i+aln_len, subject_start=j, subject_end=j+aln_len, query_alignment=aln_q, subject_alignment=aln_s)
