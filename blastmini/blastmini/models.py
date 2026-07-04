"""
models.py - blastmini核心数据结构
定义了序列、比对命中、比对参数等主要数据类型。
"""
from dataclasses import dataclass
from typing import Optional

@dataclass
class SequenceRecord:
    """
    生物序列对象，包含ID、序列本体和描述。
    用于存储FASTA等文件解析结果。
    """
    id: str
    sequence: str
    description: Optional[str] = ""
    def __post_init__(self) -> None:
        self.sequence = self.sequence.strip().upper()
        if self.description is None:
            self.description = ""
    def __len__(self) -> int:
        return len(self.sequence)
    def __repr__(self) -> str:
        seq_preview = self.sequence[:30] + ("..." if len(self.sequence) > 30 else "")
        return f"SequenceRecord(id='{self.id}', length={len(self)}, sequence='{seq_preview}')"

@dataclass
class Hit:
    """
    一次比对命中结果，记录query和subject的ID、得分、区间等。
    用于存储seed扩展后的比对信息。
    """
    query_id: str
    subject_id: str
    score: int = 0
    identity_percent: float = 0.0
    alignment_length: int = 0
    query_start: int = -1
    query_end: int = -1
    subject_start: int = -1
    subject_end: int = -1
    query_alignment: str = ""
    subject_alignment: str = ""
    evalue: Optional[float] = None
    bit_score: Optional[float] = None
    def __post_init__(self) -> None:
        if self.query_start >= 0 and self.query_end >= 0:
            if self.query_end <= self.query_start:
                raise ValueError(f"query_end ({self.query_end}) must be > query_start ({self.query_start})")
        if self.subject_start >= 0 and self.subject_end >= 0:
            if self.subject_end <= self.subject_start:
                raise ValueError(f"subject_end ({self.subject_end}) must be > subject_start ({self.subject_start})")
    def __repr__(self) -> str:
        return (f"Hit(query='{self.query_id}', subject='{self.subject_id}', "
                f"score={self.score}, identity={self.identity_percent:.1f}%)")
    def to_tsv(self) -> str:
        """
        转为TSV格式字符串，便于输出。
        """
        return "\t".join([
            self.query_id,
            self.subject_id,
            str(self.score),
            f"{self.identity_percent:.2f}",
            str(self.alignment_length),
            str(self.query_start),
            str(self.query_end),
            str(self.subject_start),
            str(self.subject_end),
            str(self.evalue if self.evalue is not None else ""),
            str(self.bit_score if self.bit_score is not None else ""),
        ])
    @classmethod
    def tsv_header(cls) -> str:
        """
        返回TSV输出的表头。
        """
        return "\t".join([
            "query_id", "subject_id", "score", "identity_percent",
            "alignment_length", "query_start", "query_end",
            "subject_start", "subject_end", "evalue", "bit_score"
        ])

@dataclass
class AlignmentConfig:
    """
    比对参数配置，集中管理kmer长度、打分、X-drop等参数。
    """
    kmer_size: int = 11
    match_score: int = 5
    mismatch_penalty: int = -4
    gap_open_penalty: int = -5
    gap_extend_penalty: int = -2
    x_dropoff: int = 5
    top_n: int = 10
    min_score: int = 0
    min_identity: float = 0.0
    def __post_init__(self) -> None:
        if self.kmer_size < 1:
            raise ValueError(f"kmer_size must be >= 1, got {self.kmer_size}")
        if self.match_score < 1:
            raise ValueError(f"match_score must be positive, got {self.match_score}")
        if self.mismatch_penalty > 0:
            raise ValueError(f"mismatch_penalty must be <= 0, got {self.mismatch_penalty}")
        if self.x_dropoff < 1:
            raise ValueError(f"x_dropoff must be >= 1, got {self.x_dropoff}")
        if self.top_n < 1:
            raise ValueError(f"top_n must be >= 1, got {self.top_n}")
