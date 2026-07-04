"""
parser.py - FASTA文件解析及序列工具
本模块实现了FASTA格式文件的读取，支持大文件流式解析和小文件一次性读取。
"""
from typing import Iterator, Union, List, Any, Dict
import os, gzip
from .models import SequenceRecord

def parse_fasta(filepath: Union[str, os.PathLike]) -> Iterator[SequenceRecord]:
    """
    解析FASTA文件，逐条返回SequenceRecord对象。
    支持.gz压缩文件。
    参数:
        filepath: 文件路径
    返回:
        生成器，依次返回SequenceRecord
    """
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"FASTA file not found: {filepath}")
    open_func = gzip.open if str(filepath).endswith('.gz') else open
    with open_func(filepath, 'rt') as handle:
        yield from _parse_fasta_stream(handle)

def _parse_fasta_stream(handle) -> Iterator[SequenceRecord]:
    """
    内部流式解析FASTA文本。
    参数:
        handle: 已打开的文件句柄
    返回:
        生成器，依次返回SequenceRecord
    """
    current_id = ""
    current_desc = ""
    current_seq_lines = []
    for line_num, line in enumerate(handle, 1):
        line = line.rstrip('\n\r')
        if not line:
            continue
        if line.startswith('>'):
            # 新序列头，先输出上一个
            if current_id:
                if not current_seq_lines:
                    raise ValueError(f"Sequence record '{current_id}' has no sequence data (line {line_num})")
                yield SequenceRecord(
                    id=current_id,
                    description=current_desc,
                    sequence=''.join(current_seq_lines)
                )
                current_seq_lines = []
            header_parts = line[1:].split(maxsplit=1)
            current_id = header_parts[0].strip()
            current_desc = header_parts[1].strip() if len(header_parts) > 1 else ""
            if not current_id:
                raise ValueError(f"Empty sequence ID on line {line_num}: {line}")
        else:
            seq_line = line.strip()
            if seq_line:
                current_seq_lines.append(seq_line)
    # 文件结尾处理最后一条
    if current_id:
        if not current_seq_lines:
            raise ValueError(f"Sequence record '{current_id}' has no sequence data")
        yield SequenceRecord(
            id=current_id,
            description=current_desc,
            sequence=''.join(current_seq_lines)
        )

def parse_fasta_multi(filepath: Union[str, os.PathLike]) -> List[SequenceRecord]:
    """
    一次性读取FASTA文件所有序列，适合小文件。
    参数:
        filepath: 文件路径
    返回:
        SequenceRecord对象列表
    """
    return list(parse_fasta(filepath))
