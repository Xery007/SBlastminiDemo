"""test_blastmini.py - blastmini主要功能测试"""
import os, sys, tempfile
from pathlib import Path

_TEST_DIR = Path(__file__).resolve().parent

def _data_path(name):
    return str(_TEST_DIR / name)

# ---------------------------------------------------------------
def test_parse_fasta():
    from blastmini.parser import parse_fasta
    records = list(parse_fasta(_data_path("test_db.fasta")))
    assert len(records) == 2
    assert records[0].id == "chr1"
    assert records[1].id == "chr2"

def test_parse_fasta_query():
    from blastmini.parser import parse_fasta
    records = list(parse_fasta(_data_path("tests_query.fasta")))
    assert len(records) == 2
    assert records[0].id == "read1"

def test_build_index():
    from blastmini.index import build_index_from_fasta
    index = build_index_from_fasta(_data_path("test_db.fasta"), 11)
    assert len(index) > 0
    assert "chr1" in {sid for entries in index.values() for sid, _ in entries}

def test_reverse_complement():
    from blastmini.index import reverse_complement
    assert reverse_complement("ATCG") == "CGAT"
    assert reverse_complement("GGGCCC") == "GGGCCC"

def test_find_seeds_both_strands():
    from blastmini.index import build_index_from_fasta
    from blastmini.parser import parse_fasta
    from blastmini.search import find_seeds_both_strands
    index = build_index_from_fasta(_data_path("test_db.fasta"), 11)
    seeds = find_seeds_both_strands(list(parse_fasta(_data_path("tests_query.fasta")))[0], index, 11)
    assert len(seeds) > 0
    assert any(s[4] is True for s in seeds)

def test_ungapped_extend():
    from blastmini.models import SequenceRecord, AlignmentConfig
    from blastmini.extend import ungapped_extend
    hit = ungapped_extend(SequenceRecord("q", "ATCGATCGATCG"), SequenceRecord("s", "ATCGATCGATCG"), 0, 0, AlignmentConfig())
    assert hit.score == 60
    assert hit.identity_percent == 100.0

def test_ungapped_extend_mismatch():
    from blastmini.models import SequenceRecord, AlignmentConfig
    from blastmini.extend import ungapped_extend
    hit = ungapped_extend(SequenceRecord("q", "ATCGATCGATCG"), SequenceRecord("s", "ATCGATAGATCG"), 0, 0, AlignmentConfig())
    assert hit.identity_percent < 100.0

def test_ungapped_extend_reverse():
    from blastmini.models import SequenceRecord, AlignmentConfig
    from blastmini.extend import ungapped_extend
    hit = ungapped_extend(SequenceRecord("q", "CGATCGAT"), SequenceRecord("s", "ATCGATCG"), 0, 0, AlignmentConfig(), is_forward=False)
    assert hit.score > 0
    assert hit.identity_percent == 100.0

def test_cluster_seeds():
    from blastmini.search import cluster_seeds
    clusters = cluster_seeds([(0, "ATC", "s1", 5, True), (1, "TCG", "s1", 6, True), (10, "AAA", "s1", 20, True)])
    assert len(clusters) == 2

def test_hits_to_tsv(tmp_path):
    from blastmini.models import Hit
    from blastmini.output import hits_to_tsv
    out = tmp_path / "test.tsv"
    hits_to_tsv([Hit(query_id="q1", subject_id="s1", score=50, identity_percent=100.0, alignment_length=10)], str(out))
    assert os.path.exists(out)
    assert "q1" in out.read_text(encoding="utf-8")

def test_integration(tmp_path):
    from blastmini.blastmini import run_blastmini
    out = tmp_path / "integ.tsv"
    for _ in range(1):  # run once
        run_blastmini(query_fa=_data_path("tests_query.fasta"), db_fa=_data_path("test_db.fasta"), k=11, out_file=str(out), fmt="tsv", top_n=10, cache_index=False)
        content = out.read_text(encoding="utf-8")
        assert "read1" in content
        assert "chr1" in content
