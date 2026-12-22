"""
Tests for the search module.
"""

from unittest.mock import MagicMock, patch

import pytest  # noqa: F401 - Needed for pytest fixtures

from buscolite.search import (
    merge_overlapping_hits,
    miniprot_version,
    pyhmmer_version,
    tblastn_version,
)


@patch("subprocess.Popen")
def test_tblastn_version(mock_popen):
    """Test getting tblastn version."""
    # Mock the subprocess.Popen to return a specific version
    process_mock = MagicMock()
    process_mock.communicate.return_value = ("tblastn: 2.10.1+", "")
    mock_popen.return_value = process_mock

    version = tblastn_version()

    assert version == "2.10.1"

    # Check that Popen was called with the correct arguments
    mock_popen.assert_called_once_with(
        ["tblastn", "-version"],
        stdout=-1,
        stderr=-1,
        universal_newlines=True,
    )


@patch("subprocess.Popen")
def test_miniprot_version(mock_popen):
    """Test getting miniprot version."""
    # Mock the subprocess.Popen to return a specific version
    process_mock = MagicMock()
    process_mock.communicate.return_value = ("0.7", "")
    mock_popen.return_value = process_mock

    version = miniprot_version()

    assert version == "0.7"

    # Check that Popen was called with the correct arguments
    mock_popen.assert_called_once_with(
        ["miniprot", "--version"],
        stdout=-1,
        stderr=-1,
        universal_newlines=True,
    )


@patch("buscolite.search.pyhmmer.__version__", "0.10.15")
def test_pyhmmer_version():
    """Test getting pyhmmer version."""
    version = pyhmmer_version()

    assert version == "0.10.15"


def test_merge_overlapping_hits_single():
    """Test merging overlapping hits with a single hit."""
    hits = [{"coords": (100, 200), "score": 10}]
    result = merge_overlapping_hits(hits)

    assert result == hits


def test_merge_overlapping_hits_overlapping():
    """Test merging overlapping hits."""
    hits = [
        {"coords": (100, 200), "score": 10},
        {"coords": (150, 250), "score": 20},
        {"coords": (300, 400), "score": 30},
    ]
    result = merge_overlapping_hits(hits)

    # The function merges all hits within the fluff distance (default 10000)
    # So all hits are merged into one
    assert len(result) == 1
    assert result[0]["coords"] == (100, 400)


def test_merge_overlapping_hits_nearby():
    """Test merging nearby hits within fluff distance."""
    hits = [
        {"coords": (100, 200), "score": 10},
        {"coords": (5000, 6000), "score": 20},
        {"coords": (210, 300), "score": 30},  # Within default fluff (10000)
    ]
    result = merge_overlapping_hits(hits)

    # With default fluff=10000, all hits are merged
    assert len(result) == 1
    assert result[0]["coords"] == (100, 6000)


def test_merge_overlapping_hits_custom_fluff():
    """Test merging nearby hits with custom fluff distance."""
    hits = [
        {"coords": (100, 200), "score": 10},
        {"coords": (250, 350), "score": 20},  # 50 bp away from previous
    ]

    # With fluff=100, they should merge
    result = merge_overlapping_hits(hits, fluff=100)
    assert len(result) == 1
    assert result[0]["coords"] == (100, 350)

    # With fluff=20, they should NOT merge (50 bp gap >= 20)
    result = merge_overlapping_hits(hits, fluff=20)
    assert len(result) == 2
    assert result[0]["coords"] == (100, 200)
    assert result[1]["coords"] == (250, 350)


def test_merge_overlapping_hits_distant_and_strand():
    """Distant hits on the same contig stay separate; merging opposite strands widens to 'both'."""
    distant = [
        {"coords": (100, 500), "score": 100, "strand": "+"},
        {"coords": (5_000_000, 5_000_400), "score": 80, "strand": "+"},
    ]
    res_distant = merge_overlapping_hits(distant, fluff=10000)
    assert len(res_distant) == 2
    assert res_distant[0]["coords"] == (100, 500)
    assert res_distant[1]["coords"] == (5_000_000, 5_000_400)

    opp_strand = [
        {"coords": (100, 500), "score": 50, "strand": "+"},
        {"coords": (600, 900), "score": 120, "strand": "-"},
    ]
    res_opp = merge_overlapping_hits(opp_strand, fluff=1000)
    assert len(res_opp) == 1
    assert res_opp[0]["coords"] == (100, 900)
    assert res_opp[0]["score"] == 120
    assert res_opp[0]["strand"] == "both"
    # Verify input dicts were not mutated
    assert opp_strand[0]["coords"] == (100, 500)
    assert opp_strand[0]["score"] == 50
    assert opp_strand[0]["strand"] == "+"


def test_miniprot_prefilter_reuses_seq_records_and_no_tmp_leak(tmp_path):
    """miniprot_prefilter reuses provided seq_records without re-reading disk or leaking /tmp dirs."""
    from buscolite.search import miniprot_prefilter

    genome = tmp_path / "genome.fa"
    query = tmp_path / "query.fa"
    genome.write_text(">c1\nATGAAATAG\n")
    query.write_text(">B1\nMK\n")

    seq_records = {"c1": "ATGAAATAG"}
    with (
        patch("buscolite.search.fasta2headers") as mock_headers,
        patch("buscolite.search.fasta2dict") as mock_dict,
        patch("buscolite.search.execute", return_value=iter([])),
        patch("os.makedirs") as mock_makedirs,
    ):
        g, final, njobs = miniprot_prefilter(
            str(genome),
            str(query),
            {"B1": {"score": 10.0}},
            buscodb=str(tmp_path),
            seq_records=seq_records,
        )

    assert (g, final, njobs) == ({}, {}, 0)
    mock_headers.assert_not_called()
    mock_dict.assert_not_called()
    mock_makedirs.assert_not_called()
