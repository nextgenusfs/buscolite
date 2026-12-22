"""
Tests for the utilities module.
"""

import os
import subprocess
from unittest.mock import patch  # MagicMock not used

import pytest  # noqa: F401 - Needed for pytest fixtures

from buscolite.utilities import any_overlap, execute_timeout, is_file, overlap, which2


def test_overlap():
    """Test the overlap function."""
    # Complete overlap
    assert overlap(100, 200, 100, 200) == 100

    # Partial overlap
    assert overlap(100, 200, 150, 250) == 50
    assert overlap(150, 250, 100, 200) == 50

    # No overlap
    assert overlap(100, 200, 300, 400) == 0
    assert overlap(300, 400, 100, 200) == 0

    # Edge cases
    assert overlap(100, 200, 200, 300) == 0  # Touching but not overlapping
    assert overlap(100, 200, 50, 150) == 50  # Partial overlap at start
    assert overlap(100, 200, 150, 250) == 50  # Partial overlap at end
    assert overlap(100, 200, 50, 250) == 100  # Complete containment


def test_any_overlap():
    """Test the any_overlap function."""
    # Test with overlapping coordinates
    assert any_overlap((100, 200), [(50, 150), (300, 400)]) is True

    # Test with non-overlapping coordinates
    assert any_overlap((100, 200), [(300, 400), (500, 600)]) is False

    # Test with empty list
    assert any_overlap((100, 200), []) is False

    # Test with exact match
    assert any_overlap((100, 200), [(100, 200)]) is True

    # Test with touching but not overlapping
    assert any_overlap((100, 200), [(200, 300)]) is False


def test_is_file(temp_dir):
    """Test the is_file function."""
    # Create a test file
    test_file = os.path.join(temp_dir, "test_file.txt")
    with open(test_file, "w") as f:
        f.write("test")

    # Test with existing file
    assert is_file(test_file) is True

    # Test with non-existing file
    assert is_file(os.path.join(temp_dir, "nonexistent.txt")) is False

    # Test with directory
    assert is_file(temp_dir) is False


@patch("os.path.isfile")
@patch("os.access")
@patch("os.environ")
def test_which2(mock_environ, mock_access, mock_isfile):
    """Test the which2 function."""
    # Set up mocks
    mock_environ.__getitem__.return_value = "/usr/bin:/usr/local/bin"
    mock_isfile.side_effect = lambda x: x in ["/usr/bin/program", "/path/to/program"]
    mock_access.side_effect = lambda x, _: x in ["/usr/bin/program", "/path/to/program"]

    # Test with absolute path that exists
    assert which2("/path/to/program") == "/path/to/program"

    # Test with program name that exists in PATH
    assert which2("program") == "/usr/bin/program"

    # Test with program that doesn't exist
    assert which2("nonexistent") is None


def test_execute_timeout_success():
    """execute_timeout yields stdout lines on success."""
    lines = list(execute_timeout(["sh", "-c", "echo hello; echo world"]))
    assert lines == ["hello\n", "world\n"]


def test_execute_timeout_failure_captures_stderr():
    """On non-zero exit, CalledProcessError.stderr contains child stderr."""
    with pytest.raises(subprocess.CalledProcessError) as excinfo:
        list(execute_timeout(["sh", "-c", "echo oops 1>&2; exit 1"]))
    assert excinfo.value.returncode == 1
    assert "oops" in (excinfo.value.stderr or "")


def test_execute_timeout_signal_captures_stderr():
    """On signal death, CalledProcessError.stderr still holds any buffered stderr."""
    with pytest.raises(subprocess.CalledProcessError) as excinfo:
        list(execute_timeout(["sh", "-c", "echo boom 1>&2; kill -ILL $$"]))
    assert excinfo.value.returncode != 0
    assert "boom" in (excinfo.value.stderr or "")


def test_execute_timeout_respects_timeout():
    """When the child exceeds the timeout, generator returns empty without raising."""
    lines = list(execute_timeout(["sh", "-c", "sleep 5; echo late"], timeout=1))
    assert lines == []


def test_summary_writer_non_mutating_and_proteins_columns():
    """summary_writer does not mutate input dict, writes 5 cols in proteins mode, and preserves underscores."""
    import io

    from buscolite.utilities import summary_writer

    cfg = {
        "name": "test_lineage",
        "creation_date": "2026-01-01",
        "number_of_species": "1",
        "number_of_BUSCOs": "3",
    }
    results = {
        "BUSCO_1": {"status": "single-copy", "hit": "prot1", "bitscore": 123.456, "length": 200},
        "BUSCO_2": {"status": "duplicated", "hit": "prot2", "bitscore": 100.0, "length": 150},
        "BUSCO_2_1": {"status": "duplicated", "hit": "prot3", "bitscore": 95.0, "length": 148},
    }
    missing = ["BUSCO_3"]
    original_keys = set(results.keys())

    buf = io.StringIO()
    summary_writer(results, missing, ["buscolite"], cfg, buf, mode="proteins")

    # Must not mutate caller dict
    assert set(results.keys()) == original_keys

    data_lines = [ln for ln in buf.getvalue().splitlines() if not ln.startswith("#")]
    assert len(data_lines) == 4
    # Every data row must have exactly 5 columns (4 tabs)
    for ln in data_lines:
        assert len(ln.split("\t")) == 5
    ids = [ln.split("\t")[0] for ln in data_lines]
    # BUSCO_1 keeps its underscore; duplicated BUSCO_2_1 strips _1 -> BUSCO_2
    assert ids == ["BUSCO_1", "BUSCO_2", "BUSCO_2", "BUSCO_3"]


def test_execute_no_resource_warning():
    """execute() closes all pipes cleanly without ResourceWarning."""
    import warnings

    from buscolite.utilities import execute

    with warnings.catch_warnings():
        warnings.simplefilter("error", ResourceWarning)
        lines = list(execute(["sh", "-c", "echo ok"]))
    assert lines == ["ok\n"]


def test_zopen_compressed_formats_and_spaces(tmp_path):
    """zopen reads .gz, .bz2, and .xz text streams cleanly including filenames with spaces."""
    import bz2
    import gzip
    import lzma

    from buscolite.utilities import NORMAL, PARALLEL, zopen

    payload = ">seq1\nACGTACGT\n"
    for ext, opener in [(".gz", gzip.open), (".bz2", bz2.open), (".xz", lzma.open)]:
        fpath = tmp_path / f"file with spaces{ext}"
        with opener(fpath, "wt") as fh:
            fh.write(payload)
        for mode in (NORMAL, PARALLEL):
            with zopen(str(fpath), "r", external=mode) as fh:
                content = fh.read()
            assert content == payload
            assert isinstance(content, str)
