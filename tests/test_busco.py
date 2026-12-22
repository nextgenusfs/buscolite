"""
Tests for the busco module.
"""

import os
import subprocess
import tempfile
from unittest.mock import patch

import pytest  # noqa: F401 - Needed for pytest fixtures

from buscolite.busco import (
    check_lineage,
    is_match_complete,
    load_config,
    load_cutoffs,
    predict_and_validate,
    process_busco_jobs,
)


def test_load_config(mock_busco_lineage):
    """Test loading configuration from dataset.cfg."""
    config = load_config(mock_busco_lineage)

    assert isinstance(config, dict)
    assert config["name"] == "test_lineage"
    assert config["species"] == "test_species"
    assert config["domain"] == "test_domain"


def test_load_cutoffs(mock_busco_lineage):
    """Test loading cutoffs from scores_cutoff and lengths_cutoff."""
    cutoffs = load_cutoffs(mock_busco_lineage)

    assert isinstance(cutoffs, dict)
    assert "busco1" in cutoffs
    assert "busco2" in cutoffs

    # Check busco1 values
    assert cutoffs["busco1"]["score"] == 100.0
    assert cutoffs["busco1"]["sigma"] == 1.5
    assert cutoffs["busco1"]["length"] == 300

    # Check busco2 values
    assert cutoffs["busco2"]["score"] == 200.0
    assert cutoffs["busco2"]["sigma"] == 1.0  # Should be 1 because sigma was 0.0
    assert cutoffs["busco2"]["length"] == 400


def test_load_cutoffs_odb12_2(temp_dir):
    """Test loading cutoffs from ODB12.2 lineage containing median and sMAD."""
    lineage_dir = os.path.join(temp_dir, "mock_lineage_odb12_2")
    os.makedirs(lineage_dir, exist_ok=True)
    with open(os.path.join(lineage_dir, "scores_cutoff"), "w") as f:
        f.write("busco1\t100.0\n")
    with open(os.path.join(lineage_dir, "lengths_cutoff"), "w") as f:
        f.write("busco1\t500.0\t50.0\n")

    cutoffs = load_cutoffs(lineage_dir)
    assert cutoffs["busco1"]["score"] == 100.0
    assert cutoffs["busco1"]["median"] == 500.0
    assert cutoffs["busco1"]["sMAD"] == 50.0
    assert "length" not in cutoffs["busco1"]


def test_is_match_complete():
    """Test is_match_complete function for ODB10, ODB12, and ODB12.2 cutoffs."""
    # 1. ODB10: length=300, sigma=10.0 -> threshold is 300 - 2*10 = 280
    cutoffs_odb10 = {"busco1": {"length": 300, "sigma": 10.0}}
    assert is_match_complete("busco1", 290, 300, cutoffs_odb10) is True
    assert is_match_complete("busco1", 280, 300, cutoffs_odb10) is True
    assert is_match_complete("busco1", 270, 300, cutoffs_odb10) is False

    # 2. ODB12: no length/median keys -> threshold is 80% of profile length (qlen)
    cutoffs_odb12 = {"busco1": {"score": 100.0}}
    assert is_match_complete("busco1", 85, 100, cutoffs_odb12) is True
    assert is_match_complete("busco1", 80, 100, cutoffs_odb12) is True
    assert is_match_complete("busco1", 75, 100, cutoffs_odb12) is False

    # 3. ODB12.2: median=500.0, sMAD=50.0
    # t1 = 0.9 * median = 450.0
    # t2 = median - min(2 * sMAD, 0.25 * median) = 500 - min(100, 125) = 400.0
    # t3 = 0.8 * profile_length (let profile_length = 500 -> 400.0)
    # min_len = min(450.0, 400.0, 400.0) = 400.0
    # max_len = 1.5 * median = 750.0
    cutoffs_odb12_2 = {"busco1": {"median": 500.0, "sMAD": 50.0}}
    assert is_match_complete("busco1", 450, 500, cutoffs_odb12_2) is True
    assert is_match_complete("busco1", 400, 500, cutoffs_odb12_2) is True
    assert is_match_complete("busco1", 399, 500, cutoffs_odb12_2) is False
    assert is_match_complete("busco1", 750, 500, cutoffs_odb12_2) is True
    assert is_match_complete("busco1", 751, 500, cutoffs_odb12_2) is False


def test_check_lineage_valid(mock_busco_lineage):
    """Test checking a valid lineage directory."""
    valid, message = check_lineage(mock_busco_lineage)

    assert valid is True
    assert message == ""


def test_check_lineage_invalid_dir(temp_dir):
    """Test checking an invalid directory."""
    invalid_dir = os.path.join(temp_dir, "nonexistent")
    valid, message = check_lineage(invalid_dir)

    assert valid is False
    assert "is not a directory" in message


def test_check_lineage_missing_dir(mock_busco_lineage):
    """Test checking a lineage with a missing directory."""
    # Create a new lineage directory without the hmms directory
    import shutil
    import tempfile

    with tempfile.TemporaryDirectory() as tmpdir:
        # Copy everything except hmms directory
        new_lineage = os.path.join(tmpdir, "lineage_no_hmms")
        os.makedirs(new_lineage)

        # Copy files
        for f in [
            "dataset.cfg",
            "scores_cutoff",
            "lengths_cutoff",
            "ancestral",
            "ancestral_variants",
        ]:
            shutil.copy(os.path.join(mock_busco_lineage, f), os.path.join(new_lineage, f))

        # Create prfl directory
        os.makedirs(os.path.join(new_lineage, "prfl"))

        # Test the lineage without hmms directory
        valid, message = check_lineage(new_lineage)

        assert valid is False
        assert "hmms directory was not found" in message


def test_check_lineage_missing_file(mock_busco_lineage):
    """Test checking a lineage with a missing file."""
    # Remove the scores_cutoff file
    os.remove(os.path.join(mock_busco_lineage, "scores_cutoff"))

    valid, message = check_lineage(mock_busco_lineage)

    assert valid is False
    assert "scores_cutoff file is missing" in message


def _minimal_fadict():
    return {"contig1": "ACGT" * 25}


def test_predict_and_validate_saves_debug_artifacts_on_failure(tmp_path):
    """On augustus CalledProcessError, debug artifacts are persisted and
    the exception carries a .buscolite_debug_dir path."""
    prfl = str(tmp_path / "busco42.prfl")
    open(prfl, "w").close()

    cmd = ["augustus", "--fake", "arg"]
    err = subprocess.CalledProcessError(-4, cmd, output=None, stderr="illegal instruction\n")

    with patch("buscolite.busco.proteinprofile", side_effect=err):
        with pytest.raises(subprocess.CalledProcessError) as excinfo:
            predict_and_validate(
                _minimal_fadict(),
                "contig1",
                prfl,
                cutoffs={"busco42": {"score": 100.0}},
                species="human",
                start=0,
                end=20,
                strand="+",
                configpath="/nope",
                blast_score=1.0,
            )

    debug_dir = getattr(excinfo.value, "buscolite_debug_dir", None)
    assert debug_dir is not None and os.path.isdir(debug_dir)
    assert os.path.isfile(os.path.join(debug_dir, "input.fasta"))
    with open(os.path.join(debug_dir, "input.fasta")) as f:
        body = f.read()
    assert ">contig1" in body
    with open(os.path.join(debug_dir, "cmd.txt")) as f:
        assert f.read().splitlines() == cmd
    with open(os.path.join(debug_dir, "returncode.txt")) as f:
        assert f.read().strip() == "-4"
    with open(os.path.join(debug_dir, "stderr.txt")) as f:
        assert "illegal instruction" in f.read()


def test_predict_and_validate_sigsegv_saves_artifacts(tmp_path):
    """Any negative returncode (e.g. -11 SIGSEGV) is treated as a signal
    death: artifacts are persisted and the exception is re-raised."""
    prfl = str(tmp_path / "busco42.prfl")
    open(prfl, "w").close()

    cmd = ["augustus", "--fake", "arg"]
    err = subprocess.CalledProcessError(-11, cmd, output=None, stderr="segfault\n")

    with patch("buscolite.busco.proteinprofile", side_effect=err):
        with pytest.raises(subprocess.CalledProcessError) as excinfo:
            predict_and_validate(
                _minimal_fadict(),
                "contig1",
                prfl,
                cutoffs={"busco42": {"score": 100.0}},
                species="human",
                start=0,
                end=20,
                strand="+",
                configpath="/nope",
                blast_score=1.0,
            )

    debug_dir = getattr(excinfo.value, "buscolite_debug_dir", None)
    assert debug_dir is not None and os.path.isdir(debug_dir)
    with open(os.path.join(debug_dir, "returncode.txt")) as f:
        assert f.read().strip() == "-11"


def test_predict_and_validate_benign_nonzero_exit_is_nohit(tmp_path):
    """rc>0 CalledProcessError (augustus' normal "No feasible path found in
    HMM" exit) returns False silently — no debug dir, no re-raise."""
    prfl = str(tmp_path / "busco42.prfl")
    open(prfl, "w").close()

    debug_root = os.path.join(tempfile.gettempdir(), "buscolite_debug")
    before = set(os.listdir(debug_root)) if os.path.isdir(debug_root) else set()

    cmd = ["augustus", "--fake", "arg"]
    err = subprocess.CalledProcessError(
        1, cmd, output=None, stderr="augustus: ERROR\n\tNo feasible path found in HMM\n"
    )

    with patch("buscolite.busco.proteinprofile", side_effect=err):
        result = predict_and_validate(
            _minimal_fadict(),
            "contig1",
            prfl,
            cutoffs={"busco42": {"score": 100.0}},
            species="human",
            start=0,
            end=20,
            strand="+",
            configpath="/nope",
            blast_score=1.0,
        )

    assert result is False
    after = set(os.listdir(debug_root)) if os.path.isdir(debug_root) else set()
    assert after == before, "benign rc>0 must not leave debug dirs behind"


def test_predict_and_validate_cleans_up_on_success(tmp_path):
    """When augustus returns no predictions, no debug directory is left behind."""
    prfl = str(tmp_path / "busco42.prfl")
    open(prfl, "w").close()

    with patch("buscolite.busco.proteinprofile", return_value={}):
        result = predict_and_validate(
            _minimal_fadict(),
            "contig1",
            prfl,
            cutoffs={"busco42": {"score": 100.0}},
            species="human",
            start=0,
            end=20,
            strand="+",
            configpath="/nope",
            blast_score=1.0,
        )

    assert result is False


class _FakeLogger:
    def __init__(self):
        self.warnings = []

    def warning(self, msg):
        self.warnings.append(msg)


def _make_job(i):
    return {
        "contig": "contig1",
        "prfl": "/tmp/fake_{}.prfl".format(i),
        "start": i * 100,
        "end": (i + 1) * 100,
        "strand": "both",
        "score": 42.0,
        "priority": 1,
    }


def test_process_busco_jobs_resilient_one_failure():
    """One augustus failure should not abort processing of remaining jobs."""
    logger = _FakeLogger()
    err = subprocess.CalledProcessError(-4, ["augustus"], stderr="boom")
    err.buscolite_debug_dir = "/tmp/fake_debug"
    success = ("bx", {"status": "fragmented", "contig": "c"})

    with patch("buscolite.busco.predict_and_validate", side_effect=[err, success, False]):
        busco_id, results, submitted, skipped = process_busco_jobs(
            "bx", [_make_job(0), _make_job(1), _make_job(2)], {}, {}, "human", logger
        )

    assert busco_id == "bx"
    assert submitted == 3
    assert len(results) == 1
    assert len(logger.warnings) == 1
    assert "/tmp/fake_debug" in logger.warnings[0]
    assert "bx" in logger.warnings[0]


def test_process_busco_jobs_all_fail():
    """If every job raises, function returns empty results with all warnings logged."""
    logger = _FakeLogger()
    err = subprocess.CalledProcessError(-4, ["augustus"], stderr="boom")

    with patch("buscolite.busco.predict_and_validate", side_effect=[err, err, err]):
        busco_id, results, submitted, skipped = process_busco_jobs(
            "bx", [_make_job(0), _make_job(1), _make_job(2)], {}, {}, "human", logger
        )

    assert results == []
    assert submitted == 3
    assert skipped == 0
    assert len(logger.warnings) == 3


def test_process_busco_jobs_early_exit_on_complete():
    """Finding a complete result should stop submission of remaining jobs."""
    logger = _FakeLogger()
    complete = ("bx", {"status": "complete", "contig": "c"})

    with patch("buscolite.busco.predict_and_validate", side_effect=[complete]) as m:
        busco_id, results, submitted, skipped = process_busco_jobs(
            "bx", [_make_job(0), _make_job(1), _make_job(2)], {}, {}, "human", logger
        )

    assert submitted == 1
    assert skipped == 2
    assert len(results) == 1
    assert m.call_count == 1


def test_odb12_2_margin_uses_median_fraction():
    """ODB12.2 margin must be min(0.25 * median, 2 * sMAD), not min(25.0, 2 * sMAD)."""
    from buscolite.busco import classify_match_status

    cutoffs = {"busco1": {"median": 500.0, "sMAD": 50.0, "score": 50.0}}
    # qlen=600 -> 0.8*qlen=480, 0.9*median=450, median - min(125, 100) = 400
    # Lower bound must be 400.0 (not 450.0 from min(25, 100) cap)
    assert classify_match_status("busco1", 400, 600, 400, cutoffs) == "complete"
    assert classify_match_status("busco1", 399, 600, 399, cutoffs) == "fragmented"


def test_genome_mode_duplicates_cross_contig_and_stats_invariant(tmp_path):
    """Genome mode keeps cross-contig duplicates and counts duplicated BUSCOs once."""
    from buscolite.busco import runbusco

    lineage = tmp_path / "lineage"
    (lineage / "hmms").mkdir(parents=True)
    (lineage / "prfl").mkdir(parents=True)
    (lineage / "dataset.cfg").write_text(
        "name=test\ncreation_date=2026-01-01\nnumber_of_species=1\nnumber_of_BUSCOs=3\n"
    )
    (lineage / "scores_cutoff").write_text("B1\t50.0\nB2\t50.0\nB3\t50.0\n")
    (lineage / "ancestral").write_text(">B1\nM\n")
    (lineage / "ancestral_variants").write_text(">B1 0\nM\n")
    genome = tmp_path / "genome.fa"
    genome.write_text(">c1\n" + "ATG" * 100 + "\n>c2\n" + "ATG" * 100 + "\n")

    fake_complete = {
        "B1": [
            {
                "contig": "c1",
                "strand": "+",
                "location": (10, 100),
                "coords": [(10, 100)],
                "phase": [0],
                "transcript": "ATG" * 30,
                "translation": "M" * 30,
                "status": "complete",
                "hmmer": {"bitscore": 120.0, "evalue": 1e-30},
                "miniprot_score": 200,
            },
            {
                # Same coordinates on a DIFFERENT contig -> true duplicate!
                "contig": "c2",
                "strand": "+",
                "location": (10, 100),
                "coords": [(10, 100)],
                "phase": [0],
                "transcript": "ATG" * 30,
                "translation": "M" * 30,
                "status": "complete",
                "hmmer": {"bitscore": 115.0, "evalue": 1e-28},
                "miniprot_score": 190,
            },
            {
                # Overlapping on c1 -> ignored (not a 3rd copy)
                "contig": "c1",
                "strand": "+",
                "location": (20, 90),
                "coords": [(20, 90)],
                "phase": [0],
                "transcript": "ATG" * 20,
                "translation": "M" * 20,
                "status": "complete",
                "hmmer": {"bitscore": 100.0, "evalue": 1e-20},
                "miniprot_score": 150,
            },
        ],
        "B2": [
            {
                "contig": "c1",
                "strand": "+",
                "location": (200, 290),
                "coords": [(200, 290)],
                "phase": [0],
                "transcript": "ATG" * 30,
                "translation": "M" * 30,
                "status": "complete",
                "hmmer": {"bitscore": 90.0, "evalue": 1e-18},
                "miniprot_score": 140,
            }
        ],
    }

    with (
        patch("buscolite.busco.augustus_version", return_value="3.5.0"),
        patch("buscolite.busco.miniprot_version", return_value="0.12"),
        patch("buscolite.busco.miniprot_prefilter", return_value=(fake_complete, {}, 0)),
    ):
        b_final, missing, stats, _ = runbusco(
            str(genome), str(lineage), mode="genome", check_augustus=False, verbosity=0
        )

    assert "B1" in b_final and "B1_1" in b_final
    assert b_final["B1"]["status"] == "duplicated"
    assert b_final["B1_1"]["status"] == "duplicated"
    assert stats == {"total": 3, "single-copy": 1, "fragmented": 0, "duplicated": 1, "missing": 1}
    assert stats["single-copy"] + stats["duplicated"] + stats["fragmented"] + stats["missing"] == 3
    assert missing == ["B3"]


def test_proteins_mode_end_to_end_real_pyhmmer(tmp_path):
    """End-to-end proteins mode using real pyhmmer-built HMMs on real protein sequences."""
    import pyhmmer

    from buscolite.busco import runbusco
    from buscolite.fastx import fasta2dict

    local_prots = os.path.join(
        os.path.dirname(os.path.dirname(__file__)), "buscolite", "local_tests", "proteins.fasta"
    )
    if not os.path.isfile(local_prots):
        pytest.skip("local_tests/proteins.fasta not present")

    prots = list(fasta2dict(local_prots).items())[:2]
    alphabet = pyhmmer.easel.Alphabet.amino()
    builder = pyhmmer.plan7.Builder(alphabet)
    background = pyhmmer.plan7.Background(alphabet)

    lineage = tmp_path / "prot_lineage"
    (lineage / "hmms").mkdir(parents=True)
    (lineage / "prfl").mkdir(parents=True)
    (lineage / "ancestral").write_text(">B1\nM\n")
    (lineage / "ancestral_variants").write_text(">B1 0\nM\n")
    (lineage / "dataset.cfg").write_text(
        "name=real_test\ncreation_date=2026-01-01\nnumber_of_species=1\nnumber_of_BUSCOs=3\n"
    )

    cutoffs_lines = []
    for idx, (name, seq) in enumerate(prots):
        busco_id = f"BUSCO_{idx}"
        tseq = pyhmmer.easel.TextSequence(name=busco_id, sequence=seq).digitize(alphabet)
        hmm, _, _ = builder.build(tseq, background)
        with open(lineage / "hmms" / f"{busco_id}.hmm", "wb") as fh:
            hmm.write(fh)
        cutoffs_lines.append(f"{busco_id}\t10.0\n")
    cutoffs_lines.append("BUSCO_99\t10.0\n")
    (lineage / "scores_cutoff").write_text("".join(cutoffs_lines))

    b_final, missing, stats, _ = runbusco(
        local_prots, str(lineage), mode="proteins", cpus=1, verbosity=0
    )
    assert "BUSCO_0" in b_final and "BUSCO_1" in b_final
    assert missing == ["BUSCO_99"]
    assert stats["single-copy"] + stats["duplicated"] == 2
    assert stats["missing"] == 1
    assert stats["total"] == 3


def test_augustus_version_missing_and_proteinprofile_isoforms():
    """augustus_version handles FileNotFoundError; proteinprofile isolates multi-isoform CDS lists."""
    from buscolite.augustus import augustus_version, proteinprofile

    with patch("subprocess.Popen", side_effect=FileNotFoundError):
        assert augustus_version() == "not found"

    gff_lines = [
        "c1\tAUGUSTUS\tgene\t10\t200\t1\t+\t.\tID=g1;Name=gene1\n",
        "c1\tAUGUSTUS\ttranscript\t10\t200\t1\t+\t.\tID=g1.t1;Parent=g1\n",
        "c1\tAUGUSTUS\tCDS\t10\t100\t1\t+\t0\tID=g1.t1.cds;Parent=g1.t1\n",
        "c1\tAUGUSTUS\ttranscript\t10\t200\t1\t+\t.\tID=g1.t2;Parent=g1\n",
        "c1\tAUGUSTUS\tCDS\t20\t200\t1\t+\t0\tID=g1.t2.cds;Parent=g1.t2\n",
    ]
    with patch("buscolite.augustus.execute_timeout", return_value=iter(gff_lines)):
        preds = proteinprofile("fake.fa", "fake.prfl", start=100)

    assert sorted(preds.keys()) == ["g1.t1", "g1.t2"]
    assert preds["g1.t1"]["coords"] == [(110, 200)]
    assert preds["g1.t2"]["coords"] == [(120, 300)]

    # Single-isoform gene collapses back to gene ID
    single_lines = [
        "c1\tAUGUSTUS\tgene\t10\t100\t1\t+\t.\tID=g1;Name=gene1\n",
        "c1\tAUGUSTUS\tCDS\t10\t100\t1\t+\t0\tID=g1.t1.cds;Parent=g1.t1\n",
    ]
    with patch("buscolite.augustus.execute_timeout", return_value=iter(single_lines)):
        preds_single = proteinprofile("fake.fa", "fake.prfl", start=5)
    assert list(preds_single.keys()) == ["g1"]
    assert preds_single["g1"]["coords"] == [(15, 105)]


def test_load_config_and_cutoffs_blank_lines_and_equals(tmp_path):
    """load_config handles comments, blank lines, and '=' inside values; load_cutoffs skips blank lines."""
    lineage = tmp_path / "lin"
    lineage.mkdir()
    (lineage / "dataset.cfg").write_text("# comment\n\nname=test\nnote=a=b\n")
    (lineage / "scores_cutoff").write_text("\nB1\t100.0\n\nB2\t50.0\n")
    (lineage / "lengths_cutoff").write_text("\nB1\t0\t2.0\t200\n\n")

    cfg = load_config(str(lineage))
    assert cfg == {"name": "test", "note": "a=b"}
    cutoffs = load_cutoffs(str(lineage))
    assert set(cutoffs.keys()) == {"B1", "B2"}
    assert cutoffs["B1"]["length"] == 200


def test_runbusco_invalid_mode(tmp_path):
    """runbusco rejects invalid mode values."""
    from buscolite.busco import runbusco

    lineage = tmp_path / "lin"
    (lineage / "hmms").mkdir(parents=True)
    (lineage / "prfl").mkdir(parents=True)
    (lineage / "dataset.cfg").write_text("name=t\n")
    (lineage / "scores_cutoff").write_text("B1\t10\n")
    (lineage / "ancestral").write_text(">B1\nM\n")
    (lineage / "ancestral_variants").write_text(">B1 0\nM\n")
    with pytest.raises(ValueError):
        runbusco("fake.fa", str(lineage), mode="invalid")
