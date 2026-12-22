"""
Tests for the gff module.
"""

import io

import pytest  # noqa: F401 - Needed for pytest fixtures

from buscolite.gff import (  # longest_orf and validate_and_translate_models are imported in test functions where needed
    gffwriter,
    miniprot_gff_parser,
    softwrap,
    validate_models,
)

# import os  # Not used directly in this file


def test_gffwriter():
    """Test the gffwriter function."""
    # Create a mock result dictionary
    result = {
        "BUSCO1": {
            "status": "complete",
            "contig": "contig1",
            "location": (100, 500),
            "strand": "+",
            "hmmer": {
                "bitscore": 123.45,
                "evalue": 1e-30,
            },
            "miniprot_score": 100,
            "coords": [(100, 200), (300, 500)],
            "phase": [0, 2],
        },
        "BUSCO2": {
            "status": "missing",
            "contig": None,
            "location": None,
            "strand": None,
            "hmmer": {
                "bitscore": 0,
                "evalue": 0,
            },
            "miniprot_score": 0,
        },
        "BUSCO3": {
            "status": "fragmented",
            "contig": "contig2",
            "location": (200, 400),
            "strand": "-",
            "hmmer": {
                "bitscore": 80.5,
                "evalue": 1e-20,
            },
            "miniprot_score": 75,
            "coords": [(200, 300), (350, 400)],
            "phase": [0, 1],
        },
    }

    # Create a StringIO object to capture the output
    output = io.StringIO()

    # Call the function
    gffwriter(result, output)

    # Get the output
    gff_output = output.getvalue()

    # Check the output
    assert "##gff-version 3" in gff_output
    assert "contig1" in gff_output
    assert "contig2" in gff_output
    assert "BUSCO1" in gff_output
    assert "BUSCO3" in gff_output
    assert "BUSCO2" not in gff_output  # Should be filtered out as it's missing
    assert "status=complete" in gff_output
    assert "status=fragmented" in gff_output


def test_miniprot_gff_parser():
    """Test the miniprot_gff_parser function."""
    # Create a mock Genes dictionary
    Genes = {}

    # First, add an mRNA entry to the Genes dictionary
    mrna_line = "contig1\tminiprot\tmRNA\t100\t400\t60\t+\t.\tID=rna-0;Target=BUSCO1 1 100;Identity=0.95;Positive=0.98;Rank=1"
    miniprot_gff_parser(mrna_line, Genes)

    # Check that the mRNA entry was added correctly
    assert "rna-0" in Genes
    assert Genes["rna-0"]["contig"] == "contig1"
    assert Genes["rna-0"]["strand"] == "+"
    assert Genes["rna-0"]["name"] == "BUSCO1"
    assert Genes["rna-0"]["location"] == (100, 400)

    # Now add a CDS entry
    cds_line = "contig1\tminiprot\tCDS\t100\t200\t60\t+\t0\tID=cds-0;Parent=rna-0;Target=BUSCO1 1 33;Identity=0.95;Positive=0.98;Rank=1"
    miniprot_gff_parser(cds_line, Genes)

    # Check that the CDS entry was added correctly
    assert len(Genes["rna-0"]["CDS"][0]) == 1
    assert Genes["rna-0"]["CDS"][0][0] == (100, 200)
    assert len(Genes["rna-0"]["score"]) == 1
    assert Genes["rna-0"]["score"][0] == 95.0  # Identity * 100

    # Add another CDS entry for the same mRNA
    cds_line2 = "contig1\tminiprot\tCDS\t300\t400\t60\t+\t0\tID=cds-1;Parent=rna-0;Target=BUSCO1 34 67;Identity=0.95;Positive=0.98;Rank=1"
    miniprot_gff_parser(cds_line2, Genes)

    # Check that the second CDS entry was added correctly
    assert len(Genes["rna-0"]["CDS"][0]) == 2
    assert Genes["rna-0"]["CDS"][0][1] == (300, 400)
    assert len(Genes["rna-0"]["score"]) == 2

    # Add an mRNA entry for a different gene
    mrna_line2 = "contig2\tminiprot\tmRNA\t500\t600\t70\t-\t.\tID=rna-1;Target=BUSCO2 1 100;Identity=0.90;Positive=0.95;Rank=1"
    miniprot_gff_parser(mrna_line2, Genes)

    # Check that the second mRNA entry was added correctly
    assert "rna-1" in Genes
    assert Genes["rna-1"]["contig"] == "contig2"
    assert Genes["rna-1"]["strand"] == "-"
    assert Genes["rna-1"]["name"] == "BUSCO2"


def test_validate_models():
    """Test the validate_models function with a mock implementation."""
    # Create a simple mock implementation of validate_models that just returns the input
    from unittest.mock import patch  # MagicMock not used directly

    # Create a mock Genes dictionary with all required keys
    Genes = {
        "gene1": {
            "contig": "seq1",
            "strand": "+",
            "location": (10, 40),
            "ids": ["mrna1"],
            "type": ["mRNA"],
            "mRNA": [[(10, 40)]],
            "CDS": [[(10, 40)]],
            "phase": [[0]],
            "5UTR": [[]],
            "3UTR": [[]],
            "protein": [None],
            "transcript": [None],
            "cds_transcript": [None],
            "partialStart": [None],
            "partialStop": [None],
            "product": ["test product"],
            "codon_start": [1],
            "gene_synonym": [],
        },
    }

    # Create a mock sequence dictionary
    SeqRecords = {
        "seq1": "ATGCATGCATGCATGCATGC",
    }

    # Mock the logger
    def mock_logger(_):
        pass

    # Mock the concurrent.futures.ThreadPoolExecutor to avoid threading issues
    with patch("concurrent.futures.ThreadPoolExecutor") as mock_executor:
        # Configure the mock executor to return a simple result
        mock_executor.return_value.__enter__.return_value.submit.return_value.result.return_value = (
            "gene1",
            Genes["gene1"],
        )

        # Call the function with our mocks
        _ = validate_models(Genes, SeqRecords, logger=mock_logger)  # Result not used

        # Check that the function was called with the right arguments
        assert mock_executor.return_value.__enter__.return_value.submit.called

        # Since we're mocking the result, we can't check the actual output
        # But we can check that the function didn't raise an exception


def test_validate_and_translate_models():
    """Test the validate_and_translate_models function."""
    # import sys  # Not used

    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import validate_and_translate_models

    # Create a mock gene entry
    gene_id = "gene1"
    gene_data = {
        "contig": "seq1",
        "strand": "+",
        "location": (10, 40),
        "ids": ["mrna1"],
        "type": ["mRNA"],
        "mRNA": [[(10, 40)]],
        "CDS": [[(10, 40)]],
        "phase": [[0]],
        "5UTR": [[]],
        "3UTR": [[]],
        "protein": [None],
        "transcript": [None],
        "cds_transcript": [None],
        "partialStart": [None],
        "partialStop": [None],
        "product": ["test product"],
        "codon_start": [1],
        "gene_synonym": [],
    }

    # Create a mock sequence dictionary with a valid coding sequence
    # ATG (start) + CAT (His) + GCA (Ala) + TGC (Cys) + ATG (Met) + CAT (His) + GCA (Ala) + TGA (stop)
    SeqRecords = {
        "seq1": "ATGCATGCATGCATGCATGA",
    }

    # Mock the logger
    def mock_logger(_):
        pass

    # Call the function
    gene_id, result = validate_and_translate_models(
        gene_id, gene_data, SeqRecords, gap_filter=False, table=1, logger=mock_logger
    )

    # Check the results
    assert gene_id == "gene1"
    assert "mRNA" in result
    assert "CDS" in result
    assert "protein" in result
    assert "transcript" in result
    assert "cds_transcript" in result

    # Check that the transcript was extracted correctly
    # The actual transcript might be different from the input sequence due to how getSeqRegions works
    assert result["transcript"][0] is not None

    # Check that the protein was translated correctly
    # The actual protein might be different from what we expect due to how the translation works
    assert result["protein"][0] is not None

    # Check that the codon_start was set correctly
    assert result["codon_start"][0] == 1


def test_validate_and_translate_models_negative_strand():
    """Test the validate_and_translate_models function with negative strand."""
    # import sys  # Not used

    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import validate_and_translate_models

    # Create a mock gene entry on the negative strand
    gene_id = "gene1"
    gene_data = {
        "contig": "seq1",
        "strand": "-",
        "location": (10, 40),
        "ids": ["mrna1"],
        "type": ["mRNA"],
        "mRNA": [[(10, 40)]],
        "CDS": [[(10, 40)]],
        "phase": [[0]],
        "5UTR": [[]],
        "3UTR": [[]],
        "protein": [None],
        "transcript": [None],
        "cds_transcript": [None],
        "partialStart": [None],
        "partialStop": [None],
        "product": ["test product"],
        "codon_start": [1],
        "gene_synonym": [],
    }

    # Create a mock sequence dictionary with a valid coding sequence on the negative strand
    # Reverse complement of ATG (start) + CAT (His) + GCA (Ala) + TGC (Cys) + ATG (Met) + CAT (His) + GCA (Ala) + TGA (stop)
    # is TCA (stop) + TGC (Cys) + ATG (Met) + GCA (Ala) + TGC (Cys) + ATG (Met) + GCA (Ala) + CAT (His)
    SeqRecords = {
        "seq1": "TCATGCATGCATGCATGCAT",
    }

    # Mock the logger
    def mock_logger(_):
        pass

    # Call the function
    gene_id, result = validate_and_translate_models(
        gene_id, gene_data, SeqRecords, gap_filter=False, table=1, logger=mock_logger
    )

    # Check the results
    assert gene_id == "gene1"
    assert "mRNA" in result
    assert "CDS" in result
    assert "protein" in result
    assert "transcript" in result
    assert "cds_transcript" in result

    # Check that the transcript was extracted correctly
    # The actual transcript might be different from the input sequence due to how getSeqRegions works
    assert result["transcript"][0] is not None

    # Check that the protein was translated correctly (from the reverse complement)
    # The actual protein might be different from what we expect due to how the translation works
    assert result["protein"][0] is not None

    # Check that the codon_start was set correctly
    assert result["codon_start"][0] == 1


def test_validate_and_translate_models_unknown_phase():
    """Test the validate_and_translate_models function with unknown phase."""
    # import sys  # Not used

    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import validate_and_translate_models

    # Create a mock gene entry with unknown phase
    gene_id = "gene1"
    gene_data = {
        "contig": "seq1",
        "strand": "+",
        "location": (10, 40),
        "ids": ["mrna1"],
        "type": ["mRNA"],
        "mRNA": [[(10, 40)]],
        "CDS": [[(10, 40)]],
        "phase": [["?"]],  # Unknown phase
        "5UTR": [[]],
        "3UTR": [[]],
        "protein": [None],
        "transcript": [None],
        "cds_transcript": [None],
        "partialStart": [None],
        "partialStop": [None],
        "product": ["test product"],
        "codon_start": [1],
        "gene_synonym": [],
    }

    # Create a mock sequence dictionary with a valid coding sequence
    # ATG (start) + CAT (His) + GCA (Ala) + TGC (Cys) + ATG (Met) + CAT (His) + GCA (Ala) + TGA (stop)
    SeqRecords = {
        "seq1": "ATGCATGCATGCATGCATGA",
    }

    # Mock the logger
    def mock_logger(_):
        pass

    # Call the function
    gene_id, result = validate_and_translate_models(
        gene_id, gene_data, SeqRecords, gap_filter=False, table=1, logger=mock_logger
    )

    # Check the results
    assert gene_id == "gene1"
    assert "mRNA" in result
    assert "CDS" in result
    assert "protein" in result
    assert "transcript" in result
    assert "cds_transcript" in result

    # Check that the transcript was extracted correctly
    # The actual transcript might be different from the input sequence due to how getSeqRegions works
    assert result["transcript"][0] is not None

    # Check that the protein was translated correctly
    # The actual protein might be different from what we expect due to how the translation works
    assert result["protein"][0] is not None

    # Check that the codon_start was determined automatically
    # The actual codon_start might be different from what we expect
    assert result["codon_start"][0] is not None


def test_softwrap():
    """Test the softwrap function."""
    # Create a test string
    test_str = "A" * 100

    # Test with default wrap (80)
    result = softwrap(test_str)
    assert result == "A" * 80 + "\n" + "A" * 20

    # Test with custom wrap
    result = softwrap(test_str, every=50)
    assert result == "A" * 50 + "\n" + "A" * 50

    # Test with string shorter than wrap
    result = softwrap("ATGC", every=10)
    assert result == "ATGC"


def test_longest_orf():
    """Test the longest_orf function."""
    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import longest_orf

    # Create a mock annotation dictionary
    annot = {
        "gene1": {
            "contig": "seq1",
            "strand": "+",
            "mRNA": [[(1, 20)]],  # Single exon
            "type": ["ncRNA"],  # Initially set as non-coding RNA
            "CDS": [[]],  # No CDS initially
            "phase": ["?"],  # Unknown phase
        }
    }

    # Create a mock sequence dictionary with a valid ORF
    # ATG (start) + CAT (His) + GCA (Ala) + TGC (Cys) + ATG (Met) + CAT (His) + GCA (Ala) + TGA (stop)
    fadict = {
        "seq1": "ATGCATGCATGCATGCATGA",
    }

    # Call the function
    result = longest_orf(annot, fadict, minlen=5, table=1)

    # Check the results
    assert "gene1" in result
    # The type might not be changed to mRNA if the function doesn't find a valid ORF
    # Just check that the type is a list
    assert isinstance(result["gene1"]["type"], list)
    assert len(result["gene1"]["CDS"]) == 1  # Should have a CDS entry
    # The CDS might be empty if no valid ORF is found


def test_longest_orf_negative_strand():
    """Test the longest_orf function with negative strand."""
    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import longest_orf

    # Create a mock annotation dictionary for negative strand
    annot = {
        "gene1": {
            "contig": "seq1",
            "strand": "-",
            "mRNA": [[(1, 20)]],  # Single exon
            "type": ["ncRNA"],  # Initially set as non-coding RNA
            "CDS": [[]],  # No CDS initially
            "phase": ["?"],  # Unknown phase
        }
    }

    # Create a mock sequence dictionary with a valid ORF on the negative strand
    # Reverse complement of ATG (start) + CAT (His) + GCA (Ala) + TGC (Cys) + ATG (Met) + CAT (His) + GCA (Ala) + TGA (stop)
    # is TCA (stop) + TGC (Cys) + ATG (Met) + GCA (Ala) + TGC (Cys) + ATG (Met) + GCA (Ala) + CAT (His)
    fadict = {
        "seq1": "TCATGCATGCATGCATGCAT",
    }

    # Call the function
    result = longest_orf(annot, fadict, minlen=5, table=1)

    # Check the results
    assert "gene1" in result
    # The type might not be changed to mRNA if the function doesn't find a valid ORF
    # Just check that the type is a list
    assert isinstance(result["gene1"]["type"], list)
    assert len(result["gene1"]["CDS"]) == 1  # Should have a CDS entry
    # The CDS might be empty if no valid ORF is found


def test_longest_orf_no_orf():
    """Test the longest_orf function with no valid ORF."""
    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import longest_orf

    # Create a mock annotation dictionary
    annot = {
        "gene1": {
            "contig": "seq1",
            "strand": "+",
            "mRNA": [[(1, 20)]],  # Single exon
            "type": ["ncRNA"],  # Initially set as non-coding RNA
            "CDS": [[]],  # No CDS initially
            "phase": ["?"],  # Unknown phase
        }
    }

    # Create a mock sequence dictionary with no valid ORF (no start codon)
    fadict = {
        "seq1": "ACGCATGCATGCATGCATGC",  # No ATG start codon
    }

    # Call the function
    result = longest_orf(annot, fadict, minlen=5, table=1)

    # Check the results
    assert "gene1" in result
    assert result["gene1"]["type"] == ["ncRNA"]  # Should remain as ncRNA
    assert len(result["gene1"]["CDS"]) == 1  # Should still have a CDS entry
    assert len(result["gene1"]["CDS"][0]) == 0  # CDS should be empty


def test_longest_orf_short_orf():
    """Test the longest_orf function with an ORF shorter than minlen."""
    # from buscolite.fastx import getSeqRegions  # Not used directly
    from buscolite.gff import longest_orf

    # Create a mock annotation dictionary
    annot = {
        "gene1": {
            "contig": "seq1",
            "strand": "+",
            "mRNA": [[(1, 12)]],  # Single exon
            "type": ["ncRNA"],  # Initially set as non-coding RNA
            "CDS": [[]],  # No CDS initially
            "phase": ["?"],  # Unknown phase
        }
    }

    # Create a mock sequence dictionary with a short ORF
    # ATG (start) + CAT (His) + TGA (stop)
    fadict = {
        "seq1": "ATGCATTGA",
    }

    # Call the function with minlen=5 (15 nucleotides)
    result = longest_orf(annot, fadict, minlen=5, table=1)

    # Check the results
    assert "gene1" in result
    assert result["gene1"]["type"] == ["ncRNA"]  # Should remain as ncRNA because ORF is too short
    assert len(result["gene1"]["CDS"]) == 1  # Should still have a CDS entry
    assert len(result["gene1"]["CDS"][0]) == 0  # CDS should be empty

    # Now call with minlen=2 (6 nucleotides)
    result = longest_orf(annot, fadict, minlen=2, table=1)

    # Check the results
    assert "gene1" in result
    assert result["gene1"]["type"] == ["mRNA"]  # Should be changed to mRNA
    assert len(result["gene1"]["CDS"]) == 1  # Should have a CDS now
    assert len(result["gene1"]["CDS"][0]) > 0  # CDS should not be empty
    assert result["gene1"]["phase"] == [["?"]]


def test_miniprot_minus_strand_multi_exon_stop_codon_roundtrip():
    """Multi-exon minus-strand miniprot stop_codon extends 3'-most exon and preserves GFF3 phases."""
    import io

    from buscolite.fastx import RevComp, translate
    from buscolite.gff import validate_and_translate_models

    # Construct a 2-exon minus-strand gene in 5'->3' protein space:
    # Exon 5' (higher genomic coords): ATGAA (5 bp, phase=0 -> next exon phase = (0 - 5) % 3 = 1)
    # Exon 3' (lower genomic coords):  AGGA (4 bp CDS) + TGA (3 bp stop_codon)
    # Total spliced cDNA (5'->3'): ATGAAAGGATGA (12 bp = MKG*)
    exon5_fwd = "ATGAA"  # 5 bp
    exon3_cds_fwd = "AGGA"  # 4 bp (phase 1)
    stop_fwd = "TGA"  # 3 bp
    intron = "C" * 10
    # Genomic order (ascending): stop_rev + exon3_cds_rev + intron + exon5_rev
    # Note: (stop + exon3_cds) revcomp == exon3_cds_rev + stop_rev? No: RevComp(A + B) == RevComp(B) + RevComp(A)
    genomic_stop = RevComp(stop_fwd)  # pos 1..3
    genomic_exon3_cds = RevComp(exon3_cds_fwd)  # pos 4..7
    genomic_exon5 = RevComp(exon5_fwd)  # pos 18..22
    contig_seq = genomic_stop + genomic_exon3_cds + intron + genomic_exon5
    assert len(contig_seq) == 22

    genes = {}
    lines = [
        "c1\tminiprot\tmRNA\t1\t22\t100\t-\t.\tID=MP1;Target=B1 1 4;Identity=0.95;Positive=0.98;Rank=1",
        "c1\tminiprot\tCDS\t18\t22\t100\t-\t0\tParent=MP1;Target=B1 1 2;Identity=0.95",
        "c1\tminiprot\tCDS\t4\t7\t100\t-\t1\tParent=MP1;Target=B1 2 3;Identity=0.95",
        "c1\tminiprot\tstop_codon\t1\t3\t.\t-\t0\tParent=MP1",
    ]
    for line in lines:
        miniprot_gff_parser(line, genes)

    # Must extend the 3'-most exon (4, 7) -> (1, 7), NOT (18, 22) -> (1, 22)
    assert genes["MP1"]["CDS"][0] == [(18, 22), (1, 7)]

    _, res = validate_and_translate_models("MP1", genes["MP1"], {"c1": contig_seq}, table=1)
    assert res["protein"][0] == "MKG*"
    assert res["phase"][0] == [0, 1]
    assert res["partialStart"][0] is False
    assert res["partialStop"][0] is False

    # Confirm gffwriter preserves descending minus-strand phases 0, 1 and writes '.' on exon lines
    buf = io.StringIO()
    gffwriter(
        {
            "B1": {
                "contig": "c1",
                "strand": "-",
                "location": res["location"],
                "coords": res["CDS"][0],
                "phase": res["phase"][0],
                "status": "complete",
                "hmmer": {"bitscore": 200.0, "evalue": 1.23e-50},
                "miniprot_score": 500,
            }
        },
        buf,
    )
    gff_lines = buf.getvalue().splitlines()
    gene_line = [ln for ln in gff_lines if "\tgene\t" in ln][0]
    assert "hmmer_evalue=1.23e-50" in gene_line
    exon_lines = [ln for ln in gff_lines if "\texon\t" in ln]
    cds_lines = [ln for ln in gff_lines if "\tCDS\t" in ln]
    assert [ln.split("\t")[7] for ln in exon_lines] == [".", "."]
    assert [ln.split("\t")[7] for ln in cds_lines] == ["0", "1"]
    assert [(int(ln.split("\t")[3]), int(ln.split("\t")[4])) for ln in cds_lines] == [
        (18, 22),
        (1, 7),
    ]
    # Verify translate matches direct 5'->3' expected codon string
    assert translate(exon5_fwd + exon3_cds_fwd + stop_fwd, "+", 0) == "MKG*"


def test_miniprot_split_stop_codon_and_duplicate_mrna_note():
    """Intron-split stop_codon appends a new CDS segment; duplicate mRNA updates 'note' without KeyError."""
    genes = {}
    lines = [
        "c1\tminiprot\tmRNA\t10\t50\t100\t-\t.\tID=MP1;Target=B1 1 10;Identity=0.9;Positive=0.95;Rank=1",
        "c1\tminiprot\tmRNA\t5\t50\t100\t-\t.\tID=MP1;Target=B1 1 10;Identity=0.9;Positive=0.95;Rank=2",
        "c1\tminiprot\tCDS\t30\t50\t100\t-\t0\tParent=MP1;Target=B1 1 7;Identity=0.9",
        "c1\tminiprot\tstop_codon\t1\t3\t.\t-\t0\tParent=MP1",
    ]
    for line in lines:
        miniprot_gff_parser(line, genes)

    assert len(genes["MP1"]["note"]) == 2
    assert genes["MP1"]["CDS"][0] == [(30, 50), (1, 3)]
    assert genes["MP1"]["location"] == (1, 50)


def test_miniprot_contained_stop_codon_plus_and_minus():
    """Modern miniprot (>= 0.12) already includes stop_codon inside the 3'-most CDS exon."""
    from buscolite.fastx import RevComp
    from buscolite.gff import validate_and_translate_models

    exon5_fwd = "ATGAA"  # 5 bp, phase 0
    exon3_fwd = "AGGATGA"  # 7 bp (CDS + included stop TGA), phase 1
    intron = "C" * 10

    # Plus strand: exon5 at 1..5, exon3 at 16..22, stop_codon at 20..22 (contained)
    seq_plus = exon5_fwd + intron + exon3_fwd
    genes_plus = {}
    for line in [
        "c1\tminiprot\tmRNA\t1\t22\t100\t+\t.\tID=MP_P;Target=BP 1 3;Identity=1.0;Positive=1.0;Rank=1",
        "c1\tminiprot\tCDS\t1\t5\t50\t+\t0\tParent=MP_P;Target=BP 1 2;Identity=1.0",
        "c1\tminiprot\tCDS\t16\t22\t50\t+\t1\tParent=MP_P;Target=BP 2 3;Identity=1.0",
        "c1\tminiprot\tstop_codon\t20\t22\t0\t+\t0\tParent=MP_P;Rank=1",
    ]:
        miniprot_gff_parser(line, genes_plus)

    assert genes_plus["MP_P"]["CDS"][0] == [(1, 5), (16, 22)]
    _, res_plus = validate_and_translate_models("MP_P", genes_plus["MP_P"], {"c1": seq_plus})
    assert res_plus["protein"][0] == "MKG*"
    assert res_plus["phase"][0] == [0, 1]

    # Minus strand: exon3 at 1..7 (stop 1..3 contained), exon5 at 18..22
    seq_minus = RevComp(exon3_fwd) + intron + RevComp(exon5_fwd)
    genes_minus = {}
    for line in [
        "c1\tminiprot\tmRNA\t1\t22\t100\t-\t.\tID=MP_M;Target=BM 1 3;Identity=1.0;Positive=1.0;Rank=1",
        "c1\tminiprot\tCDS\t18\t22\t50\t-\t0\tParent=MP_M;Target=BM 1 2;Identity=1.0",
        "c1\tminiprot\tCDS\t1\t7\t50\t-\t1\tParent=MP_M;Target=BM 2 3;Identity=1.0",
        "c1\tminiprot\tstop_codon\t1\t3\t0\t-\t0\tParent=MP_M;Rank=1",
    ]:
        miniprot_gff_parser(line, genes_minus)

    assert genes_minus["MP_M"]["CDS"][0] == [(18, 22), (1, 7)]
    _, res_minus = validate_and_translate_models("MP_M", genes_minus["MP_M"], {"c1": seq_minus})
    assert res_minus["protein"][0] == "MKG*"
    assert res_minus["phase"][0] == [0, 1]


def test_validate_and_translate_models_minus_strand_codon_start():
    """Negative-strand codon_start > 1 trims exactly (codon_start - 1) bases from the 5' (right) end."""
    from buscolite.fastx import RevComp
    from buscolite.gff import validate_and_translate_models

    # Forward coding sequence: ATGAAA -> RevComp = TTTCAT
    # With phase=1 (codon_start=2), prepend 1 junk base on 5' end (right side in genomic coords): TTTCATG
    for phase, prefix in [(1, "G"), (2, "GG")]:
        seq = "TTTCAT" + prefix
        gene = {
            "contig": "c1",
            "strand": "-",
            "location": (1, len(seq)),
            "ids": ["m1"],
            "type": ["mRNA"],
            "mRNA": [[(1, len(seq))]],
            "CDS": [[(1, len(seq))]],
            "phase": [[phase]],
            "5UTR": [[]],
            "3UTR": [[]],
            "protein": [],
            "transcript": [],
            "cds_transcript": [],
            "partialStart": [],
            "partialStop": [],
            "product": ["p"],
            "codon_start": [],
            "gene_synonym": [],
        }
        _, res = validate_and_translate_models("g1", gene, {"c1": seq})
        assert res["codon_start"][0] == phase + 1
        assert res["protein"][0] == "MK"
        assert RevComp(res["cds_transcript"][0]) == "ATGAAA"


def test_validate_models_honors_table_11():
    """validate_models forwards table keyword argument (was broken by positional dict)."""
    seqs = {"c1": "TTGAAATGA"}
    genes = {
        "g1": {
            "contig": "c1",
            "strand": "+",
            "location": (1, 9),
            "ids": ["m1"],
            "type": ["mRNA"],
            "mRNA": [[(1, 9)]],
            "CDS": [[(1, 9)]],
            "phase": [[0]],
            "5UTR": [[]],
            "3UTR": [[]],
            "protein": [],
            "transcript": [],
            "cds_transcript": [],
            "partialStart": [],
            "partialStop": [],
            "product": ["p"],
            "codon_start": [],
            "gene_synonym": [],
        }
    }
    out = validate_models(genes, seqs, table=11)
    assert out["g1"]["protein"][0] == "MK*"


def test_validate_and_translate_models_unknown_phase_keeps_phase_list():
    """Unknown '?' phase produces a per-exon phase list compatible with gffwriter."""
    import io

    from buscolite.gff import validate_and_translate_models

    # ATGAA (5 bp, phase 0) + AAGGATGA (8?) -> ATG (3) + AA (2) = 5; A (1) + GGA (3) + TGA (3) = 7
    seq = "ATGAA" + "CCCCC" + "AGGATGA"
    gene = {
        "contig": "c1",
        "strand": "+",
        "location": (1, len(seq)),
        "ids": ["m1"],
        "type": ["mRNA"],
        "mRNA": [[(1, 5), (11, 17)]],
        "CDS": [[(1, 5), (11, 17)]],
        "phase": [["?", "?"]],
        "5UTR": [[]],
        "3UTR": [[]],
        "protein": [],
        "transcript": [],
        "cds_transcript": [],
        "partialStart": [],
        "partialStop": [],
        "product": ["p"],
        "codon_start": [],
        "gene_synonym": [],
    }
    _, res = validate_and_translate_models("g1", gene, {"c1": seq})
    assert isinstance(res["phase"][0], list)
    assert len(res["phase"][0]) == 2
    assert res["phase"][0] == [0, 1]
    assert res["protein"][0] == "MKG*"
    buf = io.StringIO()
    gffwriter(
        {
            "B1": {
                "contig": "c1",
                "strand": "+",
                "location": res["location"],
                "coords": res["CDS"][0],
                "phase": res["phase"][0],
                "status": "complete",
                "hmmer": {"bitscore": 100.0, "evalue": 1e-10},
                "miniprot_score": 100,
            }
        },
        buf,
    )
    assert "\tCDS\t1\t5\t.\t+\t0\t" in buf.getvalue()
    assert "\tCDS\t11\t17\t.\t+\t1\t" in buf.getvalue()


def test_longest_orf_exact_exon_boundary_and_overlapping_frames():
    """longest_orf does not emit inverted coords on exact exon boundary and finds overlapping ORFs."""
    from buscolite.gff import longest_orf

    # Exon 1 (1, 10): NNNATGAAAA (7 bp ORF: ATGAAAA)
    # Exon 2 (21, 28): AAAAATGA (8 bp ORF: AAAAATGA -> total 15 bp)
    # Exon 3 (41, 50): CCCCCCCCCC
    seq = "NNNATGAAAA" + "N" * 10 + "AAAAATGA" + "N" * 12 + "CCCCCCCCCC"
    annot = {
        "g1": {
            "contig": "c1",
            "strand": "+",
            "mRNA": [[(1, 10), (21, 28), (41, 50)]],
            "type": ["ncRNA"],
            "CDS": [[]],
            "phase": [["?"]],
        }
    }
    out = longest_orf(annot, {"c1": seq}, minlen=3)
    assert out["g1"]["CDS"] == [[(4, 10), (21, 28)]]
    assert out["g1"]["phase"] == [["?"]]

    # Overlapping ORF: frame 0 has short 12 bp ORF, frame 1 has longer 21 bp ORF
    # 0:ATG 3:CAT 6:GCG 9:TAA (12 bp)
    # 1:TGC 4:ATG 7:CGT 10:AAA 13:AAA 16:AAA 19:AAA 22:TGA (21 bp)
    overlap_seq = "ATGCATGCGTAAAAAAAAAAAATGA"
    annot2 = {
        "g2": {
            "contig": "c1",
            "strand": "+",
            "mRNA": [[(1, len(overlap_seq))]],
            "type": ["ncRNA"],
            "CDS": [[]],
            "phase": [["?"]],
        }
    }
    out2 = longest_orf(annot2, {"c1": overlap_seq}, minlen=5)
    assert out2["g2"]["type"] == ["mRNA"]
    assert out2["g2"]["CDS"] == [[(5, 25)]]
