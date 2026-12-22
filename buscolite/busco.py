import concurrent.futures
import os
import shutil
import subprocess
import tempfile
import time

import pyfastx
import pyhmmer
from natsort import natsorted

from .__init__ import __version__
from .augustus import augustus_functional, augustus_version, proteinprofile
from .fastx import dict2stats, fasta2dict, getSeqRegions, softwrap, translate
from .log import startLogging
from .search import (
    hmmer_search_single,
    miniprot_prefilter,
    miniprot_version,
    pyhmmer_version,
    sum_hmm_len,
)
from .utilities import any_overlap, filter_low_scoring_matches, remove_duplicate_gene_matches


def load_config(lineage):
    """
    Load the BUSCO dataset configuration file.

    Parameters
    ----------
    lineage : str
        Path to the BUSCO lineage directory containing the dataset.cfg file

    Returns
    -------
    dict
        Dictionary containing the configuration parameters from dataset.cfg
    """
    config = {}
    with open(os.path.join(lineage, "dataset.cfg"), "r") as infile:
        for line in infile:
            stripped = line.strip()
            if not stripped or stripped.startswith("#") or "=" not in stripped:
                continue
            key, value = stripped.split("=", 1)
            config[key] = value
    return config


def load_cutoffs(lineage):
    """
    Load the BUSCO score and length cutoffs from the lineage directory.

    Parameters
    ----------
    lineage : str
        Path to the BUSCO lineage directory containing the cutoff files

    Returns
    -------
    dict
        Dictionary containing the score and length cutoffs for each BUSCO model
        Format: {busco_id: {"score": float, "sigma": float, "length": int, "median": float, "sMAD": float}}
    """
    cutoffs = {}
    with open(os.path.join(lineage, "scores_cutoff"), "r") as infile:
        for line in infile:
            stripped = line.rstrip()
            if not stripped:
                continue
            busco, score = stripped.split("\t")
            if busco not in cutoffs:
                cutoffs[busco] = {"score": float(score)}
            else:
                cutoffs[busco]["score"] = float(score)
    # this file is not there anymore in odb12
    length_cutoffs = os.path.join(lineage, "lengths_cutoff")
    if os.path.isfile(length_cutoffs):
        with open(length_cutoffs, "r") as infile:
            for line in infile:
                stripped = line.rstrip()
                if not stripped:
                    continue
                parts = stripped.split("\t")
                if len(parts) == 4:
                    busco, _, sigma, length = parts
                    if float(sigma) == 0.0:
                        sigma = 1
                    if busco not in cutoffs:
                        cutoffs[busco] = {
                            "sigma": float(sigma),
                            "length": int(float(length)),
                        }
                    else:
                        cutoffs[busco]["sigma"] = float(sigma)
                        cutoffs[busco]["length"] = int(float(length))
                elif len(parts) == 3:
                    busco, median, smad = parts
                    if busco not in cutoffs:
                        cutoffs[busco] = {
                            "median": float(median),
                            "sMAD": float(smad),
                        }
                    else:
                        cutoffs[busco]["median"] = float(median)
                        cutoffs[busco]["sMAD"] = float(smad)
    return cutoffs


def check_lineage(lineage):
    """
    Verify that the BUSCO lineage directory contains all required files and directories.

    Parameters
    ----------
    lineage : str
        Path to the BUSCO lineage directory

    Returns
    -------
    tuple
        (bool, str) - Boolean indicating if the lineage is valid, and an error message if not
    """
    lineage = os.path.abspath(lineage)
    if not os.path.isdir(lineage):
        return False, "{} is not a directory".format(lineage)
    dirs = ["prfl", "hmms"]
    files = [
        "ancestral",
        "ancestral_variants",
        "dataset.cfg",
        "scores_cutoff",
    ]
    for d in dirs:
        if not os.path.isdir(os.path.join(lineage, d)):
            return False, "{} directory was not found in {}".format(d, lineage)
    for f in files:
        if not os.path.isfile(os.path.join(lineage, f)):
            return False, "{} file is missing from {}".format(f, lineage)
    return True, ""


def _save_augustus_debug(fasta_path, err, busco_name):
    """
    Persist the augustus input fasta, command line, return code and stderr to a
    unique directory so failures (SIGILL, SIGSEGV, non-zero exits) can be
    reproduced outside buscolite.

    Returns the absolute path to the debug directory.
    """
    root = os.path.join(tempfile.gettempdir(), "buscolite_debug")
    os.makedirs(root, exist_ok=True)
    prefix = "{}_{}_{}_".format(busco_name, os.getpid(), int(time.time() * 1000))
    debug_dir = tempfile.mkdtemp(prefix=prefix, dir=root)
    try:
        shutil.copyfile(fasta_path, os.path.join(debug_dir, "input.fasta"))
    except OSError:
        pass
    cmd = getattr(err, "cmd", None) or []
    with open(os.path.join(debug_dir, "cmd.txt"), "w") as f:
        for arg in cmd:
            f.write("{}\n".format(arg))
    with open(os.path.join(debug_dir, "returncode.txt"), "w") as f:
        f.write("{}\n".format(getattr(err, "returncode", "")))
    stderr_text = getattr(err, "stderr", None) or ""
    with open(os.path.join(debug_dir, "stderr.txt"), "w") as f:
        f.write(stderr_text)
    return debug_dir


def classify_match_status(busco_name, hmm_len, qlen, tlen, cutoffs):
    """
    Classify a match as complete, very_large, or fragmented.
    """
    model_cutoffs = cutoffs.get(busco_name, {})

    # ODB12.2: has median and sMAD keys
    if "median" in model_cutoffs and "sMAD" in model_cutoffs:
        median = model_cutoffs["median"]
        smad = model_cutoffs["sMAD"]
        margin = min(0.25 * median, 2.0 * smad)
        # Use target/sequence length (tlen) for ODB12.2 bounds check
        size = tlen if tlen is not None else hmm_len
        lower_bound = min(0.9 * median, median - margin, 0.8 * qlen)
        upper_bound = 1.5 * median
        if lower_bound <= size <= upper_bound:
            return "complete"
        elif size > upper_bound:
            return "very_large"
        else:
            return "fragmented"

    # ODB10: has length and sigma keys
    elif "length" in model_cutoffs and "sigma" in model_cutoffs:
        length = model_cutoffs["length"]
        sigma = model_cutoffs["sigma"]
        # Use hmm_len for ODB10 bounds check
        size = hmm_len
        zeta = (length - size) / sigma
        if -2 <= zeta <= 2:
            return "complete"
        elif zeta < -2:
            return "very_large"
        else:
            return "fragmented"

    # ODB12: no lengths_cutoff file, so only score cutoff is present
    else:
        # Use hmm_len for ODB12 bounds check
        size = hmm_len
        if size >= 0.8 * qlen:
            return "complete"
        else:
            return "fragmented"


def is_match_complete(busco_name, hmm_len, qlen, cutoffs, tlen=None):
    """
    Determine if a match is complete.
    """
    return classify_match_status(busco_name, hmm_len, qlen, tlen, cutoffs) == "complete"


def predict_and_validate(
    fadict,
    contig,
    prfl,
    cutoffs,
    species,
    start,
    end,
    strand,
    configpath,
    blast_score,
):
    """
    Predict and validate protein coding regions using Augustus and HMMER.

    Args:
        fadict (dict): Dictionary containing contig sequences.
        contig (str): Name of the contig.
        prfl (str): Path to the protein profile file.
        cutoffs (dict): Dictionary of cutoff scores for each protein.
        species (str): Species name for Augustus prediction.
        start (int): Start position of the region.
        end (int): End position of the region.
        strand (str): Strand of the region ('+' or '-') for prediction.
        configpath (str): Path to the configuration file for Augustus.
        blast_score (float): BLAST score threshold for validation.

    Returns:
        tuple: A tuple containing the BUSCO name and the final prediction dictionary if a valid prediction is found, otherwise False.
    """
    busco_name = os.path.basename(prfl).split(".")[0]
    # augustus no longer accepts fasta from stdin, so write tempfile; use
    # delete=False so that on subprocess failure we can copy the input into a
    # debug directory for post-mortem analysis before cleaning up.
    t_fasta = tempfile.NamedTemporaryFile(suffix=".fasta", delete=False)
    t_fasta.close()
    try:
        with open(t_fasta.name, "w") as f:
            f.write(">{}\n{}\n".format(contig, fadict[contig][start:end]))
        try:
            aug_preds = proteinprofile(
                t_fasta.name,
                prfl,
                species=species,
                start=start,
                end=end,
                strand=strand,
                configpath=configpath,
            )
        except subprocess.CalledProcessError as e:
            # POSIX: signal-terminated children have negative returncodes (e.g.
            # -4 SIGILL, -11 SIGSEGV). Those are real crashes — preserve debug
            # artifacts and re-raise so the caller can log and skip.
            # A positive returncode (e.g. rc=1 "No feasible path found in HMM")
            # is augustus exiting normally with "no gene found in this region"
            # — treat it as a silent no-hit to avoid spamming the log and
            # $TMPDIR with one entry per missed region.
            if e.returncode is not None and e.returncode < 0:
                debug_dir = _save_augustus_debug(t_fasta.name, e, busco_name)
                e.buscolite_debug_dir = debug_dir
                raise
            return False
    finally:
        try:
            os.unlink(t_fasta.name)
        except OSError:
            pass
    if len(aug_preds) > 0:
        hmmfile = os.path.join(
            os.path.dirname(os.path.dirname(prfl)), "hmms", "{}.hmm".format(busco_name)
        )
        for k, v in aug_preds.items():
            transcript = getSeqRegions(fadict, v["contig"], v["coords"])
            if v["strand"] == "+":
                protein = translate(transcript, v["strand"], v["phase"][0])
            else:
                protein = translate(transcript, v["strand"], v["phase"][-1])
            if protein.startswith("M") and protein.endswith("*"):
                status = "complete"
            else:
                status = "fragmented"
            # now we can check via hmmer
            hmm_result = hmmer_search_single(hmmfile, protein.rstrip("*"))
            if len(hmm_result) > 0:
                if hmm_result[0]["bitscore"] > cutoffs[busco_name]["score"]:
                    hmm_len = hmm_result[0]["hmm_len"]
                    qlen = hmm_result[0]["qlen"]
                    if status == "complete":
                        if classify_match_status(
                            busco_name, hmm_len, qlen, len(protein.rstrip("*")), cutoffs
                        ) not in ("complete", "very_large"):
                            status = "fragmented"
                    final = {
                        "contig": v["contig"],
                        "strand": v["strand"],
                        "location": v["location"],
                        "coords": v["coords"],
                        "phase": v["phase"],
                        "transcript": transcript,
                        "translation": protein,
                        "status": status,
                        "hmmer": hmm_result[0],
                        "miniprot_score": blast_score,
                    }
                    return (busco_name, final)
    return False


def process_busco_jobs(busco_id, job_list, seq_records, cutoffs, species, logger):
    """
    Process all jobs for a single BUSCO in priority order. Returns early if a
    complete model is found. A subprocess failure (e.g. augustus dying with
    SIGILL) is logged and skipped so the rest of the run can proceed.

    Returns:
        tuple: (busco_id, results_list, jobs_submitted, jobs_skipped)
    """
    results = []
    jobs_submitted = 0
    jobs_skipped = 0

    for idx, job in enumerate(job_list):
        jobs_submitted += 1
        try:
            result = predict_and_validate(
                seq_records,
                job["contig"],
                job["prfl"],
                cutoffs,
                species,
                job["start"],
                job["end"],
                job["strand"],
                False,
                job["score"],
            )
        except subprocess.CalledProcessError as e:
            debug_dir = getattr(e, "buscolite_debug_dir", None)
            logger.warning(
                "augustus failed for BUSCO {} on {}:{}-{} ({}) rc={} — skipping. debug_dir={}".format(
                    busco_id,
                    job["contig"],
                    job["start"],
                    job["end"],
                    job["strand"],
                    e.returncode,
                    debug_dir,
                )
            )
            continue
        except Exception as e:
            logger.warning(
                "unexpected error for BUSCO {} on {}:{}-{} ({}): {} — skipping".format(
                    busco_id,
                    job["contig"],
                    job["start"],
                    job["end"],
                    job["strand"],
                    e,
                )
            )
            continue

        if isinstance(result, tuple):
            b, res = result
            results.append(res)

            if res.get("status") == "complete":
                remaining_jobs = len(job_list) - (idx + 1)
                jobs_skipped = remaining_jobs
                break

    return (busco_id, results, jobs_submitted, jobs_skipped)


def runbusco(
    input,
    lineage,
    mode="genome",
    species="anidulans",
    cpus=1,
    offset=2000,
    verbosity=3,
    logger=False,
    check_augustus=True,
):
    """
    Run BUSCO analysis on genome or protein sequences.

    Parameters:
    - input (str): Path to the input genome or protein sequences.
    - lineage (str): Path to the BUSCO lineage directory.
    - mode (str, optional): Analysis mode, either 'genome' or 'proteins'. Defaults to 'genome'.
    - species (str, optional): Species name for Augustus prediction. Defaults to 'anidulans'.
    - cpus (int, optional): Number of CPUs to use. Defaults to 1.
    - offset (int, optional): Offset value for sequence extraction. Defaults to 2000.
    - verbosity (int, optional): Level of verbosity for logging. Defaults to 3.
    - logger (bool or logger object, optional): Custom logger object. Defaults to False.
    - check_augustus (bool, optional): Flag to check Augustus functionality. Defaults to True.

    Returns:
    - b_final (dict): Final BUSCO results.
    - missing (list): List of BUSCOs not found.
    - stats (dict): Statistics of BUSCO analysis.
    - Config (dict): Parsed configuration details.
    """
    if not logger:
        logger = startLogging()
    # check that the lineage path/files all present
    check, msg = check_lineage(lineage)
    if not check:
        logger.error("Error: {}".format(msg))
        raise SystemExit(1)

    # parse the configs and cutoffs
    Config = load_config(lineage)
    CutOffs = load_cutoffs(lineage)

    if mode not in ("genome", "proteins"):
        raise ValueError("Invalid mode {!r}; expected 'genome' or 'proteins'".format(mode))

    if mode == "genome":
        # check augustus functionality
        aug_version = augustus_version()
        if verbosity >= 2:
            logger.info(
                "BUSCOlite v{}; Augustus v{}; miniprot v{}; pyhmmer v{}; pyfastx v{}".format(
                    __version__,
                    aug_version,
                    miniprot_version(),
                    pyhmmer_version(),
                    pyfastx.__version__,
                )
            )
        if check_augustus:
            if not augustus_functional():
                logger.error(
                    "Augustus PPX (--proteinprofile) self-test failed; see stderr above for details. Common causes: augustus missing or broken, augustus compiled without --enable-proteinprofile, or a CPU/binary mismatch (e.g. linux/amd64 bioconda build under Rosetta 2)."
                )
                raise SystemExit(1)
        if verbosity >= 1:
            logger.info("{} lineage contains {} BUSCO models".format(Config["name"], len(CutOffs)))

        # load genome into dictionary
        seq_records = fasta2dict(input)
        fa_stats = dict2stats(seq_records)
        if verbosity >= 2:
            logger.info(
                "Input genome is {} MB and {} contigs".format(
                    round(fa_stats["size"] / 1e6, 2), fa_stats["n"]
                )
            )

        # run miniprot filter from ancestral proteins + variants (combined for efficiency)
        # We need to track which hits come from ancestral vs variants for prioritization
        # Priority order: ancestral complete > ancestral incomplete > variant incomplete

        # First, run miniprot on ancestral sequences
        ancestral = os.path.join(lineage, "ancestral")
        if verbosity >= 1:
            logger.info("Prefiltering predictions using miniprot of ancestral sequences")
        complete_ancestral, coords_ancestral, _ = miniprot_prefilter(
            input, ancestral, CutOffs, cpus=cpus, buscodb=lineage, seq_records=seq_records
        )

        # Tag ancestral coords with priority=1 (highest)
        for busco_id in coords_ancestral:
            for region in coords_ancestral[busco_id]:
                region["priority"] = 1
                region["source"] = "ancestral"

        # Second, run miniprot on ancestral_variants for BUSCOs not yet complete
        ancestral_variants = os.path.join(lineage, "ancestral_variants")
        complete_variants = {}
        coords_variants = {}

        if os.path.isfile(ancestral_variants):
            # Only search for BUSCOs not already complete from ancestral
            missing = {b for b in CutOffs.keys() if b not in complete_ancestral}

            if len(missing) > 0:
                # Create filtered variants file with only missing BUSCOs
                filt_variants = tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False)
                try:
                    avariants = fasta2dict(ancestral_variants, full_header=True)
                    seen = set()
                    for title, seq in avariants.items():
                        # Parse the BUSCO ID from the variant header
                        try:
                            busco_id, variant_num = title.split(" ")
                        except ValueError:
                            if "_" in title:
                                busco_id, variant_num = title.rsplit("_", 1)
                            else:
                                busco_id = title
                                variant_num = "0"
                        if busco_id in missing:
                            seen.add(busco_id)
                            # Write with normalized header
                            filt_variants.write(
                                ">{} {}\n{}\n".format(busco_id, variant_num, softwrap(seq))
                            )
                    filt_variants.close()

                    if verbosity >= 2:
                        logger.info(
                            "Trying ancestral variants for {} BUSCOs not complete from ancestral".format(
                                len(seen)
                            )
                        )

                    complete_variants, coords_variants, _ = miniprot_prefilter(
                        input,
                        filt_variants.name,
                        CutOffs,
                        cpus=cpus,
                        buscodb=lineage,
                        seq_records=seq_records,
                    )
                finally:
                    filt_variants.close()
                    try:
                        os.unlink(filt_variants.name)
                    except OSError:
                        pass

                # Tag variant coords with priority=2 (lower than ancestral)
                for busco_id in coords_variants:
                    for region in coords_variants[busco_id]:
                        region["priority"] = 2
                        region["source"] = "ancestral_variants"

        # Combine complete models from both sources
        complete = complete_ancestral.copy()
        for busco_id, models in complete_variants.items():
            if busco_id not in complete:
                complete[busco_id] = models
            else:
                complete[busco_id].extend(models)

        # Combine coords, deduplicating variant loci that overlap ancestral loci,
        # and sorting by (priority, -score) so highest-scoring hits run first per tier
        coords = {}
        for busco_id in set(list(coords_ancestral.keys()) + list(coords_variants.keys())):
            anc_regions = list(coords_ancestral.get(busco_id, []))
            merged_regions = list(anc_regions)
            for region in coords_variants.get(busco_id, []):
                same_contig_anc = [
                    a["coords"] for a in anc_regions if a["contig"] == region["contig"]
                ]
                if not any_overlap(region["coords"], same_contig_anc):
                    merged_regions.append(region)
            merged_regions.sort(key=lambda x: (x["priority"], -x["score"]))
            coords[busco_id] = merged_regions

        njobs = sum(len(v) for v in coords.values())

        if verbosity >= 1:
            logger.info(
                "Found {} complete models from miniprot, now launching {} augustus/pyhmmer [species={}] jobs for {} BUSCO models".format(
                    len(complete), njobs, species, len(coords)
                )
            )

        # run busco analysis using threadpool with early exit optimization
        # Process multiple BUSCOs in parallel, each with its own early exit logic
        if len(complete) > 0:
            b_results = complete
        else:
            b_results = {}

        # Track which BUSCOs are already complete from miniprot
        found_complete = set(complete.keys())

        # Group jobs by BUSCO ID and priority for early exit
        jobs_by_busco = {}
        for k, v in coords.items():
            busco_prlf = os.path.join(lineage, "prfl", "{}.prfl".format(k))
            if not os.path.isfile(busco_prlf):
                continue
            jobs_by_busco[k] = []
            for i in v:
                contig = i["contig"]
                start = i["coords"][0] - offset
                if start < 0:
                    start = 0
                end = i["coords"][1] + offset
                if end > len(seq_records[contig]):
                    end = len(seq_records[contig])
                if i["strand"] == "+":
                    aug_strand = "forward"
                elif i["strand"] == "-":
                    aug_strand = "reverse"
                else:
                    aug_strand = "both"
                jobs_by_busco[k].append(
                    {
                        "contig": contig,
                        "prfl": busco_prlf,
                        "start": start,
                        "end": end,
                        "strand": aug_strand,
                        "score": i["score"],
                        "priority": i["priority"],
                    }
                )

        # Submit one task per BUSCO (each task processes multiple jobs with early exit)
        # This allows parallel processing across BUSCOs while maintaining early exit within each
        total_jobs_submitted = 0
        total_jobs_skipped = 0
        futures = []

        with concurrent.futures.ThreadPoolExecutor(max_workers=cpus) as executor:
            for busco_id, job_list in jobs_by_busco.items():
                # Skip if already complete from miniprot
                if busco_id in found_complete:
                    total_jobs_skipped += len(job_list)
                    continue

                # Submit this BUSCO's job processor to the executor
                future = executor.submit(
                    process_busco_jobs,
                    busco_id,
                    job_list,
                    seq_records,
                    CutOffs,
                    species,
                    logger,
                )
                futures.append(future)

            # Collect results as they complete
            for future in concurrent.futures.as_completed(futures):
                busco_id, results, jobs_submitted, jobs_skipped = future.result()
                total_jobs_submitted += jobs_submitted
                total_jobs_skipped += jobs_skipped

                # Add results to b_results
                if busco_id not in b_results:
                    b_results[busco_id] = results
                else:
                    b_results[busco_id].extend(results)

        if verbosity >= 2:
            logger.info(
                "Augustus completed: {} jobs submitted, {} jobs skipped via early exit".format(
                    total_jobs_submitted, total_jobs_skipped
                )
            )

        # Apply BUSCO v6-style filtering
        # NOTE: In genome mode, we skip the duplicate gene filter because:
        # 1. We already handle overlapping genes later (line 584)
        # 2. Using gene span for duplicate detection is too strict - different BUSCOs
        #    can legitimately predict overlapping genes
        # 3. BUSCO v6 uses exon-level overlap checking, which is more sophisticated
        if verbosity >= 2:
            logger.info(
                "Found {} matches from Augustus/HMMER".format(
                    sum(len(v) for v in b_results.values())
                )
            )

        # Step 2: Remove matches scoring less than 85% of top bitscore for each BUSCO
        # NOTE: Temporarily disabled - this filter may be too aggressive for genome mode
        # TODO: Investigate if BUSCO v6 actually applies this in genome mode with Augustus
        # For genome mode, the bitscore is in the nested 'hmmer' dict
        # Keep reference to original matches before flattening
        # b_results_original = {}
        # b_results_for_filter = {}
        # for busco_id, matches in b_results.items():
        #     b_results_original[busco_id] = matches  # Keep original
        #     b_results_for_filter[busco_id] = []
        #     for match in matches:
        #         # Create a flattened version for filtering
        #         flat_match = match.copy()
        #         if "hmmer" in match:
        #             flat_match["bitscore"] = match["hmmer"]["bitscore"]
        #         b_results_for_filter[busco_id].append(flat_match)

        # filtered = filter_low_scoring_matches(b_results_for_filter, threshold=0.85)

        # # Map back to original structure
        # b_results = {}
        # for busco_id, matches in filtered.items():
        #     b_results[busco_id] = []
        #     for match in matches:
        #         # Find the corresponding original match using object identity
        #         # The filtered matches are the same objects from b_results_for_filter
        #         for i, flat_match in enumerate(b_results_for_filter[busco_id]):
        #             if flat_match is match:
        #                 # Use the original match from b_results_original
        #                 b_results[busco_id].append(b_results_original[busco_id][i])
        #                 break

        # matches_after_85_filter = sum(len(v) for v in b_results.values())
        # if verbosity >= 2:
        #     logger.info(
        #         "After 85% bitscore filter: {} matches remain ({} removed)".format(
        #             matches_after_85_filter, matches_after_dup_filter - matches_after_85_filter
        #         )
        #     )

        # finally loop through results, classify and reorganize
        b_final = {}
        missing = []
        for b in CutOffs.keys():
            # Count as missing if not in results OR if results list is empty (filtered out)
            if b not in b_results or len(b_results[b]) == 0:
                missing.append(b)
        stats = {
            "total": len(CutOffs),
            "single-copy": 0,
            "fragmented": 0,
            "duplicated": 0,
            "missing": len(missing),
        }
        for k, v in natsorted(b_results.items()):
            # Skip empty lists (can happen after filtering)
            if len(v) == 0:
                continue
            elif len(v) > 1:  # duplicate processing here, overlapping regions are not duplicates
                dp = []
                for i, x in enumerate(
                    sorted(v, key=lambda y: y["hmmer"]["bitscore"], reverse=True)
                ):
                    # if first item in list then highest score
                    if i == 0:
                        dp.append(x)
                    else:
                        same_contig_locs = [a["location"] for a in dp if a["contig"] == x["contig"]]
                        if not any_overlap(x["location"], same_contig_locs):
                            dp.append(x)
                # these are actually duplicated
                if len(dp) > 1:
                    for y, z in enumerate(dp):
                        z["status"] = "duplicated"
                        if y > 0:
                            name = "{}_{}".format(k, y)
                        else:
                            name = k
                            stats["duplicated"] += 1
                        b_final[name] = z
                elif len(dp) == 1:
                    if dp[0]["status"] == "fragmented":
                        stats["fragmented"] += 1
                    else:
                        stats["single-copy"] += 1
                    b_final[k] = dp[0]
                # else: dp is empty, skip this BUSCO
            else:  # len(v) == 1
                if v[0]["status"] == "fragmented":
                    stats["fragmented"] += 1
                else:
                    stats["single-copy"] += 1
                b_final[k] = v[0]
        return b_final, missing, stats, Config

    elif mode == "proteins":
        if verbosity >= 2:
            logger.info("BUSCOlite v{}; pyhmmer v{}".format(__version__, pyhmmer.__version__))
        if verbosity >= 1:
            logger.info("{} lineage contains {} BUSCO models".format(Config["name"], len(CutOffs)))
        # load proteome into easel digitized sequence block once (also derives lengths)
        alphabet = pyhmmer.easel.Alphabet.amino()
        with pyhmmer.easel.SequenceFile(input, digital=True, alphabet=alphabet) as seq_file:
            sequences = list(seq_file)
        falengths = {seq.name: len(seq) for seq in sequences}
        seq_block = pyhmmer.easel.DigitalSequenceBlock(alphabet, sequences)
        if verbosity >= 1:
            logger.info("Loaded {} protein sequences from {}".format(len(sequences), input))
        # Load all HMMs and execute a single batched pyhmmer search to avoid thread oversubscription
        hmm_dir = os.path.join(lineage, "hmms")
        stems = []
        hmms = []
        for f in sorted(os.listdir(hmm_dir)):
            if f.endswith(".hmm"):
                hmmfile = os.path.join(hmm_dir, f)
                with pyhmmer.plan7.HMMFile(hmmfile) as hmm_file:
                    hmm = next(hmm_file)
                stems.append(f[:-4])
                hmms.append(hmm)
        # process batched results (pyhmmer yields TopHits in query order)
        # danger with odb12, the hmm name does not match the file name in scores_cutoffs
        b_results = {}
        for stem, hmm, top_hits in zip(stems, hmms, pyhmmer.hmmsearch(hmms, seq_block, cpus=cpus)):
            for hit in top_hits:
                if not hit.included or hit.best_domain is None:
                    continue
                cog = hit.best_domain.alignment.hmm_name
                if stem in CutOffs:
                    modelName = stem
                elif cog in CutOffs:
                    modelName = cog
                else:
                    continue
                if hit.score <= CutOffs[modelName]["score"]:
                    continue
                domains = []
                included_domains = list(hit.domains.included)
                dom_iter = included_domains if included_domains else hit.domains
                for h in dom_iter:
                    domains.append(
                        {
                            "hmm_from": h.alignment.hmm_from,
                            "hmm_to": h.alignment.hmm_to,
                            "env_from": h.env_from,
                            "env_to": h.env_to,
                            "score": h.score,
                        }
                    )
                hmm_len = sum_hmm_len([(d["hmm_from"], d["hmm_to"]) for d in domains])
                hit_dict = {
                    "name": cog,
                    "hit": hit.name,
                    "bitscore": hit.score,
                    "evalue": hit.evalue,
                    "domains": domains,
                    "hmm_len": hmm_len,
                    "qlen": hmm.M,
                }
                b_results.setdefault(modelName, []).append(hit_dict)

        # Apply BUSCO v6-style filtering
        # Step 1: Classify matches into complete, very_large, fragmented
        for busco_id, matches in b_results.items():
            for x in matches:
                x["tlen"] = falengths[x["hit"]]
                x["status"] = classify_match_status(
                    busco_id, x["hmm_len"], x["qlen"], x["tlen"], CutOffs
                )

        # Split into tiers
        is_complete = {}
        is_very_large = {}
        is_fragment = {}
        for busco_id, matches in b_results.items():
            for x in matches:
                if x["status"] == "complete":
                    is_complete.setdefault(busco_id, []).append(x)
                elif x["status"] == "very_large":
                    is_very_large.setdefault(busco_id, []).append(x)
                else:
                    is_fragment.setdefault(busco_id, []).append(x)

        # Step 2: Tier-based cross-tier duplicate removal
        used_genes = set()
        for busco_id, matches in is_complete.items():
            for x in matches:
                used_genes.add(x["hit"])

        for busco_id in list(is_very_large.keys()):
            is_very_large[busco_id] = [
                x for x in is_very_large[busco_id] if x["hit"] not in used_genes
            ]
            if not is_very_large[busco_id]:
                del is_very_large[busco_id]

        for busco_id, matches in is_very_large.items():
            for x in matches:
                used_genes.add(x["hit"])

        for busco_id in list(is_fragment.keys()):
            is_fragment[busco_id] = [x for x in is_fragment[busco_id] if x["hit"] not in used_genes]
            if not is_fragment[busco_id]:
                del is_fragment[busco_id]

        # Step 3: Within-tier duplicate removal
        is_complete = remove_duplicate_gene_matches(is_complete, score_key="bitscore")
        is_very_large = remove_duplicate_gene_matches(is_very_large, score_key="bitscore")
        is_fragment = remove_duplicate_gene_matches(is_fragment, score_key="bitscore")

        # Step 4: Apply 85% bitscore filter to each tier
        is_complete = filter_low_scoring_matches(is_complete, threshold=0.85)
        is_very_large = filter_low_scoring_matches(is_very_large, threshold=0.85)
        is_fragment = filter_low_scoring_matches(is_fragment, threshold=0.85)

        # Consolidate results prioritizing complete/very_large over fragments
        b_results = {}
        all_buscos = set(is_complete.keys()) | set(is_very_large.keys()) | set(is_fragment.keys())
        for busco_id in all_buscos:
            if busco_id in is_complete or busco_id in is_very_large:
                matches = is_complete.get(busco_id, []) + is_very_large.get(busco_id, [])
                for x in matches:
                    x["status"] = "complete"
                b_results[busco_id] = matches
            else:
                fragments = is_fragment.get(busco_id, [])
                if fragments:
                    best_fragment = max(fragments, key=lambda x: x["bitscore"])
                    best_fragment["status"] = "fragmented"
                    b_results[busco_id] = [best_fragment]

        if verbosity >= 2:
            logger.info(
                "After filtering: {} matches remain".format(sum(len(v) for v in b_results.values()))
            )

        b_final = {}
        missing = []
        for b in CutOffs.keys():
            if b not in b_results:
                missing.append(b)
        stats = {
            "total": len(CutOffs),
            "single-copy": 0,
            "fragmented": 0,
            "duplicated": 0,
            "missing": len(missing),
        }
        for k, v in natsorted(b_results.items()):
            if len(v) > 1:  # duplicates
                for i, x in enumerate(sorted(v, key=lambda y: y["bitscore"], reverse=True)):
                    x["status"] = "duplicated"
                    x["length"] = falengths[x["hit"]]
                    if i > 0:
                        name = "{}_{}".format(k, i)
                    else:
                        name = k
                        stats["duplicated"] += 1
                    b_final[name] = x
            else:
                x = v[0]
                x["length"] = falengths[x["hit"]]
                if x["status"] == "fragmented":
                    stats["fragmented"] += 1
                else:
                    stats["single-copy"] += 1
                b_final[k] = x

        return b_final, missing, stats, Config
