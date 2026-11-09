#!/usr/bin/env python3
#
# MEIsensor subfamily and activity annotation (part of --annotate).
#
# The 3' end of each caller-reported inserted sequence is aligned with BLASTN
# against Dfam subfamily consensus sequences of the L1, Alu and SVA families
# (L1HS and L1PA2-L1PA17 3'-end entries; AluJ/AluS/AluY subfamilies; SVA A-D
# and E/F). The best-scoring subfamily is assigned together with the bit-score
# margin to the second-best hit; events with negligible margins or too-short
# alignments are left unresolved. For LINE1 insertions the diagnostic triplet
# of the L1.3 3' UTR (L1PA2_3end positions 796-798, i.e. L1.3 5930-5932;
# GAG = L1PA2-like, ACG = L1HS-like) is inspected for concordance whenever
# covered by the alignment. Subfamilies were grouped as currently active/young
# (AluY*, L1HS, SVA E/F) or evolutionarily older (AluS, AluJ, L1PA*, SVA A-D).
#
# Method ported from the MEI_signal_analysis subfamily reappraisal pipeline
# (scripts/classify_mei_subfamilies.py); BLASTN parameters:
#   task=blastn word_size=7 dust=no soft_masking=false evalue=1e-5
#   max_target_seqs=64 max_hsps=10
#

import json
import logging
import os
import shutil
import subprocess
import sys

log = logging.getLogger('MEIsensor.subfamily')

BLAST_OUTFMT = ("6 qseqid sseqid pident length qstart qend sstart send evalue bitscore "
                "qlen slen qseq sseq")
BLAST_PARAMS = ["-task", "blastn", "-word_size", "7", "-dust", "no",
                "-soft_masking", "false", "-evalue", "1e-5",
                "-max_target_seqs", "64", "-max_hsps", "10"]

DIAG_COORDS = (796, 797, 798)  # 1-based on L1PA2_3end == L1.3 3'UTR 5930-5932
MIN_ALIGNED = {"L1": 100, "Alu": 50, "SVA": 100}

INFO_HEADER_LINES = [
    'INFO=<ID=SUBFAM,Number=1,Type=String,Description="Best-scoring Dfam subfamily consensus for the '
    'inserted sequence 3\' end (BLASTN; L1 subfamilies use the Dfam 3\'-end entries)">',
    'INFO=<ID=SUBFAM_2ND,Number=1,Type=String,Description="Second-best subfamily hit">',
    'INFO=<ID=SUBFAM_DELTA,Number=1,Type=Float,Description="Bit-score margin between the best and '
    'second-best subfamily hits">',
    'INFO=<ID=SUBFAM_CONF,Number=1,Type=String,Description="Assignment confidence: high_margin, '
    'moderate_margin, low_margin or unresolved">',
    'INFO=<ID=SUBFAM_AGE,Number=1,Type=String,Description="Subfamily activity group: young '
    '(AluY*, L1HS, SVA E/F) or older (AluS, AluJ, L1PA*, SVA A-D)">',
    'INFO=<ID=L1_DIAG,Number=1,Type=String,Description="Triplet observed at the L1.3 3\'UTR diagnostic '
    'site (L1PA2_3end 796-798 = L1.3 5930-5932), when covered by the alignment">',
    'INFO=<ID=L1_DIAG_CLASS,Number=1,Type=String,Description="L1HS-like_ACG, L1PA2-like_GAG, '
    'other_triplet or not_covered">',
    'INFO=<ID=L1_DIAG_CONC,Number=1,Type=String,Description="Whether the observed diagnostic triplet is '
    'concordant with the best subfamily\'s expected triplet (true/false)">',
]

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _reverse_complement(sequence):
    return sequence.translate(_RC)[::-1]


def _intervals_overlap(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def _family_from_call_id(call_id):
    uid = call_id.upper()
    if "ALU" in uid:
        return "Alu"
    if "LINE1" in uid or "L1" in uid:
        return "L1"
    if "SVA" in uid:
        return "SVA"
    return None


def _aggregate_hsps(hsps):
    """Combine non-overlapping HSPs of one subject, best bitscore first (as in
    the MEI_signal_analysis pipeline)."""
    selected = []
    for hsp in sorted(hsps, key=lambda row: row["bitscore"], reverse=True):
        interval = (min(hsp["qstart"], hsp["qend"]), max(hsp["qstart"], hsp["qend"]))
        if any(_intervals_overlap(interval, old) for old, _ in selected):
            continue
        selected.append((interval, hsp))
    if not selected:
        return None
    total_length = sum(h["length"] for _, h in selected)
    total_bitscore = sum(h["bitscore"] for _, h in selected)
    weighted_identity = sum(h["pident"] * h["length"] for _, h in selected) / total_length
    query_covered = sum(end - start + 1 for (start, end), _ in selected)
    subject_intervals = sorted((min(h["sstart"], h["send"]), max(h["sstart"], h["send"]))
                               for _, h in selected)
    merged = []
    for start, end in subject_intervals:
        if not merged or start > merged[-1][1] + 1:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    subject_covered = sum(end - start + 1 for start, end in merged)
    best_hsp = max((h for _, h in selected), key=lambda row: row["bitscore"])
    return {
        "bitscore": total_bitscore,
        "aligned_bp": query_covered,
        "identity": weighted_identity,
        "subject_coverage": subject_covered / best_hsp["slen"],
        "hsps": [h for _, h in selected],
    }


def _extract_diagnostic(hsps):
    """Triplet carried by the query at L1PA2_3end coords 796-798 ('' if uncovered)."""
    coordinate_to_base = {}
    for hsp in sorted(hsps, key=lambda row: row["bitscore"], reverse=True):
        if hsp["sname"] != "L1PA2_3end":
            continue
        step = 1 if hsp["send"] >= hsp["sstart"] else -1
        subject_pos = hsp["sstart"]
        for query_base, subject_base in zip(hsp["qseq"], hsp["sseq"]):
            current = None
            if subject_base != "-":
                current = subject_pos
                subject_pos += step
            if current in DIAG_COORDS and query_base != "-":
                base = query_base.upper() if step == 1 else _reverse_complement(query_base.upper())
                coordinate_to_base[current] = base
        if all(coord in coordinate_to_base for coord in DIAG_COORDS):
            break
    if not all(coord in coordinate_to_base for coord in DIAG_COORDS):
        return ""
    return "".join(coordinate_to_base[coord] for coord in DIAG_COORDS)


def _age_group(family, subfamily):
    """young = AluY*, L1HS, SVA E/F; older = AluS, AluJ, L1PA*, SVA A-D."""
    if not subfamily:
        return "unresolved"
    subfamily = _display_name(subfamily)
    if family == "L1":
        return "young" if subfamily == "L1HS" else "older"
    if family == "Alu":
        return "young" if subfamily.startswith("AluY") else "older"
    if family == "SVA":
        return "young" if subfamily in {"SVA_E", "SVA_F", "SVA_F1"} else "older"
    return "unresolved"


def _display_name(dfam_name):
    return dfam_name[:-len("_3end")] if dfam_name.endswith("_3end") else dfam_name


def _run(command, stdout_path=None, label=""):
    log.info(f"[subfamily] Running: {' '.join(str(c) for c in command)}")
    stdout = open(stdout_path, "wb") if stdout_path else None
    try:
        proc = subprocess.run(command, stdout=stdout if stdout_path else subprocess.PIPE,
                              stderr=subprocess.PIPE, check=False, shell=False)
    except FileNotFoundError:
        return False, f"{label or command[0]} not found"
    finally:
        if stdout_path and stdout:
            stdout.close()
    if proc.returncode != 0:
        stderr_tail = (proc.stderr or b"").decode("utf-8", errors="replace")[-1500:]
        return False, f"{label or command[0]} failed ({proc.returncode}): {stderr_tail}"
    return True, ""


def annotate_subfamilies(config, vcf_path):
    """
    Annotate every MEI call in vcf_path with Dfam subfamily, activity group and
    the L1 diagnostic triplet (INFO: SUBFAM*, L1_DIAG*). Rewrites the VCF in
    place. Returns the number of annotated records, or False when skipped.
    """
    consensus = config.subfam_consensus or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                        "dfam_subfamilies.fa")
    if not os.path.isfile(consensus):
        log.warning(f"[subfamily] consensus library not found at '{consensus}'; skipping subfamily "
                    f"annotation.")
        return False
    for tool in ("makeblastdb", "blastn"):
        if shutil.which(tool) is None:
            log.warning(f"[subfamily] '{tool}' not found on the PATH; skipping subfamily annotation.")
            return False

    triplets = {}
    triplet_path = os.path.splitext(consensus)[0] + "_l1_triplets.json"
    if os.path.isfile(triplet_path):
        triplets = json.load(open(triplet_path))

    # --- collect calls (pure inserted sequences) -----------------------------
    records = []  # (key, family, inserted)
    with open(vcf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            family = _family_from_call_id(f[2])
            if family is None:
                continue
            alt = f[4]
            if alt.startswith("<") or len(alt) <= len(f[3]):
                continue
            inserted = alt[len(f[3]):] if alt[:len(f[3])] == f[3] else alt
            records.append((f"{f[0]}_{f[1]}", family, inserted))
    if not records:
        log.info("[subfamily] no sequence-resolved MEI calls; skipping.")
        return False

    work_dir = vcf_path + ".subfam_work"
    os.makedirs(work_dir, exist_ok=True)

    query_fa = os.path.join(work_dir, "subfamily_queries.fa")
    with open(query_fa, "w") as out:
        for key, _, inserted in records:
            out.write(f">{key}\n{inserted}\n")

    # --- BLASTN against the shipped Dfam panel --------------------------------
    db = os.path.join(work_dir, "dfamdb")
    db_done, err = _run(["makeblastdb", "-in", consensus, "-dbtype", "nucl", "-out", db],
                        label="makeblastdb")
    if not db_done:
        log.warning(f"[subfamily] {err}")
        return False

    blast_tsv = os.path.join(work_dir, "subfamily_blast.tsv")
    ok, err = _run(["blastn", "-query", query_fa, "-db", db, "-outfmt", BLAST_OUTFMT,
                    "-num_threads", str(config.threads)] + BLAST_PARAMS,
                   stdout_path=blast_tsv, label="blastn")
    if not ok:
        log.warning(f"[subfamily] {err}")
        return False

    # --- parse HSPs, aggregate per subject, per query --------------------------
    hsps_by_query = {}
    if os.path.exists(blast_tsv):
        with open(blast_tsv) as handle:
            for line in handle:
                f = line.rstrip("\n").split("\t")
                if len(f) < 14:
                    continue
                sname = f[1].split("|")[1] if "|" in f[1] else f[1]
                hsp = {"pident": float(f[2]), "length": int(f[3]),
                       "qstart": int(f[4]), "qend": int(f[5]),
                       "sstart": int(f[6]), "send": int(f[7]),
                       "bitscore": float(f[9]), "slen": int(f[11]),
                       "qseq": f[12], "sseq": f[13], "sname": sname}
                hsps_by_query.setdefault(f[0], {}).setdefault(f[1], []).append(hsp)

    annotations = {}
    for key, family, _ in records:
        subjects = hsps_by_query.get(key, {})
        candidates = []
        diag_hsps = []
        for subject_id, hsps in subjects.items():
            subject_family = subject_id.split("|")[0]
            if subject_family != family:
                continue
            agg = _aggregate_hsps(hsps)
            if agg:
                candidates.append((subject_id.split("|")[1], agg))
            if subject_id.split("|")[1] == "L1PA2_3end":
                diag_hsps.extend(hsps)
        candidates.sort(key=lambda item: (item[1]["bitscore"], item[1]["aligned_bp"],
                                          item[1]["identity"]), reverse=True)

        best_name = candidates[0][0] if candidates else ""
        best = candidates[0][1] if candidates else None
        second_name = candidates[1][0] if len(candidates) > 1 else ""
        best_score = best["bitscore"] if best else 0.0
        second_score = candidates[1][1]["bitscore"] if len(candidates) > 1 else 0.0
        delta = best_score - second_score

        if not best or best["aligned_bp"] < MIN_ALIGNED[family]:
            confidence, best_name = "unresolved", ""
        elif delta < 5:
            confidence = "low_margin"
        elif best_score and delta / best_score < 0.01:
            confidence = "moderate_margin"
        else:
            confidence = "high_margin"

        info = {"SUBFAM": _display_name(best_name) if best_name else "."}
        if second_name:
            info["SUBFAM_2ND"] = _display_name(second_name)
        if best:
            info["SUBFAM_DELTA"] = f"{delta:.1f}"
        info["SUBFAM_CONF"] = confidence
        info["SUBFAM_AGE"] = _age_group(family, best_name)

        if family == "L1":
            diag = _extract_diagnostic(diag_hsps)
            info["L1_DIAG_CLASS"] = ("L1HS-like_ACG" if diag == "ACG" else
                                     "L1PA2-like_GAG" if diag == "GAG" else
                                     "other_triplet" if diag else "not_covered")
            if diag:
                info["L1_DIAG"] = diag
            expected = triplets.get(best_name, "")
            if diag and expected:
                info["L1_DIAG_CONC"] = "true" if diag == expected else "false"

        annotations[key] = info

    # --- merge into the VCF ------------------------------------------------------
    with open(vcf_path) as handle:
        lines = handle.read().splitlines(keepends=True)
    out_lines = []
    header_inserted = False
    n_annotated = 0
    for line in lines:
        if line.startswith("#CHROM") and not header_inserted:
            for h in INFO_HEADER_LINES:
                out_lines.append("##" + h + "\n")
            header_inserted = True
            out_lines.append(line)
            continue
        if line.startswith("#") or not line.strip():
            out_lines.append(line)
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 8:
            out_lines.append(line)
            continue
        info = annotations.get(f"{f[0]}_{f[1]}")
        if not info:
            out_lines.append(line)
            continue
        existing = {it.split("=", 1)[0] for it in f[7].split(";") if it}
        added = ";".join(f"{k}={v}" for k, v in info.items() if k not in existing)
        if added:
            f[7] = f[7] + ";" + added
        out_lines.append("\t".join(f) + "\n")
        n_annotated += 1

    with open(vcf_path, "w") as handle:
        handle.writelines(out_lines)

    log.info(f"[subfamily] Annotated {n_annotated}/{len(records)} calls with Dfam subfamily + "
             f"activity groups ({vcf_path})")
    return n_annotated
