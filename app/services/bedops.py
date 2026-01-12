import os
import subprocess
from collections import defaultdict

import numpy as np
import pybedtools


def sort_bed(bed: str) -> str:
    """Sort an input bed file by coordinates (ported from your utils.py)."""
    tmp_bed = bed.replace(".bed", ".tmp.bed")
    sorted_bed = tmp_bed.replace(".tmp.bed", ".sorted.bed")

    chr_mito_list = []
    with open(bed, "r", encoding="utf-8") as f_in, open(tmp_bed, "w", encoding="utf-8") as f_out:
        for line in f_in:
            line = line.rstrip("\n")
            if not line:
                continue
            tmp = line.split("\t")
            if len(tmp) == 3:
                tmp.append("DUMMY")  # keep 4th column for merge distinct behavior
            if line.startswith("chrM\t") or line.startswith("M\t"):
                chr_mito_list.append("\t".join(tmp))
            else:
                f_out.write("\t".join(tmp) + "\n")
        for mline in chr_mito_list:
            f_out.write(mline + "\n")

    cmd = (
        f"sort -k1,1V -k2,2n -k3,3n {tmp_bed} | "
        f"uniq | cut -f 1,2,3,4 | grep -v 'chrM' | "
        f"grep -P '^(chr)?[0-9|X|Y|M]+\t' > {sorted_bed}"
    )
    p = subprocess.run(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode != 0:
        raise RuntimeError(f"sort_bed failed: {p.stderr.decode('utf-8', 'ignore')}")

    try:
        os.remove(tmp_bed)
    except FileNotFoundError:
        pass

    return sorted_bed


def merge_bed(bed: str) -> str:
    """Merge an input bed (ported from your utils.py)."""
    merged_bed = bed.replace(".bed", ".merged.bed")
    a = pybedtools.BedTool(bed)
    # d=120 matches your previous behavior
    a.merge(c=4, o="distinct", d=120).saveas(merged_bed)
    return merged_bed


def summarize_capture_regions(bed_file: str) -> dict:
    """Summarize capture regions (ported from gene_panels.py)."""
    bases = 0
    total_rois = 0
    min_size = 1_000_000
    max_size = 0
    size_list = []

    with open(bed_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            total_rois += 1
            tmp = line.split("\t")
            if len(tmp) < 3:
                continue
            size = int(tmp[2]) - int(tmp[1])
            max_size = max(max_size, size)
            min_size = min(min_size, size)
            size_list.append(size)
            bases += size

    kbases = round(bases / 1000, 2)
    mean_size = round(float(np.mean(size_list)), 2) if size_list else 0.0

    return {
        "panel_size": kbases,
        "mean_target_size": mean_size,
        "min_target_size": min_size if size_list else 0,
        "max_target_size": max_size,
        "n_regions": total_rois,
    }


def default_qc_dict() -> dict:
    """Default QC JSON structure (ported from gene_panels.py)."""
    qc = defaultdict(dict)
    qc["N_MILLION_READS"] = "."
    qc["PCT_TUMOR"] = "."
    qc["Q30"] = "."
    qc["Q20"] = "."
    qc["MIN_COVERAGE"] = "."

    qc["CALL_RATE"] = {
        "1X": False, "10X": False, "20X": False, "30X": True,
        "100X": False, "200X": False, "300X": False, "400X": False,
    }
    qc["PCT_CALL_RATE"] = "99"

    qc["LOST_EXONS"] = {
        "1X": False, "10X": False, "20X": False, "30X": True,
        "100X": False, "200X": False, "300X": False, "400X": False,
    }
    qc["PCT_LOST_EXONS"] = "100"
    qc["ENRICHMENT"] = "30"

    # convert defaultdict to plain dict
    return jsonable(qc)


def jsonable(obj):
    """Convert defaultdicts into plain dicts recursively."""
    if isinstance(obj, defaultdict):
        obj = dict(obj)
    if isinstance(obj, dict):
        return {k: jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    return obj
