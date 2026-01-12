import bisect
import gzip
import re
from collections import defaultdict
from pathlib import Path

from functools import lru_cache

from app.core.config import settings
from app.services.gene_loader import GffReader


def _latest_dir(root: Path) -> Path | None:
    if not root.exists():
        return None
    dirs = [d for d in root.iterdir() if d.is_dir()]
    if not dirs:
        return None

    def sort_key(path: Path):
        parts = re.findall(r"\d+|\D+", path.name)
        key = []
        for part in parts:
            if part.isdigit():
                key.append(int(part))
            else:
                key.append(part)
        return key

    return sorted(dirs, key=sort_key)[-1]


def _chrom_variants(chrom: str) -> list[str]:
    """Generate possible chromosome naming variants (chr/no chr, NCBI NC_*)."""
    variants = []
    base = chrom.strip()
    if not base:
        return variants
    variants.append(base)
    if base.startswith("chr"):
        variants.append(base[3:])
    else:
        variants.append(f"chr{base}")

    # NCBI NC_ naming to canonical
    nc_match = re.match(r"^NC_0*(\d+)\.\d+$", base)
    if base.startswith("NC_012920"):
        variants.extend(["MT", "chrM", "chrMT"])
    elif nc_match:
        num = int(nc_match.group(1))
        if num == 23:
            variants.extend(["X", "chrX"])
        elif num == 24:
            variants.extend(["Y", "chrY"])
        elif 1 <= num <= 22:
            variants.extend([str(num), f"chr{num}"])
    # dedupe while preserving order
    seen = set()
    uniq = []
    for v in variants:
        if v not in seen:
            uniq.append(v)
            seen.add(v)
    return uniq


def _pick_gff_path(source: str, genome_build: str) -> Path | None:
    root = Path(settings.GENE_DATA_DIR) / source
    version_dir = _latest_dir(root)
    if not version_dir:
        return None
    build_dir = version_dir / genome_build
    if not build_dir.exists():
        return None
    files = sorted(build_dir.glob("*.gff*"))
    return files[0] if files else None


def _cache_dir() -> Path:
    return Path(settings.GENE_DATA_DIR) / "cache"


def _cache_path(source: str, genome_build: str, include_utr: bool) -> Path:
    suffix = "exon" if include_utr else "cds"
    filename = f"{source}_{genome_build}_{suffix}.tsv.gz"
    return _cache_dir() / filename


@lru_cache(maxsize=64)
def _load_cached_exons(cache_path: Path) -> list[tuple[str, str, int, int, str]]:
    records: list[tuple[str, str, int, int, str]] = []
    with gzip.open(cache_path, "rt", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            transcript_id, chrom, start, end, exon_id = line.split("\t")
            records.append((transcript_id, chrom, int(start), int(end), exon_id))
    return records


def _load_capture_intervals(path: Path) -> dict[str, tuple[list[int], list[tuple[int, int]]]]:
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            chrom, start, end, *_rest = line.split("\t")
            intervals[chrom].append((int(start), int(end)))
    indexed = {}
    for chrom, coords in intervals.items():
        coords.sort(key=lambda item: item[0])
        starts = [start for start, _ in coords]
        indexed[chrom] = (starts, coords)
    return indexed


_capture_interval_cache: dict[tuple[str, float], dict[str, tuple[list[int], list[tuple[int, int]]]]] = {}


def _capture_key(path: Path) -> tuple[str, float]:
    try:
        mtime = path.stat().st_mtime
    except FileNotFoundError:
        mtime = 0.0
    return (str(path), mtime)


def _covers_fully(
    chrom: str,
    start: int,
    end: int,
    intervals: dict[str, tuple[list[int], list[tuple[int, int]]]],
) -> bool:
    candidate_chroms = _chrom_variants(chrom) or [chrom]
    starts = coords = None
    for cand in candidate_chroms:
        if cand in intervals:
            starts, coords = intervals[cand]
            break
    if starts is None or coords is None:
        return False
    idx = bisect.bisect_right(starts, start) - 1
    if idx < 0:
        idx = 0
    coverage_end = None
    i = idx
    while i < len(coords):
        c_start, c_end = coords[i]
        if c_start > end:
            break
        if coverage_end is None:
            if c_start > start:
                break
            coverage_end = c_end
        else:
            if c_start > coverage_end:
                break
            coverage_end = max(coverage_end, c_end)
        if coverage_end >= end:
            return True
        i += 1
    return False


def _extract_parent_transcript(attrs: dict) -> str | None:
    for key in ("Parent", "parent"):
        value = attrs.get(key)
        if not value:
            continue
        parent = value.split(",", 1)[0].strip()
        return parent
    for key in ("transcript_id", "transcript"):
        value = attrs.get(key)
        if value:
            return value.split("transcript:", 1)[-1]
    return None


def _normalize_tx_id(value: str | None) -> str | None:
    if not value:
        return None
    value = value.strip()
    for prefix in ("transcript:", "rna-"):
        if value.startswith(prefix):
            value = value.split(prefix, 1)[1]
    if "." in value:
        value = value.split(".", 1)[0]
    return value


def _exon_key(attrs: dict, chrom: str, start: int, end: int) -> str:
    for key in ("exon_number", "exon"):
        value = attrs.get(key)
        if value:
            return value
    return attrs.get("ID") or f"{chrom}:{start}-{end}"


def _gff_paths_for_transcripts(genome_build: str, transcript_ids: list[str]) -> list[tuple[str, Path, set[str]]]:
    build = genome_build.replace("/hg19", "").replace("/hg38", "").strip()
    enst = {t for t in transcript_ids if t.startswith("ENST")}
    refseq = {t for t in transcript_ids if t.startswith(("NM_", "NR_", "XM_", "XR_"))}

    paths = []
    if enst:
        gencode = _pick_gff_path("GENCODE", build)
        if gencode:
            paths.append(("GENCODE", gencode, enst))
        else:
            ensembl = _pick_gff_path("Ensembl", build)
            if ensembl:
                paths.append(("Ensembl", ensembl, enst))
    if refseq:
        refseq_path = _pick_gff_path("RefSeq", build)
        if refseq_path:
            paths.append(("RefSeq", refseq_path, refseq))
    return paths


def _build_exon_cache(
    source: str,
    genome_build: str,
    include_utr: bool,
    gff_path: Path,
) -> Path | None:
    cache_path = _cache_path(source, genome_build, include_utr)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    feature_types = {"exon"} if include_utr else {"CDS"}
    gff = GffReader(gff_path)
    by_transcript: dict[str, list[tuple[str, int, int, dict]]] = defaultdict(list)
    for parts in gff.iter_rows():
        if parts[2] not in feature_types:
            continue
        attrs = gff.parse_attributes(parts[8])
        transcript_id = _normalize_tx_id(_extract_parent_transcript(attrs))
        if not transcript_id:
            continue
        chrom = parts[0]
        start = int(parts[3])
        end = int(parts[4])
        by_transcript[transcript_id].append((chrom, start, end, attrs))

    with gzip.open(cache_path, "wt", encoding="utf-8") as handle:
        for transcript_id, records in by_transcript.items():
            records.sort(key=lambda item: item[1])  # sort by start
            for idx, (chrom, start, end, attrs) in enumerate(records, start=1):
                exon_id = attrs.get("exon_number") or attrs.get("exon") or f"exon_{idx}"
                handle.write(f"{transcript_id}\t{chrom}\t{start}\t{end}\t{exon_id}\n")
    return cache_path if cache_path.exists() else None


def _iter_exon_cache(path: Path):
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            transcript_id, chrom, start, end, exon_id = line.split("\t")
            yield transcript_id, chrom, int(start), int(end), exon_id


def compute_exon_coverage(
    transcript_ids: list[str],
    genome_build: str,
    capture_bed: Path,
    include_utr: bool,
) -> dict[str, tuple[int, int] | None]:
    if not transcript_ids or not capture_bed.exists():
        return {}

    key = _capture_key(capture_bed)
    if key not in _capture_interval_cache:
        _capture_interval_cache[key] = _load_capture_intervals(capture_bed)
    intervals = _capture_interval_cache[key]
    normalized_map: dict[str, list[str]] = defaultdict(list)
    normalized_ids: list[str] = []
    for t_id in transcript_ids:
        normalized = _normalize_tx_id(t_id)
        if not normalized:
            continue
        normalized_map[normalized].append(t_id)
        normalized_ids.append(normalized)
    covered: dict[str, set[str]] = {t: set() for t in transcript_ids}
    totals: dict[str, set[str]] = {t: set() for t in transcript_ids}
    for source, gff_path, ids in _gff_paths_for_transcripts(genome_build, normalized_ids):
        cache_path = _cache_path(source, genome_build, include_utr)
        if not cache_path.exists():
            cache_path = _build_exon_cache(source, genome_build, include_utr, gff_path)
            # clear memoized content if we just built a new cache file
            _load_cached_exons.cache_clear()
        if not cache_path or not cache_path.exists():
            continue
        for transcript_id, chrom, start, end, exon_id in _load_cached_exons(cache_path):
            if transcript_id not in ids:
                continue
            for original in normalized_map.get(transcript_id, []):
                totals[original].add(exon_id)
            if _covers_fully(chrom, start, end, intervals):
                for original in normalized_map.get(transcript_id, []):
                    covered[original].add(exon_id)

    results: dict[str, tuple[int, int] | None] = {}
    for transcript_id in transcript_ids:
        total = len(totals.get(transcript_id, []))
        if total == 0:
            results[transcript_id] = None
            continue
        results[transcript_id] = (len(covered.get(transcript_id, [])), total)
    return results
