import hashlib
import json
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

from sqlalchemy.orm import Session

from app.models.panel import Panel, PanelVersion
from app.models.transcript import TranscriptModel
from app.models.panel_isoform_cache import PanelIsoformCache
from app.services.gene_resolution import resolve_gene_symbols


def _normalize_transcript_id(value: str | None) -> str | None:
    if not value:
        return value
    match = re.match(r"^(ENST\d+(?:\.\d+)?)(?:_\d+)?$", value)
    if match:
        return match.group(1)
    return value


def _normalize_genome_build(value: str) -> str:
    return value.replace("/hg19", "").replace("/hg38", "").strip()


def _hash_text(value: str | None) -> str | None:
    if value is None:
        return None
    data = value.encode("utf-8", errors="ignore")
    return hashlib.sha256(data).hexdigest()


@lru_cache(maxsize=128)
def _load_json_cached(path_str: str, mtime: float):
    path = Path(path_str)
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _as_bool(value: Any) -> bool:
    return bool(value) and str(value).lower() not in {"0", "false", "off", "none"}


def _merge_config(defaults: dict, override: dict | None) -> dict:
    merged = {}
    for key, value in defaults.items():
        merged[key] = value.copy() if isinstance(value, (list, dict)) else value
    if override:
        merged.update(override)
    return merged


def _parse_gene_list(raw: str | None) -> list[dict]:
    if not raw:
        return []
    genes = []
    seen = set()
    for line in raw.splitlines():
        entry = line.strip()
        if not entry:
            continue
        gene, *rest = entry.split(";")
        gene = gene.strip().upper()
        if gene in seen:
            continue
        seen.add(gene)
        transcript = rest[0].strip() if rest else ""
        genes.append({"gene": gene, "transcript": transcript})
    return genes


@dataclass
class IsoformRequest:
    panel_id: str
    panel_version: str | None = None
    page: int = 1
    per_page: int = 5
    search: str | None = None


def get_isoform_page(
    db: Session,
    panel: Panel,
    version: PanelVersion,
    request: IsoformRequest,
    feature_defaults: dict,
) -> dict:
    genes = _parse_gene_list(version.genes)
    genome_build = _normalize_genome_build(version.genome_build)
    features = _merge_config(feature_defaults, version.features_config)
    annotation_source = (features.get("annotation_source") or "both").lower()
    mane_enabled = features.get("mane", False)
    include_utr = features.get("utr", False)
    analysis = version.analysis_config or {}

    # Search filter
    search = (request.search or "").strip()
    if search:
        needle = search.upper()
        filtered = []
        seen = set()
        for entry in genes:
            gene = entry["gene"]
            transcript = entry["transcript"].upper()
            if gene in seen:
                continue
            if needle in gene or needle in transcript:
                filtered.append(entry)
                seen.add(gene)
        genes = filtered

    total_genes = len(genes)
    per_page = max(1, request.per_page or 5)
    total_pages = max(1, (total_genes + per_page - 1) // per_page)
    page = min(max(1, request.page or 1), total_pages)
    start = (page - 1) * per_page
    page_genes = genes[start : start + per_page]

    genes_hash = _hash_text(version.genes or "")

    resolved_symbols: dict[str, str | None] = {}
    coverage_by_transcript: dict[str, tuple[int, int]] = {}
    transcripts_by_gene: dict[str, list[TranscriptModel] | tuple] = {}

    # Try DB-backed cache (panel_isoform_cache) first
    cache_rows = []
    if page_genes:
        gene_names = [g["gene"] for g in page_genes]
        cache_rows = (
            db.query(PanelIsoformCache)
            .filter(PanelIsoformCache.panel_version_id == version.id)
            .filter(PanelIsoformCache.gene.in_(gene_names))
            .order_by(PanelIsoformCache.gene.asc(), PanelIsoformCache.transcript_id.asc())
            .all()
        )
    if cache_rows:
        grouped = {}
        for row in cache_rows:
            grouped.setdefault(row.gene, []).append(row)
            if row.transcript_id and row.covered is not None and row.total is not None:
                coverage_by_transcript[_normalize_transcript_id(row.transcript_id) or row.transcript_id] = (
                    row.covered,
                    row.total,
                )
        for entry in page_genes:
            gene = entry["gene"]
            rows = grouped.get(gene, [])
            visible = []
            other = []
            gene_has_coverage = False
            for r in rows:
                cov = None
                if r.covered is not None and r.total is not None:
                    cov = (r.covered, r.total)
                    if r.covered > 0:
                        gene_has_coverage = True
                rec = {
                    "id": r.transcript_id,
                    "refseq": r.refseq or "",
                    "mane_select": bool(r.mane_select),
                    "mane_plus": bool(r.mane_plus),
                    "covered_exons": f"{r.covered}/{r.total}" if cov else None,
                }
                if annotation_source == "refseq":
                    visible.append(rec)
                elif rec["mane_select"] or rec["mane_plus"]:
                    visible.append(rec)
                else:
                    other.append(rec)
            transcripts_by_gene[gene] = (visible, other, gene_has_coverage)
            if rows:
                resolved_symbols[gene] = rows[0].primary_gene or gene

    if not transcripts_by_gene:
        annotated_data = None
        annotated_info = None
        if isinstance(analysis, dict):
            annotated_info = analysis.get("annotated_regions")
        if isinstance(annotated_info, dict):
            meta = annotated_info.get("meta") or {}
            meta_ok = (
                meta.get("genome_build") == genome_build
                and meta.get("include_utr") == include_utr
                and meta.get("annotation_source") == annotation_source
                and meta.get("genes_hash") == genes_hash
            )
            if meta_ok and annotated_info.get("path"):
                ann_path = Path(annotated_info["path"])
                if ann_path.exists():
                    try:
                        mtime = ann_path.stat().st_mtime
                        annotated_data = _load_json_cached(str(ann_path), mtime)
                    except Exception:
                        annotated_data = None

        if annotated_data and isinstance(annotated_data, dict):
            resolved_symbols = annotated_data.get("resolved_symbols") or {}
            genes_block = annotated_data.get("genes") or []
            data_by_gene = {item.get("gene"): item for item in genes_block if isinstance(item, dict)}
            for entry in page_genes:
                gene = entry["gene"]
                block = data_by_gene.get(gene) or {}
                txs = block.get("transcripts") or []
                visible = []
                other = []
                gene_has_coverage = False
                for t in txs:
                    primary_id = t.get("id")
                    if not primary_id:
                        continue
                    cov = None
                    if t.get("covered") is not None and t.get("total") is not None:
                        cov = (t["covered"], t["total"])
                        coverage_by_transcript[_normalize_transcript_id(primary_id) or primary_id] = cov
                        if t["covered"] and t["covered"] > 0:
                            gene_has_coverage = True
                    record = {
                        "id": primary_id,
                        "refseq": t.get("refseq") or "",
                        "mane_select": bool(t.get("mane_select")),
                        "mane_plus": bool(t.get("mane_plus")),
                        "covered_exons": f"{t.get('covered')}/{t.get('total')}" if cov else None,
                    }
                    if annotation_source == "refseq":
                        visible.append(record)
                    elif record["mane_select"] or record["mane_plus"]:
                        visible.append(record)
                    else:
                        other.append(record)
                transcripts_by_gene[gene] = (visible, other, gene_has_coverage)
        else:
            resolved_symbols = resolve_gene_symbols(db, [entry["gene"] for entry in page_genes], genome_build) if page_genes else {}

            meta = analysis.get("exon_coverage_meta", {}) if isinstance(analysis, dict) else {}
            if meta.get("genome_build") == genome_build and meta.get("include_utr") == include_utr:
                cached = analysis.get("exon_coverage", {}) if isinstance(analysis, dict) else {}
                if isinstance(cached, dict):
                    for key, value in cached.items():
                        norm_key = _normalize_transcript_id(key)
                        if not norm_key:
                            continue
                        if value and isinstance(value, dict):
                            coverage_by_transcript[norm_key] = (value.get("covered"), value.get("total"))
                        elif isinstance(value, (list, tuple)) and len(value) == 2:
                            coverage_by_transcript[norm_key] = (value[0], value[1])

            primary_map = {entry["gene"]: resolved_symbols.get(entry["gene"]) or entry["gene"] for entry in page_genes}
            primary_targets = list({val for val in primary_map.values() if val})
            if primary_targets:
                query = (
                    db.query(TranscriptModel)
                    .filter(TranscriptModel.genome_build == genome_build)
                    .filter(TranscriptModel.gene_symbol.in_(primary_targets))
                    .order_by(TranscriptModel.id.asc())
                )
                if annotation_source == "ensembl":
                    query = query.filter(TranscriptModel.enst_id.isnot(None))
                elif annotation_source == "refseq":
                    query = query.filter(TranscriptModel.refseq_cds_complete.isnot(None))
                fetched = query.all()
                by_symbol: dict[str, list[TranscriptModel]] = {}
                for t in fetched:
                    by_symbol.setdefault(t.gene_symbol, []).append(t)
                for entry in page_genes:
                    gene = entry["gene"]
                    primary_gene = primary_map.get(gene)
                    transcripts = by_symbol.get(primary_gene, [])
                    transcripts_by_gene[gene] = transcripts

    gene_rows = []
    missing_in_bed = []
    for entry in page_genes:
        gene = entry["gene"]
        transcripts = transcripts_by_gene.get(gene, [])
        mane_transcripts = []
        other_transcripts = []
        gene_has_coverage = False
        if transcripts and isinstance(transcripts, tuple):
            mane_transcripts, other_transcripts, gene_has_coverage = transcripts
        else:
            for t in transcripts:
                if annotation_source == "refseq":
                    primary_id = t.refseq_cds_complete
                elif annotation_source == "ensembl":
                    primary_id = _normalize_transcript_id(t.enst_id)
                else:
                    primary_id = _normalize_transcript_id(t.enst_id) or t.refseq_cds_complete
                if not primary_id:
                    continue
                refseq_companion = t.refseq_cds_complete or ""
                coverage = coverage_by_transcript.get(primary_id) or coverage_by_transcript.get(
                    _normalize_transcript_id(primary_id)
                )
                coverage_display = None
                if coverage:
                    coverage_display = f"{coverage[0]}/{coverage[1]}"
                    if coverage[0] and coverage[0] > 0:
                        gene_has_coverage = True
                record = {
                    "id": primary_id,
                    "refseq": refseq_companion,
                    "mane_select": bool(t.mane_select),
                    "mane_plus": bool(t.mane_plus_clinical),
                    "covered_exons": coverage_display,
                }
                if annotation_source == "refseq":
                    mane_transcripts.append(record)
                elif record["mane_select"] or record["mane_plus"]:
                    mane_transcripts.append(record)
                else:
                    other_transcripts.append(record)
        if transcripts and not gene_has_coverage and coverage_by_transcript:
            missing_in_bed.append(gene)
        if annotation_source == "refseq":
            visible_transcripts = mane_transcripts
            expandable_transcripts = []
        elif mane_enabled:
            visible_transcripts = mane_transcripts
            expandable_transcripts = other_transcripts
        else:
            visible_transcripts = mane_transcripts + other_transcripts
            expandable_transcripts = []
        gene_rows.append(
            {
                "gene": gene,
                "primary_gene": resolved_symbols.get(gene) or gene,
                "requested": entry["transcript"],
                "visible": visible_transcripts,
                "other": expandable_transcripts,
                "has_any": bool(mane_transcripts or other_transcripts),
            }
        )

    selected = analysis.get("selected_transcripts", {}) if isinstance(analysis, dict) else {}
    selected_transcripts: dict[str, list[str]] = {}
    for gene, ids in selected.items():
        if not isinstance(ids, list):
            continue
        normalized_ids = []
        for tid in ids:
            norm_tid = _normalize_transcript_id(tid)
            if norm_tid:
                normalized_ids.append(norm_tid)
        selected_transcripts[gene] = normalized_ids

    if mane_enabled:
        for row in gene_rows:
            gene = row["gene"]
            if selected_transcripts.get(gene):
                continue
            selected_transcripts[gene] = [t["id"] for t in row["visible"] if t.get("id")]

    return {
        "panel_id": panel.id,
        "panel_version": version.version,
        "page": page,
        "per_page": per_page,
        "total_genes": total_genes,
        "total_pages": total_pages,
        "genes": gene_rows,
        "selected_transcripts": selected_transcripts,
        "missing_in_bed": missing_in_bed,
        "mane_enabled": mane_enabled,
    }
