import hashlib
import json
import re
from functools import lru_cache
from pathlib import Path
from typing import List

from fastapi import APIRouter, Depends, File, Form, HTTPException, Request, UploadFile
from fastapi.responses import HTMLResponse, RedirectResponse
from fastapi.templating import Jinja2Templates
from starlette.responses import Response
from sqlalchemy.orm import Session

from app.core.config import settings
from app.core.db import get_db
from app.models.additional_capture import AdditionalCaptureType
from app.models.gene_identity import GeneIdentity
from app.models.gene_synonym import GeneSynonym
from app.models.panel import Panel, PanelArtifact, PanelVersion
from app.models.panel_isoform_cache import PanelIsoformCache
from app.models.transcript import TranscriptModel
from app.services.exon_coverage import compute_exon_coverage
from app.services.gene_resolution import resolve_gene_symbols


router = APIRouter()
templates = Jinja2Templates(directory="app/templates")

_FEATURE_DEFAULTS = {
    "protein_coding": True,
    "lnc_rna": False,
    "pseudogenes": False,
    "cds": True,
    "utr": False,
    "mane": True,
    "close_genes": True,
    "cnv_probes": False,
    "fusion_probes": False,
    "snv_probes": False,
    "promoter_probes": False,
    "snptrack_probes": False,
    "capture_types": [],
    "annotation_source": "both",  # both | ensembl | refseq
}

_ROI_DEFAULTS = {
    "five_prime_offset": 0,
    "three_prime_offset": 0,
    "all_capture_roi": False,
}


def _safe_dir_name(value: str) -> str:
    safe = value.strip().replace("\\", "_").replace("/", "_").replace(" ", "")
    return safe or "version"


def _hash_text(value: str | None) -> str | None:
    if value is None:
        return None
    data = value.encode("utf-8", errors="ignore")
    return hashlib.sha256(data).hexdigest()


def _hash_file(path: Path) -> tuple[str | None, int | None]:
    try:
        size = path.stat().st_size
        hasher = hashlib.sha256()
        with open(path, "rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                hasher.update(chunk)
        return hasher.hexdigest(), size
    except FileNotFoundError:
        return None, None


@lru_cache(maxsize=128)
def _load_json_cached(path_str: str, mtime: float) -> dict | list | None:
    path = Path(path_str)
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _load_panel_version(db: Session, panel_id: str, panel_version: str | None):
    panel = db.get(Panel, panel_id)
    if not panel:
        raise HTTPException(status_code=404, detail="Panel not found")
    query = db.query(PanelVersion).filter(PanelVersion.panel_id == panel.id)
    if panel_version:
        query = query.filter(PanelVersion.version == panel_version)
    version = query.order_by(PanelVersion.created_at.desc()).first()
    if not version:
        raise HTTPException(status_code=404, detail="Panel version not found")
    return panel, version


def _as_bool(value: str | None) -> bool:
    return bool(value) and value.lower() not in {"0", "false", "off"}


def _merge_config(defaults: dict, override: dict | None) -> dict:
    merged = {}
    for key, value in defaults.items():
        if isinstance(value, (list, dict)):
            merged[key] = value.copy()
        else:
            merged[key] = value
    if override:
        merged.update(override)
    return merged


def _normalize_genome_build(value: str) -> str:
    normalized = value.replace("/hg19", "").replace("/hg38", "")
    return normalized.strip()


def _validate_regex(pattern: str) -> None:
    try:
        re.compile(pattern)
    except re.error as exc:
        raise ValueError(f"Invalid regex: {exc}") from exc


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


def _extract_gene_symbols(raw: str | None) -> list[str]:
    if not raw:
        return []
    symbols = []
    seen = set()
    for line in raw.splitlines():
        entry = line.strip()
        if not entry:
            continue
        gene = entry.split(";", 1)[0].strip().upper()
        if gene and gene not in seen:
            symbols.append(gene)
            seen.add(gene)
    return symbols


def _normalize_transcript_id(value: str | None) -> str | None:
    """
    Drop trailing GFF-derived suffixes (e.g., ENST00000262384.4_7 -> ENST00000262384.4).
    """
    if not value:
        return value
    match = re.match(r"^(ENST\d+(?:\.\d+)?)(?:_\d+)?$", value)
    if match:
        return match.group(1)
    return value


def _wizard_steps(panel: Panel, version: PanelVersion | None) -> list[dict]:
    if not version:
        return []
    analysis = version.analysis_config if isinstance(version.analysis_config, dict) else {}
    selected = analysis.get("selected_transcripts", {}) if isinstance(analysis, dict) else {}
    has_transcript_selection = False
    if isinstance(selected, dict):
        for items in selected.values():
            if items:
                has_transcript_selection = True
                break
    steps = [
        {
            "label": "Capture annotation",
            "url": f"/ui/panels/{panel.id}/wizard/step1?panel_version={version.version}",
            "complete": bool(version.genes and str(version.genes).strip()),
        },
        {
            "label": "Isoform selection",
            "url": f"/ui/panels/{panel.id}/wizard/step2?panel_version={version.version}",
            "complete": has_transcript_selection,
        },
    ]
    steps.append({"label": "Analysis regions", "url": None, "complete": False})
    steps.append({"label": "Finalize", "url": None, "complete": False})
    return steps


def _sidebar_panels(db: Session, current_panel_id: str | None = None) -> list[dict]:
    panels = db.query(Panel).order_by(Panel.id.asc()).all()
    sidebar = []
    for panel in panels:
        latest_version = (
            db.query(PanelVersion)
            .filter(PanelVersion.panel_id == panel.id)
            .order_by(PanelVersion.created_at.desc())
            .first()
        )
        sidebar.append(
            {
                "panel": panel,
                "latest_version": latest_version,
                "wizard_steps": _wizard_steps(panel, latest_version),
                "is_current": panel.id == current_panel_id,
            }
        )
    return sidebar


@router.get("/", include_in_schema=False)
def root():
    return RedirectResponse(url="/ui/panels")


@router.get("/panels", response_class=HTMLResponse, include_in_schema=False)
def panels_page(request: Request, db: Session = Depends(get_db)):
    panels = _sidebar_panels(db)
    show_new = False
    raw_new = request.query_params.get("new")
    if raw_new is not None and raw_new.lower() not in {"0", "false", "off"}:
        show_new = True
    return templates.TemplateResponse(
        "panels.html",
        {
            "request": request,
            "panels": panels,
            "show_new_panel": show_new,
        },
    )


@router.get("/panels/capture-types", response_class=HTMLResponse, include_in_schema=False)
def capture_types_page(
    request: Request,
    db: Session = Depends(get_db),
    error: str | None = None,
):
    capture_types = (
        db.query(AdditionalCaptureType)
        .order_by(AdditionalCaptureType.display_name.asc())
        .all()
    )
    return templates.TemplateResponse(
        "capture_types.html",
        {
            "request": request,
            "capture_types": capture_types,
            "error": error,
        },
    )


@router.post("/panels/capture-types", response_class=HTMLResponse, include_in_schema=False)
def capture_types_create(
    request: Request,
    display_name: str = Form(...),
    pattern: str = Form(...),
    code: str = Form(""),
    description: str = Form(""),
    is_active: str | None = Form(None),
    db: Session = Depends(get_db),
):
    errors = []
    display_name = display_name.strip()
    pattern = pattern.strip()
    code = (code or display_name).strip().lower().replace(" ", "_")
    description = description.strip()
    try:
        _validate_regex(pattern)
    except ValueError as exc:
        errors.append(str(exc))
    if not display_name:
        errors.append("Display name is required.")
    if not code:
        errors.append("Code is required.")
    existing = db.query(AdditionalCaptureType).filter(AdditionalCaptureType.code == code).first()
    if existing:
        errors.append(f"A capture type with code '{code}' already exists.")

    if errors:
        capture_types = (
            db.query(AdditionalCaptureType)
            .order_by(AdditionalCaptureType.display_name.asc())
            .all()
        )
        return templates.TemplateResponse(
            "capture_types.html",
            {
                "request": request,
                "capture_types": capture_types,
                "error": "; ".join(errors),
            },
        )

    capture_type = AdditionalCaptureType(
        display_name=display_name,
        code=code,
        pattern=pattern,
        description=description or None,
        is_active=_as_bool(is_active),
    )
    db.add(capture_type)
    db.commit()
    return RedirectResponse(url="/ui/panels/capture-types", status_code=303)


@router.post("/panels/capture-types/bulk-update", response_class=HTMLResponse, include_in_schema=False)
async def capture_types_bulk_update(
    request: Request,
    db: Session = Depends(get_db),
):
    form = await request.form()
    errors = []
    updated_ids = set()
    for key in form.keys():
        if key.startswith("display_name["):
            try:
                type_id = int(key.split("[", 1)[1].rstrip("]"))
                updated_ids.add(type_id)
            except ValueError:
                continue

    for type_id in updated_ids:
        capture_type = db.get(AdditionalCaptureType, type_id)
        if not capture_type:
            errors.append(f"Capture class {type_id} not found.")
            continue
        display_name = (form.get(f"display_name[{type_id}]") or "").strip()
        pattern = (form.get(f"pattern[{type_id}]") or "").strip()
        description = (form.get(f"description[{type_id}]") or "").strip()
        is_active = form.get(f"is_active[{type_id}]")

        if not display_name:
            errors.append(f"Display name is required for ID {type_id}.")
        if not pattern:
            errors.append(f"Pattern is required for ID {type_id}.")
        else:
            try:
                _validate_regex(pattern)
            except ValueError as exc:
                errors.append(f"ID {type_id}: {exc}")
        if errors:
            continue

        capture_type.display_name = display_name
        capture_type.pattern = pattern
        capture_type.description = description or None
        capture_type.is_active = _as_bool(is_active)

    if errors:
        capture_types = (
            db.query(AdditionalCaptureType)
            .order_by(AdditionalCaptureType.display_name.asc())
            .all()
        )
        return templates.TemplateResponse(
            "capture_types.html",
            {
                "request": request,
                "capture_types": capture_types,
                "error": "; ".join(errors),
            },
        )

    db.commit()
    return RedirectResponse(url="/ui/panels/capture-types", status_code=303)


@router.post("/panels/capture-types/{type_id}/update", response_class=HTMLResponse, include_in_schema=False)
def capture_types_update(
    request: Request,
    type_id: int,
    display_name: str = Form(...),
    pattern: str = Form(...),
    description: str = Form(""),
    is_active: str | None = Form(None),
    db: Session = Depends(get_db),
):
    capture_type = db.get(AdditionalCaptureType, type_id)
    if not capture_type:
        raise HTTPException(status_code=404, detail="Capture type not found")
    display_name = display_name.strip()
    pattern = pattern.strip()
    description = description.strip()
    errors = []
    if not display_name:
        errors.append("Display name is required.")
    if not pattern:
        errors.append("Pattern is required.")
    else:
        try:
            _validate_regex(pattern)
        except ValueError as exc:
            errors.append(str(exc))
    if errors:
        capture_types = (
            db.query(AdditionalCaptureType)
            .order_by(AdditionalCaptureType.display_name.asc())
            .all()
        )
        return templates.TemplateResponse(
            "capture_types.html",
            {
                "request": request,
                "capture_types": capture_types,
                "error": "; ".join(errors),
            },
        )

    capture_type.display_name = display_name
    capture_type.pattern = pattern
    capture_type.description = description or None
    capture_type.is_active = _as_bool(is_active)
    db.commit()
    return RedirectResponse(url="/ui/panels/capture-types", status_code=303)


@router.get("/panels/new", response_class=HTMLResponse, include_in_schema=False)
def new_panel_page(request: Request):
    return templates.TemplateResponse("new_panel.html", {"request": request})


@router.get("/panels/{panel_id}/wizard/step1", response_class=HTMLResponse, include_in_schema=False)
def panel_wizard_step1_page(
    request: Request,
    panel_id: str,
    panel_version: str | None = None,
    saved: int | None = None,
    db: Session = Depends(get_db),
):
    panel, version = _load_panel_version(db, panel_id, panel_version)
    sidebar_panels = _sidebar_panels(db, panel_id)
    summary = {
        "panel_id": panel.id,
        "panel_version": version.version,
        "panel_ext1_id": version.panel_ext1_id,
        "panel_ext2_id": version.panel_ext2_id,
        "elid": version.elid,
        "n_regions": version.n_regions,
        "panel_size_kb": version.panel_size_kb,
        "mean_target_size": version.mean_target_size,
        "min_target_size": version.min_target_size,
        "max_target_size": version.max_target_size,
    }
    features = _merge_config(_FEATURE_DEFAULTS, version.features_config)
    roi = _merge_config(_ROI_DEFAULTS, version.roi_config)
    capture_types = (
        db.query(AdditionalCaptureType)
        .filter(AdditionalCaptureType.is_active.is_(True))
        .order_by(AdditionalCaptureType.display_name.asc())
        .all()
    )
    gene_count = len(_extract_gene_symbols(version.genes))
    return templates.TemplateResponse(
        "panel_wizard_step1.html",
        {
            "request": request,
            "panel": panel,
            "version": version,
            "summary": summary,
            "genes_text": version.genes or "",
            "features": features,
            "roi": roi,
            "saved": bool(saved),
            "missing_genes": [],
            "gene_count": gene_count,
            "wizard_steps": _wizard_steps(panel, version),
            "sidebar_panels": sidebar_panels,
            "active_step": 1,
            "capture_types_options": capture_types,
        },
    )


@router.get(
    "/panels/{panel_id}/wizard/step1/missing-genes.tsv",
    response_class=Response,
    include_in_schema=False,
)
def panel_wizard_step1_missing_genes(
    panel_id: str,
    panel_version: str | None = None,
    db: Session = Depends(get_db),
):
    _panel, version = _load_panel_version(db, panel_id, panel_version)
    symbols = _extract_gene_symbols(version.genes)
    genome_build = _normalize_genome_build(version.genome_build)
    resolved = resolve_gene_symbols(db, symbols, genome_build) if symbols else {}
    missing = [symbol for symbol in symbols if not resolved.get(symbol)]
    payload = "\n".join(missing)
    filename = f"{panel_id}_missing_genes.tsv"
    return Response(
        content=payload,
        media_type="text/tab-separated-values",
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


@router.post("/panels/{panel_id}/wizard/step1", response_class=HTMLResponse, include_in_schema=False)
async def panel_wizard_step1_submit(
    request: Request,
    panel_id: str,
    panel_version: str | None = Form(None),
    genome_version: str = Form("GRCh37/hg19"),
    annotation_source: str = Form("both"),
    genes_text: str | None = Form(None),
    genes_file: UploadFile | None = File(None),
    next_step: str | None = Form(None),
    protein_coding: str | None = Form(None),
    lnc_rna: str | None = Form(None),
    pseudogenes: str | None = Form(None),
    cds: str | None = Form(None),
    utr: str | None = Form(None),
    mane: str | None = Form(None),
    close_genes: str | None = Form(None),
    cnv_probes: str | None = Form(None),
    fusion_probes: str | None = Form(None),
    snv_probes: str | None = Form(None),
    promoter_probes: str | None = Form(None),
    snptrack_probes: str | None = Form(None),
    capture_types: List[str] = Form([]),
    five_prime_offset: int = Form(0),
    three_prime_offset: int = Form(0),
    all_capture_roi: str | None = Form(None),
    db: Session = Depends(get_db),
):
    panel, version = _load_panel_version(db, panel_id, panel_version)
    summary = {
        "panel_id": panel.id,
        "panel_version": version.version,
        "panel_ext1_id": version.panel_ext1_id,
        "panel_ext2_id": version.panel_ext2_id,
        "elid": version.elid,
        "n_regions": version.n_regions,
        "panel_size_kb": version.panel_size_kb,
        "mean_target_size": version.mean_target_size,
        "min_target_size": version.min_target_size,
        "max_target_size": version.max_target_size,
    }

    genes_payload = (genes_text or "").strip()
    if genes_file and genes_file.filename:
        raw = await genes_file.read()
        file_text = raw.decode("utf-8", errors="ignore").strip()
        if genes_payload and file_text:
            genes_payload = f"{genes_payload}\n{file_text}"
        elif file_text:
            genes_payload = file_text

    version.genome_build = genome_version
    version.genes = genes_payload or None
    capture_types_options = (
        db.query(AdditionalCaptureType)
        .filter(AdditionalCaptureType.is_active.is_(True))
        .order_by(AdditionalCaptureType.display_name.asc())
        .all()
    )
    selected_capture_types = list(dict.fromkeys(capture_types or []))
    legacy_capture_flags = {
        "cnv_probes": _as_bool(cnv_probes),
        "fusion_probes": _as_bool(fusion_probes),
        "snv_probes": _as_bool(snv_probes),
        "promoter_probes": _as_bool(promoter_probes),
        "snptrack_probes": _as_bool(snptrack_probes),
    }
    for code, flag in legacy_capture_flags.items():
        if flag and code not in selected_capture_types:
            selected_capture_types.append(code)

    version.features_config = {
        "protein_coding": _as_bool(protein_coding),
        "lnc_rna": _as_bool(lnc_rna),
        "pseudogenes": _as_bool(pseudogenes),
        "cds": _as_bool(cds),
        "utr": _as_bool(utr),
        "mane": _as_bool(mane),
        "close_genes": _as_bool(close_genes),
        "cnv_probes": "cnv_probes" in selected_capture_types,
        "fusion_probes": "fusion_probes" in selected_capture_types,
        "snv_probes": "snv_probes" in selected_capture_types,
        "promoter_probes": "promoter_probes" in selected_capture_types,
        "snptrack_probes": "snptrack_probes" in selected_capture_types,
        "capture_types": selected_capture_types,
        "annotation_source": (annotation_source or "both").lower(),
    }
    version.roi_config = {
        "five_prime_offset": max(0, five_prime_offset),
        "three_prime_offset": max(0, three_prime_offset),
        "all_capture_roi": _as_bool(all_capture_roi),
    }
    db.commit()
    features = _merge_config(_FEATURE_DEFAULTS, version.features_config)
    roi = _merge_config(_ROI_DEFAULTS, version.roi_config)
    genome_build = _normalize_genome_build(version.genome_build)
    symbols = _extract_gene_symbols(genes_payload)
    resolved = resolve_gene_symbols(db, symbols, genome_build) if symbols else {}
    missing_genes = [symbol for symbol in symbols if not resolved.get(symbol)]
    gene_count = len(symbols)
    if missing_genes:
        return templates.TemplateResponse(
            "panel_wizard_step1.html",
            {
                "request": request,
                "panel": panel,
                "version": version,
                "summary": summary,
                "genes_text": version.genes or "",
                "features": features,
                "roi": roi,
                "saved": False,
                "missing_genes": missing_genes,
                "gene_count": gene_count,
                "wizard_steps": _wizard_steps(panel, version),
                "sidebar_panels": _sidebar_panels(db, panel_id),
                "active_step": 1,
                "capture_types_options": capture_types_options,
            },
        )
    parsed_genes = _parse_gene_list(genes_payload)
    genes = [entry["gene"] for entry in parsed_genes]
    transcripts = []
    if genes:
        transcripts = (
            db.query(TranscriptModel)
            .filter(TranscriptModel.genome_build == genome_build)
            .filter(TranscriptModel.gene_symbol.in_(genes))
            .order_by(TranscriptModel.id.asc())
            .all()
        )
    annotation_source = (annotation_source or "both").lower()
    if annotation_source == "ensembl":
        transcripts = [t for t in transcripts if t.enst_id]
    elif annotation_source == "refseq":
        transcripts = [t for t in transcripts if t.refseq_cds_complete]
    transcript_ids = []
    for t in transcripts:
        if annotation_source == "refseq":
            primary_id = t.refseq_cds_complete or None
        elif annotation_source == "ensembl":
            primary_id = _normalize_transcript_id(t.enst_id or t.lrg_transcript)
        else:
            primary_id = _normalize_transcript_id(t.enst_id or t.lrg_transcript or t.refseq_cds_complete)
        if primary_id:
            transcript_ids.append(primary_id)
    transcript_ids = list(dict.fromkeys(transcript_ids))
    capture_bed = None
    artifact = (
        db.query(PanelArtifact)
        .filter(PanelArtifact.panel_version_id == version.id)
        .filter(PanelArtifact.kind == "merged_bed")
        .order_by(PanelArtifact.created_at.desc())
        .first()
    )
    if artifact and artifact.path:
        capture_bed = Path(artifact.path)
    if capture_bed is None or not capture_bed.exists():
        candidate_dir = Path(settings.WORKING_DIRECTORY) / panel_id / _safe_dir_name(version.version)
        if candidate_dir.exists():
            candidates = sorted(candidate_dir.glob("*.merged.bed"))
            if candidates:
                capture_bed = candidates[0]
    analysis = version.analysis_config or {}
    coverage: dict[str, tuple[int, int] | None] | None = None
    include_utr = _as_bool(utr)
    coverage_meta = analysis.get("exon_coverage_meta") if isinstance(analysis, dict) else {}
    cached_coverage = analysis.get("exon_coverage") if isinstance(analysis, dict) else {}
    cache_valid = (
        isinstance(cached_coverage, dict)
        and isinstance(coverage_meta, dict)
        and coverage_meta.get("genome_build") == genome_build
        and coverage_meta.get("include_utr") == include_utr
        and all(tid in cached_coverage for tid in transcript_ids)
    )
    if capture_bed and transcript_ids and not cache_valid:
        coverage = compute_exon_coverage(
            transcript_ids,
            genome_build,
            capture_bed,
            include_utr,
        )
        analysis["exon_coverage"] = {
            key: {"covered": value[0], "total": value[1]} if value else None
            for key, value in coverage.items()
        }
        analysis["exon_coverage_meta"] = {
            "genome_build": genome_build,
            "include_utr": include_utr,
        }
    elif cache_valid:
        # reuse cached coverage
        coverage = {}
        for key, value in cached_coverage.items():
            if isinstance(value, dict):
                cov_tuple = (value.get("covered"), value.get("total"))
            elif isinstance(value, (list, tuple)) and len(value) == 2:
                cov_tuple = (value[0], value[1])
            else:
                cov_tuple = None
            coverage[key] = cov_tuple
    # cache resolved symbols to avoid recomputing in step 2
    analysis["resolved_symbols"] = {
        "meta": {"genome_build": genome_build},
        "data": resolved,
    }

    # Build annotated regions JSON for fast reuse in step 2
    coverage_map = coverage or {}
    grouped_by_symbol: dict[str, list[TranscriptModel]] = {}
    for t in transcripts:
        grouped_by_symbol.setdefault(t.gene_symbol, []).append(t)

    annotated_genes: list[dict] = []
    for entry in parsed_genes:
        gene = entry["gene"]
        requested_tx = entry["transcript"]
        canonical = resolved.get(gene) or gene
        tx_records = []
        for t in grouped_by_symbol.get(canonical, []):
            if annotation_source == "refseq":
                primary_id = t.refseq_cds_complete
                refseq_companion = t.refseq_cds_complete or ""
            elif annotation_source == "ensembl":
                primary_id = _normalize_transcript_id(t.enst_id or t.lrg_transcript)
                refseq_companion = t.refseq_cds_complete or ""
            else:
                primary_id = _normalize_transcript_id(t.enst_id or t.lrg_transcript) or t.refseq_cds_complete
                refseq_companion = t.refseq_cds_complete or ""
            if not primary_id:
                continue
            cov = coverage_map.get(primary_id) or coverage_map.get(_normalize_transcript_id(primary_id)) if coverage_map else None
            covered = total = None
            if cov:
                covered, total = cov[0], cov[1]
            tx_records.append(
                {
                    "id": primary_id,
                    "refseq": refseq_companion,
                    "mane_select": bool(t.mane_select),
                    "mane_plus": bool(t.mane_plus_clinical),
                    "covered": covered,
                    "total": total,
                }
            )
        annotated_genes.append(
            {
                "gene": gene,
                "canonical_gene": canonical,
                "requested_transcript": requested_tx,
                "transcripts": tx_records,
            }
        )

    capture_sha = artifact.sha256 if artifact else None
    if not capture_sha and capture_bed:
        capture_sha, _ = _hash_file(capture_bed)
    annotated_meta = {
        "genome_build": genome_build,
        "include_utr": include_utr,
        "annotation_source": annotation_source,
        "capture_bed": str(capture_bed) if capture_bed else None,
        "capture_bed_sha256": capture_sha,
        "genes_hash": _hash_text(genes_payload),
    }
    annotated_payload = {
        "meta": annotated_meta,
        "resolved_symbols": resolved,
        "genes": annotated_genes,
    }
    annotated_path = Path(settings.WORKING_DIRECTORY) / panel_id / _safe_dir_name(version.version) / "annotated_regions.json"
    annotated_path.parent.mkdir(parents=True, exist_ok=True)
    with open(annotated_path, "w", encoding="utf-8") as handle:
        json.dump(annotated_payload, handle, indent=2)
    ann_sha, ann_size = _hash_file(annotated_path)
    existing_ann = (
        db.query(PanelArtifact)
        .filter(PanelArtifact.panel_version_id == version.id)
        .filter(PanelArtifact.kind == "annotated_regions")
        .first()
    )
    if existing_ann:
        existing_ann.path = str(annotated_path)
        existing_ann.sha256 = ann_sha
        existing_ann.size_bytes = ann_size
    else:
        db.add(
            PanelArtifact(
                panel_version_id=version.id,
                kind="annotated_regions",
                path=str(annotated_path),
                sha256=ann_sha,
                size_bytes=ann_size,
            )
        )
    analysis["annotated_regions"] = {
        "path": str(annotated_path),
        "sha256": ann_sha,
        "meta": annotated_meta,
    }

    # refresh DB cache table for this panel_version
    db.query(PanelIsoformCache).filter(PanelIsoformCache.panel_version_id == version.id).delete()
    cache_rows = []
    for gene_block in annotated_genes:
        gene = gene_block.get("gene")
        primary_gene = gene_block.get("canonical_gene") or gene
        requested_tx = gene_block.get("requested_transcript") or ""
        for tx in gene_block.get("transcripts", []):
            cache_rows.append(
                PanelIsoformCache(
                    panel_version_id=version.id,
                    gene=gene,
                    primary_gene=primary_gene,
                    requested_transcript=requested_tx,
                    transcript_id=tx.get("id"),
                    refseq=tx.get("refseq"),
                    mane_select=bool(tx.get("mane_select")),
                    mane_plus=bool(tx.get("mane_plus")),
                    covered=tx.get("covered"),
                    total=tx.get("total"),
                )
            )
    if cache_rows:
        db.bulk_save_objects(cache_rows)

    version.analysis_config = analysis
    db.commit()
    if next_step == "step2":
        return RedirectResponse(
            url=f"/ui/panels/{panel_id}/wizard/step2?panel_version={version.version}",
            status_code=303,
        )
    features = _merge_config(_FEATURE_DEFAULTS, version.features_config)
    roi = _merge_config(_ROI_DEFAULTS, version.roi_config)

    return templates.TemplateResponse(
        "panel_wizard_step1.html",
        {
            "request": request,
            "panel": panel,
            "version": version,
            "summary": summary,
            "genes_text": version.genes or "",
            "features": features,
            "roi": roi,
            "saved": True,
            "missing_genes": missing_genes,
            "gene_count": gene_count,
            "wizard_steps": _wizard_steps(panel, version),
            "sidebar_panels": _sidebar_panels(db, panel_id),
            "active_step": 1,
            "capture_types_options": capture_types_options,
        },
    )


@router.get("/panels/{panel_id}/wizard/step2", response_class=HTMLResponse, include_in_schema=False)
def panel_wizard_step2_page(
    request: Request,
    panel_id: str,
    panel_version: str | None = None,
    saved: int | None = None,
    db: Session = Depends(get_db),
):
    panel, version = _load_panel_version(db, panel_id, panel_version)
    sidebar_panels = _sidebar_panels(db, panel_id)
    genes = _parse_gene_list(version.genes)
    genome_build = _normalize_genome_build(version.genome_build)
    features = _merge_config(_FEATURE_DEFAULTS, version.features_config)
    annotation_source = (features.get("annotation_source") or "both").lower()
    mane_enabled = features.get("mane", False)
    include_utr = features.get("utr", False)
    per_page = 5
    search = (request.query_params.get("q") or "").strip()
    if search:
        needle = search.upper()
        seen = set()
        filtered = []
        for entry in genes:
            gene = entry["gene"]
            if gene in seen:
                continue
            transcript = entry["transcript"].upper()
            if needle in gene or needle in transcript:
                filtered.append(entry)
                seen.add(gene)
        genes = filtered
    page = max(1, int(request.query_params.get("page", "1") or "1"))
    total_genes = len(genes)
    total_pages = max(1, (total_genes + per_page - 1) // per_page)
    if page > total_pages:
        page = total_pages
    start = (page - 1) * per_page
    end = start + per_page
    page_genes = genes[start:end]
    genes_hash = _hash_text(version.genes or "")

    annotated_data = None
    annotated_info = None
    analysis = version.analysis_config or {}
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

    resolved_symbols = {}
    coverage_by_transcript = {}
    transcripts_by_gene = {}
    transcript_ids: list[str] = []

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
                    if t["covered"] > 0:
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
                transcript_ids.append(primary_id)
            transcripts_by_gene[gene] = (visible, other, gene_has_coverage)
    else:
        cached_resolution = {}
        cached_res_meta = None
        if isinstance(analysis, dict):
            cached_res = analysis.get("resolved_symbols") or {}
            cached_res_meta = cached_res.get("meta") if isinstance(cached_res, dict) else None
            cached_res_data = cached_res.get("data") if isinstance(cached_res, dict) else None
            if (
                isinstance(cached_res_data, dict)
                and isinstance(cached_res_meta, dict)
                and cached_res_meta.get("genome_build") == genome_build
            ):
                cached_resolution = cached_res_data

        if page_genes:
            missing = []
            for entry in page_genes:
                gene = entry["gene"]
                if gene in cached_resolution:
                    resolved_symbols[gene] = cached_resolution.get(gene)
                else:
                    missing.append(gene)
            if missing:
                resolved_symbols.update(resolve_gene_symbols(db, missing, genome_build))

    if not coverage_by_transcript:
        analysis = version.analysis_config or {}
        meta = analysis.get("exon_coverage_meta", {}) if isinstance(analysis, dict) else {}
        if (
            meta.get("genome_build") == genome_build
            and meta.get("include_utr") == include_utr
        ):
            cached = analysis.get("exon_coverage", {}) if isinstance(analysis, dict) else {}
            if isinstance(cached, dict):
                for key, value in cached.items():
                    norm_key = _normalize_transcript_id(key) or key
                    if value and isinstance(value, dict):
                        coverage_by_transcript[norm_key] = (value.get("covered"), value.get("total"))
                    elif isinstance(value, (list, tuple)) and len(value) == 2:
                        coverage_by_transcript[norm_key] = (value[0], value[1])

    if not transcripts_by_gene:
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
                for t in transcripts:
                    if annotation_source == "refseq":
                        primary_id = t.refseq_cds_complete or None
                    elif annotation_source == "ensembl":
                        primary_id = _normalize_transcript_id(t.enst_id)
                    else:
                        primary_id = _normalize_transcript_id(t.enst_id) or t.refseq_cds_complete
                    if primary_id:
                        transcript_ids.append(primary_id)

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
                    if coverage[0] > 0:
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
                "requested": entry["transcript"],
                "visible": visible_transcripts,
                "other": expandable_transcripts,
                "has_any": bool(mane_transcripts or other_transcripts),
            }
        )

    selected = analysis.get("selected_transcripts", {})
    if not isinstance(selected, dict):
        selected = {}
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
            selected_transcripts[gene] = []
            for t in row["visible"]:
                selected_transcripts[gene].append(t["id"])

    return templates.TemplateResponse(
        "panel_wizard_step2.html",
        {
            "request": request,
            "panel": panel,
            "version": version,
            "genes": genes,
            "gene_rows": gene_rows,
            "selected_transcripts": selected_transcripts,
            "mane_enabled": mane_enabled,
            "saved": bool(saved),
            "page": page,
            "total_pages": total_pages,
            "total_genes": total_genes,
            "page_genes": [row["gene"] for row in gene_rows],
            "search": search,
            "missing_in_bed": missing_in_bed,
            "wizard_steps": _wizard_steps(panel, version),
            "active_step": 2,
            "sidebar_panels": sidebar_panels,
        },
    )


@router.post("/panels/{panel_id}/wizard/step2", response_class=HTMLResponse, include_in_schema=False)
async def panel_wizard_step2_submit(
    request: Request,
    panel_id: str,
    panel_version: str | None = Form(None),
    selected_transcripts: list[str] | None = Form(None),
    page_genes: list[str] | None = Form(None),
    page: int = Form(1),
    search: str | None = Form(None),
    db: Session = Depends(get_db),
):
    panel, version = _load_panel_version(db, panel_id, panel_version)
    selections: dict[str, list[str]] = {}
    for entry in selected_transcripts or []:
        if "|" not in entry:
            continue
        gene, transcript = entry.split("|", 1)
        norm_transcript = _normalize_transcript_id(transcript)
        if not norm_transcript:
            continue
        selections.setdefault(gene, []).append(norm_transcript)

    analysis = version.analysis_config or {}
    existing = analysis.get("selected_transcripts", {})
    if not isinstance(existing, dict):
        existing = {}
    else:
        normalized_existing = {}
        for gene, ids in existing.items():
            if not isinstance(ids, list):
                continue
            normalized_existing[gene] = [
                tid for tid in (_normalize_transcript_id(i) for i in ids) if tid
            ]
        existing = normalized_existing
    for gene in page_genes or []:
        existing[gene] = []
    for gene, transcripts in selections.items():
        existing[gene] = transcripts
    analysis["selected_transcripts"] = existing
    version.analysis_config = analysis
    db.commit()

    return RedirectResponse(
        url=(
            f"/ui/panels/{panel_id}/wizard/step2?panel_version={version.version}"
            f"&saved=1&page={page}&q={(search or '').strip()}"
        ),
        status_code=303,
    )


@router.get("/genes/inspect", response_class=HTMLResponse, include_in_schema=False)
def inspect_gene_page(
    request: Request,
    symbol: str | None = None,
    genome_build: str = "GRCh38",
    db: Session = Depends(get_db),
):
    gene_symbol = symbol.strip() if symbol else None
    identity = None
    synonyms: list[str] = []
    transcripts: list[TranscriptModel] = []

    if gene_symbol:
        identity = (
            db.query(GeneIdentity)
            .filter(GeneIdentity.genome_build == genome_build)
            .filter(GeneIdentity.gene_symbol == gene_symbol)
            .order_by(GeneIdentity.id.desc())
            .first()
        )
        synonyms = [
            row[0]
            for row in db.query(GeneSynonym.synonym)
            .filter(GeneSynonym.genome_build == genome_build)
            .filter(GeneSynonym.gene_symbol == gene_symbol)
            .order_by(GeneSynonym.synonym.asc())
            .all()
        ]
        transcripts = (
            db.query(TranscriptModel)
            .filter(TranscriptModel.genome_build == genome_build)
            .filter(TranscriptModel.gene_symbol == gene_symbol)
            .order_by(TranscriptModel.id.asc())
            .all()
        )

    return templates.TemplateResponse(
        "gene_inspect.html",
        {
            "request": request,
            "symbol": gene_symbol or "",
            "genome_build": genome_build,
            "identity": identity,
            "synonyms": synonyms,
            "transcripts": transcripts,
        },
    )
