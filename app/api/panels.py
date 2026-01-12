from fastapi import APIRouter, Depends, File, Form, HTTPException, Response, UploadFile
from sqlalchemy.orm import Session

from app.core.db import get_db
from app.models.panel import Panel, PanelArtifact, PanelVersion
from app.schemas.panel import (
    PanelDetailOut,
    PanelListOut,
    PanelOut,
    PanelVersionOut,
    PanelArtifactOut,
    IsoformPageOut,
)
from app.services.panels import RegisterPanelInput, register_panel, remove_panel
from app.services.panel_isoforms import get_isoform_page, IsoformRequest
from app.ui.router import _FEATURE_DEFAULTS


router = APIRouter()

def _summary_from_version(version: PanelVersion) -> dict:
    return {
        "panel_size": version.panel_size_kb,
        "mean_target_size": version.mean_target_size,
        "min_target_size": version.min_target_size,
        "max_target_size": version.max_target_size,
        "n_regions": version.n_regions,
    }


def _artifact_out(artifact: PanelArtifact) -> PanelArtifactOut:
    return PanelArtifactOut(
        kind=artifact.kind,
        path=artifact.path,
        sha256=artifact.sha256,
        size_bytes=artifact.size_bytes,
        created_at=artifact.created_at,
    )


def _version_out(version: PanelVersion) -> PanelVersionOut:
    artifacts = [_artifact_out(a) for a in version.artifacts]
    return PanelVersionOut(
        id=version.id,
        panel_id=version.panel_id,
        version=version.version,
        genome_build=version.genome_build,
        status=version.status,
        created_at=version.created_at,
        created_by=version.created_by,
        panel_ext1_id=version.panel_ext1_id,
        panel_ext2_id=version.panel_ext2_id,
        elid=version.elid,
        panel_size_kb=version.panel_size_kb,
        n_regions=version.n_regions,
        mean_target_size=version.mean_target_size,
        min_target_size=version.min_target_size,
        max_target_size=version.max_target_size,
        source_hash=version.source_hash,
        qc_template=version.qc_template,
        features_config=version.features_config,
        roi_config=version.roi_config,
        analysis_config=version.analysis_config,
        disclaimers=version.disclaimers,
        genes=version.genes,
        panel_summary=_summary_from_version(version),
        artifacts=artifacts,
    )


@router.get("/", response_model=PanelListOut)
def list_panels(db: Session = Depends(get_db)):
    panels = db.query(Panel).order_by(Panel.id.asc()).all()
    out = []
    for panel in panels:
        latest_version = (
            db.query(PanelVersion)
            .filter(PanelVersion.panel_id == panel.id)
            .order_by(PanelVersion.created_at.desc())
            .first()
        )
        out.append(PanelOut(
            id=panel.id,
            display_name=panel.display_name,
            description=panel.description,
            created_at=panel.created_at,
            latest_version=_version_out(latest_version) if latest_version else None,
        ))
    return PanelListOut(panels=out)


@router.get("/{panel_id}", response_model=PanelDetailOut)
def get_panel(panel_id: str, db: Session = Depends(get_db)):
    panel = db.get(Panel, panel_id)
    if not panel:
        raise HTTPException(status_code=404, detail="Panel not found")
    versions = (
        db.query(PanelVersion)
        .filter(PanelVersion.panel_id == panel.id)
        .order_by(PanelVersion.created_at.desc())
        .all()
    )
    return PanelDetailOut(
        id=panel.id,
        display_name=panel.display_name,
        description=panel.description,
        created_at=panel.created_at,
        latest_version=_version_out(versions[0]) if versions else None,
        versions=[_version_out(v) for v in versions],
    )


@router.get("/{panel_id}/isoforms", response_model=IsoformPageOut)
def list_panel_isoforms(
    panel_id: str,
    panel_version: str | None = None,
    page: int = 1,
    per_page: int = 5,
    q: str | None = None,
    db: Session = Depends(get_db),
):
    panel = db.get(Panel, panel_id)
    if not panel:
        raise HTTPException(status_code=404, detail="Panel not found")
    version_query = db.query(PanelVersion).filter(PanelVersion.panel_id == panel_id)
    if panel_version:
        version_query = version_query.filter(PanelVersion.version == panel_version)
    version = version_query.order_by(PanelVersion.created_at.desc()).first()
    if not version:
        raise HTTPException(status_code=404, detail="Panel version not found")

    payload = IsoformRequest(
        panel_id=panel_id,
        panel_version=panel_version,
        page=page,
        per_page=per_page,
        search=q,
    )
    page_data = get_isoform_page(db, panel, version, payload, _FEATURE_DEFAULTS)
    return IsoformPageOut(**page_data)


@router.delete("/{panel_id}", status_code=204)
def delete_panel(panel_id: str, db: Session = Depends(get_db)):
    try:
        remove_panel(db, panel_id)
    except ValueError:
        raise HTTPException(status_code=404, detail="Panel not found")
    except Exception as exc:
        raise HTTPException(status_code=500, detail=f"Failed to delete panel: {exc}")
    return Response(status_code=204)


@router.post("/", response_model=PanelDetailOut, status_code=201)
async def create_panel(
    panel_id: str = Form(...),
    panel_version: str = Form("."),
    panel_ext1_id: str = Form("."),
    panel_ext2_id: str = Form("."),
    elid: str = Form("."),
    genome_version: str = Form("GRCh37/hg19"),
    panel_bed: UploadFile = File(...),
    db: Session = Depends(get_db),
):
    try:
        payload = RegisterPanelInput(
            panel_id=panel_id,
            panel_version=panel_version,
            panel_ext1_id=panel_ext1_id,
            panel_ext2_id=panel_ext2_id,
            elid=elid,
            genome_version=genome_version,
        )
        panel = register_panel(db, payload, panel_bed.file, panel_bed.filename)
    except ValueError as e:
        raise HTTPException(status_code=400, detail=str(e))
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Unexpected error: {e}")

    panel = db.get(Panel, panel_id)
    versions = (
        db.query(PanelVersion)
        .filter(PanelVersion.panel_id == panel.id)
        .order_by(PanelVersion.created_at.desc())
        .all()
    )
    return PanelDetailOut(
        id=panel.id,
        display_name=panel.display_name,
        description=panel.description,
        created_at=panel.created_at,
        latest_version=_version_out(versions[0]) if versions else None,
        versions=[_version_out(v) for v in versions],
    )
