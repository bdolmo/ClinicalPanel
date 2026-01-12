import json
from datetime import datetime
from pathlib import Path
from uuid import uuid4

from sqlalchemy import inspect
from sqlalchemy.orm import Session

from app.core.db import engine
from app.models.panel import Panel, PanelArtifact, PanelVersion


def _hash_file(path: Path) -> tuple[str | None, int | None]:
    try:
        size = path.stat().st_size
        import hashlib

        hasher = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                hasher.update(chunk)
        return hasher.hexdigest(), size
    except FileNotFoundError:
        return None, None


def _parse_json(value: str | None) -> dict | None:
    if not value:
        return None
    try:
        return json.loads(value)
    except Exception:
        return None


def _parse_dt(value: str | None) -> datetime:
    if not value:
        return datetime.utcnow()
    try:
        return datetime.strptime(value, "%d/%m/%Y %H:%M:%S")
    except Exception:
        return datetime.utcnow()


def migrate_legacy_panels(db: Session) -> None:
    inspector = inspect(engine)
    if "panels" not in inspector.get_table_names():
        return

    from app.models.legacy_panel import LegacyPanel

    if db.query(Panel).first():
        return

    legacy_rows = db.query(LegacyPanel).all()
    if not legacy_rows:
        return

    for legacy in legacy_rows:
        panel = db.get(Panel, legacy.panel_id)
        if panel is None:
            panel = Panel(id=legacy.panel_id)
            db.add(panel)
            db.flush()

        summary = _parse_json(legacy.panel_summary_json) or {}
        qc_template = None
        if legacy.qc_json:
            qc_path = Path(legacy.qc_json)
            if qc_path.exists():
                try:
                    qc_template = json.loads(qc_path.read_text(encoding="utf-8"))
                except Exception:
                    qc_template = None

        created_at = _parse_dt(legacy.last_modified)
        version = PanelVersion(
            id=str(uuid4()),
            panel_id=panel.id,
            version=legacy.panel_version,
            genome_build=legacy.genome_version,
            status="migrated",
            created_at=created_at,
            panel_ext1_id=legacy.panel_ext1_id,
            panel_ext2_id=legacy.panel_ext2_id,
            elid=legacy.elid,
            panel_size_kb=float(summary.get("panel_size", 0) or 0),
            n_regions=int(summary.get("n_regions", 0) or 0),
            mean_target_size=float(summary.get("mean_target_size", 0) or 0),
            min_target_size=int(summary.get("min_target_size", 0) or 0),
            max_target_size=int(summary.get("max_target_size", 0) or 0),
            genes=legacy.genes,
            qc_template=qc_template,
            features_config=_parse_json(legacy.features_json),
            roi_config=_parse_json(legacy.roi_json),
            analysis_config=_parse_json(legacy.analysis_json),
            disclaimers=_parse_json(legacy.disclaimers_json),
        )
        db.add(version)
        db.flush()

        artifacts = []
        if legacy.panel_capture_bed:
            path = Path(legacy.panel_capture_bed)
            sha256, size_bytes = _hash_file(path)
            artifacts.append(PanelArtifact(
                panel_version_id=version.id,
                kind="merged_bed",
                path=str(path),
                sha256=sha256,
                size_bytes=size_bytes,
                created_at=created_at,
            ))
        if legacy.qc_json:
            path = Path(legacy.qc_json)
            sha256, size_bytes = _hash_file(path)
            artifacts.append(PanelArtifact(
                panel_version_id=version.id,
                kind="qc_template",
                path=str(path),
                sha256=sha256,
                size_bytes=size_bytes,
                created_at=created_at,
            ))
        if legacy.analysis_bed:
            path = Path(legacy.analysis_bed)
            sha256, size_bytes = _hash_file(path)
            artifacts.append(PanelArtifact(
                panel_version_id=version.id,
                kind="analysis_bed",
                path=str(path),
                sha256=sha256,
                size_bytes=size_bytes,
                created_at=created_at,
            ))

        if artifacts:
            db.add_all(artifacts)

    db.commit()
