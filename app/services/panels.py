import hashlib
import json
import shutil
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from uuid import uuid4

from app.core.config import settings
from app.models.panel import Panel, PanelArtifact, PanelVersion
from .bedops import sort_bed, merge_bed, summarize_capture_regions, default_qc_dict


@dataclass(frozen=True)
class RegisterPanelInput:
    panel_id: str
    panel_version: str = "."
    panel_ext1_id: str = "."
    panel_ext2_id: str = "."
    elid: str = "."
    genome_version: str = settings.DEFAULT_GENOME


def _hash_file(path: Path) -> tuple[str | None, int | None]:
    try:
        size = path.stat().st_size
        hasher = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                hasher.update(chunk)
        return hasher.hexdigest(), size
    except FileNotFoundError:
        return None, None


def _safe_dir_name(value: str) -> str:
    safe = value.strip().replace("\\", "_").replace("/", "_").replace(" ", "")
    return safe or "version"


def _delete_path_if_within(target: Path, base: Path) -> None:
    """
    Remove a file or directory if it lives inside the configured working directory.
    This prevents accidental deletion of paths outside our storage area.
    """
    resolved_base = base.resolve()
    try:
        resolved_target = target.resolve()
    except FileNotFoundError:
        return
    try:
        resolved_target.relative_to(resolved_base)
    except ValueError:
        return

    if resolved_target.is_dir():
        shutil.rmtree(resolved_target, ignore_errors=True)
    else:
        resolved_target.unlink(missing_ok=True)


def register_panel(db, payload: RegisterPanelInput, bed_upload, bed_filename: str) -> PanelVersion:
    """Create panel + version, save BED, summarize, create QC template, persist artifacts."""

    workdir = Path(settings.WORKING_DIRECTORY)
    workdir.mkdir(parents=True, exist_ok=True)

    panel_dir = workdir / payload.panel_id / _safe_dir_name(payload.panel_version)
    panel_dir.mkdir(parents=True, exist_ok=True)

    if not bed_filename.lower().endswith('.bed'):
        raise ValueError("Uploaded file must end with .bed")


    raw_bed_path = panel_dir / bed_filename
    # bed_upload is a SpooledTemporaryFile (UploadFile.file)
    with open(raw_bed_path, "wb") as out:
        shutil.copyfileobj(bed_upload, out)

    # Sort + merge (same logic as Flask: sort_bed -> merge_bed)
    sorted_bed = sort_bed(str(raw_bed_path))
    merged_bed = merge_bed(sorted_bed)

    summary = summarize_capture_regions(merged_bed)
    summary.update({
        "panel_name": payload.panel_id,
        "panel_version": payload.panel_version,
        "capture_kit": ".",
        "panel_ext1_id": payload.panel_ext1_id,
        "panel_ext2_id": payload.panel_ext2_id,
    })

    qc_template = default_qc_dict()
    qc_path = str(merged_bed).replace(".bed", ".qc.json")
    with open(qc_path, "w", encoding="utf-8") as f:
        json.dump(qc_template, f, indent=2)

    panel = db.get(Panel, payload.panel_id)
    if panel is None:
        panel = Panel(id=payload.panel_id)
        db.add(panel)
        db.flush()

    existing_version = (
        db.query(PanelVersion)
        .filter(PanelVersion.panel_id == payload.panel_id, PanelVersion.version == payload.panel_version)
        .first()
    )
    if existing_version:
        raise ValueError(f"Panel '{payload.panel_id}' already has version '{payload.panel_version}'")

    raw_hash, raw_size = _hash_file(raw_bed_path)
    merged_hash, merged_size = _hash_file(Path(merged_bed))
    qc_hash, qc_size = _hash_file(Path(qc_path))

    version = PanelVersion(
        id=str(uuid4()),
        panel_id=panel.id,
        version=payload.panel_version,
        genome_build=payload.genome_version,
        panel_ext1_id=payload.panel_ext1_id,
        panel_ext2_id=payload.panel_ext2_id,
        elid=payload.elid.replace(" ", "") if payload.elid else ".",
        panel_size_kb=float(summary.get("panel_size", 0) or 0),
        n_regions=int(summary.get("n_regions", 0) or 0),
        mean_target_size=float(summary.get("mean_target_size", 0) or 0),
        min_target_size=int(summary.get("min_target_size", 0) or 0),
        max_target_size=int(summary.get("max_target_size", 0) or 0),
        source_hash=raw_hash,
        qc_template=qc_template,
        created_at=datetime.utcnow(),
    )
    db.add(version)
    db.flush()

    artifacts = [
        PanelArtifact(
            panel_version_id=version.id,
            kind="raw_bed",
            path=str(raw_bed_path),
            sha256=raw_hash,
            size_bytes=raw_size,
        ),
        PanelArtifact(
            panel_version_id=version.id,
            kind="merged_bed",
            path=str(merged_bed),
            sha256=merged_hash,
            size_bytes=merged_size,
        ),
        PanelArtifact(
            panel_version_id=version.id,
            kind="qc_template",
            path=str(qc_path),
            sha256=qc_hash,
            size_bytes=qc_size,
        ),
    ]
    db.add_all(artifacts)
    db.commit()
    db.refresh(version)
    return version


def remove_panel(db, panel_id: str) -> None:
    """
    Delete a panel from the database and clean up any stored artifacts on disk.
    """
    panel = db.get(Panel, panel_id)
    if not panel:
        raise ValueError("Panel not found")

    workdir = Path(settings.WORKING_DIRECTORY).resolve()
    artifact_paths: set[Path] = set()
    for version in panel.versions:
        for artifact in version.artifacts:
            if artifact.path:
                artifact_paths.add(Path(artifact.path))

    panel_dir = workdir / panel.id

    db.delete(panel)
    db.commit()

    for path in artifact_paths:
        _delete_path_if_within(path, workdir)

    _delete_path_if_within(panel_dir, workdir)
