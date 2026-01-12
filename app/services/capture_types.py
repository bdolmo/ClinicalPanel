import re
from typing import Iterable

from sqlalchemy.orm import Session

from app.models.additional_capture import AdditionalCaptureType


DEFAULT_CAPTURE_TYPES = [
    {
        "code": "cnv_probes",
        "display_name": "CNV probes",
        "pattern": r"(?i)CNV",
        "description": "Capture regions for CNV markers (e.g., GENE2_CNV).",
    },
    {
        "code": "fusion_probes",
        "display_name": "Fusion probes",
        "pattern": r"(?i)FUSION",
        "description": "Break-apart or fusion junction probes (e.g., GENE1_FUSION).",
    },
    {
        "code": "snv_probes",
        "display_name": "SNV probes",
        "pattern": r"(?i)\bSNV\b",
        "description": "Single-nucleotide variant probes (e.g., GENE4_SNV).",
    },
    {
        "code": "promoter_probes",
        "display_name": "Promoters",
        "pattern": r"(?i)PROMOTER",
        "description": "Promoter-focused regions (e.g., GENE3_PROMOTER).",
    },
    {
        "code": "snptrack_probes",
        "display_name": "Tracking probes",
        "pattern": r"(?i)TRACK",
        "description": "Tracking probes such as SNV_TRACKING.",
    },
]


def _validate_pattern(pattern: str) -> None:
    try:
        re.compile(pattern)
    except re.error as exc:
        raise ValueError(f"Invalid regex pattern: {exc}") from exc


def ensure_default_capture_types(db: Session, defaults: Iterable[dict] | None = None) -> None:
    """Insert default capture types if they do not exist yet."""
    defaults = list(defaults) if defaults is not None else DEFAULT_CAPTURE_TYPES
    for entry in defaults:
        code = entry["code"]
        existing = db.query(AdditionalCaptureType).filter_by(code=code).first()
        if existing:
            continue
        _validate_pattern(entry["pattern"])
        db.add(
            AdditionalCaptureType(
                code=entry["code"],
                display_name=entry["display_name"],
                pattern=entry["pattern"],
                description=entry.get("description", ""),
                is_active=True,
            )
        )
    db.commit()
