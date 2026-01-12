from datetime import datetime

from sqlalchemy import DateTime, Float, ForeignKey, Integer, JSON, String, Text
from sqlalchemy.orm import Mapped, mapped_column, relationship

from app.core.db import Base


class Panel(Base):
    __tablename__ = "panel"

    id: Mapped[str] = mapped_column(String, primary_key=True, index=True)
    display_name: Mapped[str | None] = mapped_column(String, nullable=True)
    description: Mapped[str | None] = mapped_column(Text, nullable=True)
    created_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)

    versions: Mapped[list["PanelVersion"]] = relationship(
        back_populates="panel",
        cascade="all, delete-orphan",
    )


class PanelVersion(Base):
    __tablename__ = "panel_version"

    id: Mapped[str] = mapped_column(String, primary_key=True, index=True)
    panel_id: Mapped[str] = mapped_column(ForeignKey("panel.id"), index=True)
    version: Mapped[str] = mapped_column(String, index=True)
    genome_build: Mapped[str] = mapped_column(String, default="GRCh37/hg19")
    status: Mapped[str] = mapped_column(String, default="draft")
    created_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)
    created_by: Mapped[str | None] = mapped_column(String, nullable=True)

    panel_ext1_id: Mapped[str] = mapped_column(String, default=".")
    panel_ext2_id: Mapped[str] = mapped_column(String, default=".")
    elid: Mapped[str] = mapped_column(String, default=".")

    panel_size_kb: Mapped[float] = mapped_column(Float, default=0.0)
    n_regions: Mapped[int] = mapped_column(Integer, default=0)
    mean_target_size: Mapped[float] = mapped_column(Float, default=0.0)
    min_target_size: Mapped[int] = mapped_column(Integer, default=0)
    max_target_size: Mapped[int] = mapped_column(Integer, default=0)
    source_hash: Mapped[str | None] = mapped_column(String, nullable=True)

    genes: Mapped[str | None] = mapped_column(Text, nullable=True)
    qc_template: Mapped[dict | None] = mapped_column(JSON, nullable=True)
    features_config: Mapped[dict | None] = mapped_column(JSON, nullable=True)
    roi_config: Mapped[dict | None] = mapped_column(JSON, nullable=True)
    analysis_config: Mapped[dict | None] = mapped_column(JSON, nullable=True)
    disclaimers: Mapped[dict | None] = mapped_column(JSON, nullable=True)

    panel: Mapped["Panel"] = relationship(back_populates="versions")
    artifacts: Mapped[list["PanelArtifact"]] = relationship(
        back_populates="panel_version",
        cascade="all, delete-orphan",
    )


class PanelArtifact(Base):
    __tablename__ = "panel_artifact"

    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    panel_version_id: Mapped[str] = mapped_column(ForeignKey("panel_version.id"), index=True)
    kind: Mapped[str] = mapped_column(String, index=True)
    path: Mapped[str] = mapped_column(Text)
    sha256: Mapped[str | None] = mapped_column(String, nullable=True, index=True)
    size_bytes: Mapped[int | None] = mapped_column(Integer, nullable=True)
    created_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)

    panel_version: Mapped["PanelVersion"] = relationship(back_populates="artifacts")
