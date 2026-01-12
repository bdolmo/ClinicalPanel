from sqlalchemy import ForeignKey, Index, Integer, String
from sqlalchemy.orm import Mapped, mapped_column

from app.core.db import Base


class PanelIsoformCache(Base):
    __tablename__ = "panel_isoform_cache"
    __table_args__ = (
        Index("ix_panel_isoform_cache_version_gene", "panel_version_id", "gene"),
        Index("ix_panel_isoform_cache_version_tx", "panel_version_id", "transcript_id"),
    )

    id: Mapped[int] = mapped_column(Integer, primary_key=True, autoincrement=True)
    panel_version_id: Mapped[str] = mapped_column(String, ForeignKey("panel_version.id"), index=True)
    gene: Mapped[str] = mapped_column(String, index=True)  # requested gene symbol
    primary_gene: Mapped[str | None] = mapped_column(String, index=True, nullable=True)
    requested_transcript: Mapped[str | None] = mapped_column(String, nullable=True)
    transcript_id: Mapped[str] = mapped_column(String, index=True)
    refseq: Mapped[str | None] = mapped_column(String, nullable=True)
    mane_select: Mapped[bool] = mapped_column(default=False)
    mane_plus: Mapped[bool] = mapped_column(default=False)
    covered: Mapped[int | None] = mapped_column(Integer, nullable=True)
    total: Mapped[int | None] = mapped_column(Integer, nullable=True)
