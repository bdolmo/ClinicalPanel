from datetime import datetime

from sqlalchemy import DateTime, Index, JSON, String, Text
from sqlalchemy.orm import Mapped, mapped_column

from app.core.db import Base


class TranscriptModel(Base):
    __tablename__ = "transcript_model"
    __table_args__ = (
        Index("ix_transcript_model_build_gene", "genome_build", "gene_symbol"),
    )

    id: Mapped[int] = mapped_column(primary_key=True, autoincrement=True)
    genome_build: Mapped[str] = mapped_column(String, index=True)
    gene_symbol: Mapped[str | None] = mapped_column(String, index=True, nullable=True)

    ensembl_gene_id: Mapped[str | None] = mapped_column(String, nullable=True)
    enst_id: Mapped[str | None] = mapped_column(String, index=True, nullable=True)
    ensp_id: Mapped[str | None] = mapped_column(String, nullable=True)

    refseq_cds_complete: Mapped[str | None] = mapped_column(String, index=True, nullable=True)
    refseq_protein_id: Mapped[str | None] = mapped_column(String, nullable=True)

    mane_select: Mapped[str | None] = mapped_column(String, nullable=True)
    mane_plus_clinical: Mapped[str | None] = mapped_column(String, nullable=True)

    lrg_id: Mapped[str | None] = mapped_column(String, nullable=True)
    lrg_transcript: Mapped[str | None] = mapped_column(String, index=True, nullable=True)

    sources: Mapped[list[str] | None] = mapped_column(JSON, nullable=True)
    source_versions: Mapped[dict | None] = mapped_column(JSON, nullable=True)

    created_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)
