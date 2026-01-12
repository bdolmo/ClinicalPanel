from sqlalchemy import String, Text
from sqlalchemy.orm import Mapped, mapped_column

from app.core.db import Base


class LegacyPanel(Base):
    __tablename__ = "panels"

    panel_id: Mapped[str] = mapped_column(String, primary_key=True, index=True)
    panel_version: Mapped[str] = mapped_column(String, default=".")
    genome_version: Mapped[str] = mapped_column(String, default="GRCh37/hg19")

    panel_ext1_id: Mapped[str] = mapped_column(String, default=".")
    panel_ext2_id: Mapped[str] = mapped_column(String, default=".")
    elid: Mapped[str] = mapped_column(String, default=".")

    panel_capture_bed: Mapped[str] = mapped_column(Text)
    panel_summary_json: Mapped[str] = mapped_column(Text)
    qc_json: Mapped[str] = mapped_column(Text)
    last_modified: Mapped[str] = mapped_column(String)

    genes: Mapped[str | None] = mapped_column(Text, nullable=True)
    features_json: Mapped[str | None] = mapped_column(Text, nullable=True)
    roi_json: Mapped[str | None] = mapped_column(Text, nullable=True)
    analysis_json: Mapped[str | None] = mapped_column(Text, nullable=True)
    analysis_bed: Mapped[str | None] = mapped_column(Text, nullable=True)
    disclaimers_json: Mapped[str | None] = mapped_column(Text, nullable=True)
    variant_analysis: Mapped[str | None] = mapped_column(String, nullable=True)
