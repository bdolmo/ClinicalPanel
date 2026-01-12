from datetime import datetime

from sqlalchemy import DateTime, String
from sqlalchemy.orm import Mapped, mapped_column

from app.core.db import Base


class GeneIdentity(Base):
    __tablename__ = "gene_identity"

    id: Mapped[int] = mapped_column(primary_key=True, autoincrement=True)
    genome_build: Mapped[str] = mapped_column(String, index=True)
    gene_symbol: Mapped[str] = mapped_column(String, index=True)
    hgnc_id: Mapped[str | None] = mapped_column(String, index=True, nullable=True)
    ensembl_gene_id: Mapped[str | None] = mapped_column(String, index=True, nullable=True)
    source: Mapped[str] = mapped_column(String, default="ensembl")
    created_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)
