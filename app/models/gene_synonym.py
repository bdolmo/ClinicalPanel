from datetime import datetime

from sqlalchemy import DateTime, String
from sqlalchemy.orm import Mapped, mapped_column

from app.core.db import Base


class GeneSynonym(Base):
    __tablename__ = "gene_synonym"

    id: Mapped[int] = mapped_column(primary_key=True, autoincrement=True)
    genome_build: Mapped[str] = mapped_column(String, index=True)
    gene_symbol: Mapped[str] = mapped_column(String, index=True)
    synonym: Mapped[str] = mapped_column(String, index=True)
    source: Mapped[str] = mapped_column(String, default="ensembl")
    created_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)
