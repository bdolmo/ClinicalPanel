import csv
import logging
from dataclasses import dataclass
from pathlib import Path

from sqlalchemy import distinct
from sqlalchemy.orm import Session

from app.core.config import settings
from app.models.gene_identity import GeneIdentity
from app.models.gene_synonym import GeneSynonym
from app.models.transcript import TranscriptModel


logger = logging.getLogger(__name__)


@dataclass
class SynonymStats:
    records: int
    genes: int
    identities: int


def _split_pipe(raw: str | None) -> list[str]:
    if not raw:
        return []
    return [part.strip() for part in raw.split("|") if part.strip()]


def _load_hgnc_index(path: Path) -> dict[str, dict]:
    index: dict[str, dict] = {}
    with open(path, "r", encoding="utf-8", errors="ignore") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            symbol = (row.get("symbol") or "").strip()
            if not symbol:
                continue
            alias_symbols = _split_pipe(row.get("alias_symbol"))
            prev_symbols = _split_pipe(row.get("prev_symbol"))
            synonyms = set(alias_symbols + prev_symbols)
            hgnc_id = (row.get("hgnc_id") or "").strip() or None
            ensembl_gene_ids = _split_pipe(row.get("ensembl_gene_id"))
            ensembl_gene_id = ensembl_gene_ids[0] if ensembl_gene_ids else None
            record = {
                "symbol": symbol,
                "hgnc_id": hgnc_id,
                "ensembl_gene_id": ensembl_gene_id,
                "synonyms": synonyms,
            }
            for key in [symbol] + alias_symbols + prev_symbols:
                if key and key not in index:
                    index[key] = record
    return index


def build_gene_synonyms(
    db: Session,
    genome_build: str = "GRCh38",
    replace: bool = False,
    limit: int | None = None,
    delay_s: float = 0.1,
) -> SynonymStats:
    if replace:
        db.query(GeneSynonym).filter(GeneSynonym.genome_build == genome_build).delete()
        db.query(GeneIdentity).filter(GeneIdentity.genome_build == genome_build).delete()
        db.commit()

    hgnc_path = Path(settings.GENE_DATA_DIR) / "HGNC" / "current" / "hgnc_complete_set.txt"
    if not hgnc_path.exists():
        raise RuntimeError(f"HGNC dataset missing: {hgnc_path}")
    hgnc_index = _load_hgnc_index(hgnc_path)

    query = (
        db.query(distinct(TranscriptModel.gene_symbol))
        .filter(TranscriptModel.genome_build == genome_build)
        .filter(TranscriptModel.gene_symbol.isnot(None))
    )
    if limit:
        query = query.limit(limit)

    records = 0
    genes = 0
    identities = 0

    for (symbol,) in query:
        if not symbol:
            continue
        record = hgnc_index.get(symbol)
        if not record:
            logger.debug("No HGNC entry for %s (%s)", symbol, genome_build)
            continue
        synonyms = sorted(record.get("synonyms") or [])
        hgnc_id = record.get("hgnc_id")
        ensembl_gene_id = record.get("ensembl_gene_id")
        genes += 1
        db.add(GeneIdentity(
            genome_build=genome_build,
            gene_symbol=symbol,
            hgnc_id=hgnc_id,
            ensembl_gene_id=ensembl_gene_id,
            source="hgnc",
        ))
        identities += 1
        for syn in synonyms:
            db.add(GeneSynonym(
                genome_build=genome_build,
                gene_symbol=symbol,
                synonym=syn,
                source="hgnc",
            ))
            records += 1
        if delay_s:
            logger.debug("HGNC synonym build delay requested (%s) but ignored", delay_s)

    db.commit()
    return SynonymStats(records=records, genes=genes, identities=identities)
