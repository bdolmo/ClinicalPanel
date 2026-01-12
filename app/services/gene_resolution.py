from sqlalchemy.orm import Session

from app.models.gene_identity import GeneIdentity
from app.models.gene_synonym import GeneSynonym
from app.models.transcript import TranscriptModel


def _normalize_symbol(value: str) -> str:
    return value.strip()


def resolve_gene_symbol(db: Session, symbol: str, genome_build: str) -> str | None:
    symbol = _normalize_symbol(symbol)
    if not symbol:
        return None

    direct = (
        db.query(TranscriptModel.gene_symbol)
        .filter(TranscriptModel.genome_build == genome_build)
        .filter(TranscriptModel.gene_symbol == symbol)
        .first()
    )
    if direct:
        return direct[0]

    identity = (
        db.query(GeneIdentity.gene_symbol)
        .filter(GeneIdentity.genome_build == genome_build)
        .filter((GeneIdentity.hgnc_id == symbol) | (GeneIdentity.ensembl_gene_id == symbol))
        .first()
    )
    if identity:
        return identity[0]

    synonym = (
        db.query(GeneSynonym.gene_symbol)
        .filter(GeneSynonym.genome_build == genome_build)
        .filter(GeneSynonym.synonym == symbol)
        .first()
    )
    if synonym:
        return synonym[0]
    return None


def resolve_gene_symbols(db: Session, symbols: list[str], genome_build: str) -> dict[str, str | None]:
    cleaned = [_normalize_symbol(sym) for sym in symbols if _normalize_symbol(sym)]
    if not cleaned:
        return {}

    resolved: dict[str, str | None] = {sym: None for sym in cleaned}

    # direct gene symbol matches
    direct = (
        db.query(TranscriptModel.gene_symbol)
        .filter(TranscriptModel.genome_build == genome_build)
        .filter(TranscriptModel.gene_symbol.in_(cleaned))
        .distinct()
        .all()
    )
    for (gene_symbol,) in direct:
        resolved[gene_symbol] = gene_symbol

    # HGNC / Ensembl ids in GeneIdentity
    identity_rows = (
        db.query(GeneIdentity.hgnc_id, GeneIdentity.ensembl_gene_id, GeneIdentity.gene_symbol)
        .filter(GeneIdentity.genome_build == genome_build)
        .filter((GeneIdentity.hgnc_id.in_(cleaned)) | (GeneIdentity.ensembl_gene_id.in_(cleaned)))
        .all()
    )
    for hgnc_id, ensg_id, gene_symbol in identity_rows:
        for key in (hgnc_id, ensg_id):
            if key and key in resolved and resolved[key] is None:
                resolved[key] = gene_symbol

    # Synonyms
    synonym_rows = (
        db.query(GeneSynonym.synonym, GeneSynonym.gene_symbol)
        .filter(GeneSynonym.genome_build == genome_build)
        .filter(GeneSynonym.synonym.in_(cleaned))
        .all()
    )
    for synonym, gene_symbol in synonym_rows:
        if synonym in resolved and resolved[synonym] is None:
            resolved[synonym] = gene_symbol

    return resolved
