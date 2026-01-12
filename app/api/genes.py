from fastapi import APIRouter, Depends
from pydantic import BaseModel
from sqlalchemy.orm import Session

from app.core.db import get_db
from app.services.gene_loader import build_transcript_models
from app.services.gene_sources import download_all_sources
from app.services.gene_synonyms import build_gene_synonyms
from app.services.gene_resolution import resolve_gene_symbols


router = APIRouter()


class GeneBuildRequest(BaseModel):
    base_dir: str | None = None
    genome_builds: list[str] | None = None
    replace: bool = False


class GeneBuildResponse(BaseModel):
    records: int
    sources: dict[str, int]


@router.post("/build", response_model=GeneBuildResponse)
def build_genes(payload: GeneBuildRequest, db: Session = Depends(get_db)):
    stats = build_transcript_models(
        db,
        base_dir=payload.base_dir,
        genome_builds=payload.genome_builds,
        replace=payload.replace,
    )
    return GeneBuildResponse(records=stats.records, sources=stats.sources)


class GeneUpdateRequest(BaseModel):
    base_dir: str | None = None
    genome_builds: list[str] | None = None
    replace: bool = False
    force_download: bool = False
    build_synonyms: bool = False
    synonym_genome_builds: list[str] | None = None
    synonym_limit: int | None = None


class GeneUpdateResponse(BaseModel):
    records: int
    sources: dict[str, int]
    downloads: list[str]
    source_versions: dict[str, str]
    synonyms: dict[str, int]


@router.post("/update", response_model=GeneUpdateResponse)
def update_genes(payload: GeneUpdateRequest, db: Session = Depends(get_db)):
    download_stats = download_all_sources(
        output_dir=payload.base_dir,
        force=payload.force_download,
    )
    build_stats = build_transcript_models(
        db,
        base_dir=payload.base_dir,
        genome_builds=payload.genome_builds,
        replace=payload.replace,
    )
    synonym_stats = {"records": 0, "genes": 0, "identities": 0}
    if payload.build_synonyms:
        builds = payload.synonym_genome_builds or payload.genome_builds or ["GRCh37", "GRCh38"]
        for build in builds:
            stats = build_gene_synonyms(
                db,
                genome_build=build,
                replace=payload.replace,
                limit=payload.synonym_limit,
            )
            synonym_stats["records"] += stats.records
            synonym_stats["genes"] += stats.genes
            synonym_stats["identities"] += stats.identities
    return GeneUpdateResponse(
        records=build_stats.records,
        sources=build_stats.sources,
        downloads=download_stats.files,
        source_versions=download_stats.versions,
        synonyms=synonym_stats,
    )


class GeneSynonymBuildRequest(BaseModel):
    genome_builds: list[str] | None = None
    replace: bool = False
    limit: int | None = None


class GeneSynonymBuildResponse(BaseModel):
    records: int
    genes: int
    identities: int


@router.post("/synonyms/build", response_model=GeneSynonymBuildResponse)
def build_synonyms(payload: GeneSynonymBuildRequest, db: Session = Depends(get_db)):
    builds = payload.genome_builds or ["GRCh37", "GRCh38"]
    totals = {"records": 0, "genes": 0, "identities": 0}
    for build in builds:
        stats = build_gene_synonyms(
            db,
            genome_build=build,
            replace=payload.replace,
            limit=payload.limit,
        )
        totals["records"] += stats.records
        totals["genes"] += stats.genes
        totals["identities"] += stats.identities
    return GeneSynonymBuildResponse(
        records=totals["records"],
        genes=totals["genes"],
        identities=totals["identities"],
    )


class GeneResolveRequest(BaseModel):
    symbols: list[str]
    genome_build: str = "GRCh38"


class GeneResolveResponse(BaseModel):
    resolved: dict[str, str | None]


@router.post("/resolve", response_model=GeneResolveResponse)
def resolve_genes(payload: GeneResolveRequest, db: Session = Depends(get_db)):
    resolved = resolve_gene_symbols(db, payload.symbols, payload.genome_build)
    return GeneResolveResponse(resolved=resolved)
