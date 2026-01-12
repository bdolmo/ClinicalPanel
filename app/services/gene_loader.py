import gzip
import json
from dataclasses import dataclass
from pathlib import Path

from sqlalchemy.orm import Session

from app.core.config import settings
from app.models.transcript import TranscriptModel


@dataclass
class BuildStats:
    sources: dict[str, int]
    records: int


class GffReader:
    def __init__(self, path: Path) -> None:
        self.path = path

    def parse_attributes(self, raw: str) -> dict:
        attrs = {}
        for part in raw.split(";"):
            if not part:
                continue
            if "=" in part:
                key, value = part.split("=", 1)
            elif " " in part:
                key, value = part.split(" ", 1)
            else:
                key, value = part, ""
            attrs[key] = value.replace("%2C", ",")
        return attrs

    def iter_rows(self):
        opener = gzip.open if self.path.suffix == ".gz" else open
        with opener(self.path, "rt", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                yield parts


def _make_key(genome_build: str, enst: str | None, refseq: str | None, lrg_tx: str | None, gene: str | None) -> tuple:
    if enst:
        return ("enst", genome_build, enst)
    if refseq:
        return ("refseq", genome_build, refseq)
    if lrg_tx:
        return ("lrg", genome_build, lrg_tx)
    return ("gene", genome_build, gene or "")


def _coord_key(genome_build: str, seqid: str, start: int, end: int, strand: str, gene_symbol: str | None) -> tuple:
    return ("coord", genome_build, seqid, int(start), int(end), strand, gene_symbol or "")


def _cds_key(genome_build: str, gene_symbol: str | None, seqid: str, strand: str, intervals: list[tuple[int, int]]) -> tuple:
    signature = ",".join(f"{start}-{end}" for start, end in intervals)
    return ("cds", genome_build, gene_symbol or "", seqid, strand, signature)


def _merge_sources(model: TranscriptModel, source: str, source_version: str | None) -> None:
    sources = model.sources or []
    if source not in sources:
        sources.append(source)
    model.sources = sources
    if source_version:
        versions = model.source_versions or {}
        versions[source] = source_version
        model.source_versions = versions


def _upsert_model(
    records: dict,
    coord_index: dict,
    cds_index: dict,
    genome_build: str,
    source: str,
    source_version: str | None,
    data: dict,
) -> None:
    key = _make_key(
        genome_build,
        data.get("enst_id"),
        data.get("refseq_cds_complete"),
        data.get("lrg_transcript"),
        data.get("gene_symbol"),
    )
    existing = records.get(key)
    coord_key = data.get("coord_key")
    if existing is None and coord_key:
        existing = coord_index.get(coord_key)
    cds_key = data.get("cds_key")
    if existing is None and cds_key:
        existing = cds_index.get(cds_key)
    mane_refseq_key = data.get("mane_refseq_key")
    if existing is None and mane_refseq_key:
        existing = records.get(mane_refseq_key)
    if existing is None:
        model = TranscriptModel(
            genome_build=genome_build,
            gene_symbol=data.get("gene_symbol"),
            ensembl_gene_id=data.get("ensembl_gene_id"),
            enst_id=data.get("enst_id"),
            ensp_id=data.get("ensp_id"),
            refseq_cds_complete=data.get("refseq_cds_complete"),
            refseq_protein_id=data.get("refseq_protein_id"),
            mane_select=data.get("mane_select"),
            mane_plus_clinical=data.get("mane_plus_clinical"),
            lrg_id=data.get("lrg_id"),
            lrg_transcript=data.get("lrg_transcript"),
            sources=[source],
            source_versions={source: source_version} if source_version else {source: None},
        )
        records[key] = model
        if coord_key:
            coord_index[coord_key] = model
        if cds_key:
            cds_index[cds_key] = model
        return

    if key not in records:
        records[key] = existing
    for field in (
        "gene_symbol",
        "ensembl_gene_id",
        "enst_id",
        "ensp_id",
        "refseq_cds_complete",
        "refseq_protein_id",
        "lrg_id",
        "lrg_transcript",
        "mane_select",
        "mane_plus_clinical",
    ):
        value = data.get(field)
        if value and not getattr(existing, field):
            setattr(existing, field, value)
    if coord_key and coord_key not in coord_index:
        coord_index[coord_key] = existing
    if cds_key and cds_key not in cds_index:
        cds_index[cds_key] = existing

    _merge_sources(existing, source, source_version)


def _load_gff_source(
    records: dict,
    coord_index: dict,
    cds_index: dict,
    genome_build: str,
    source: str,
    source_version: str | None,
    path: Path,
) -> int:
    count = 0
    cds_by_tx: dict[str, list[tuple[int, int, str, str | None]]] = {}
    gff = GffReader(path)
    for parts in gff.iter_rows():
        if parts[2] != "CDS":
            continue
        attrs = gff.parse_attributes(parts[8])
        transcript_id = None
        for key in ("Parent", "parent"):
            value = attrs.get(key)
            if not value:
                continue
            transcript_id = value.split(",", 1)[0].strip()
            if transcript_id.startswith("transcript:"):
                transcript_id = transcript_id.split("transcript:", 1)[1]
            break
        if not transcript_id:
            for key in ("transcript_id", "transcript"):
                value = attrs.get(key)
                if value:
                    transcript_id = value
                    break
            if not transcript_id:
                raw_id = attrs.get("ID")
                if raw_id and raw_id.startswith("transcript:"):
                    transcript_id = raw_id.split("transcript:", 1)[1]
        if not transcript_id:
            continue
        gene_symbol = None
        for key in ("gene_name", "gene", "Name", "gene_symbol"):
            value = attrs.get(key)
            if value:
                gene_symbol = value
                break
        cds_by_tx.setdefault(transcript_id, []).append(
            (int(parts[3]), int(parts[4]), parts[6], gene_symbol)
        )

    for parts in gff.iter_rows():
        feature_type = parts[2]
        if feature_type not in ("transcript", "mRNA"):
            continue
        attrs = gff.parse_attributes(parts[8])
        gene_symbol = None
        for key in ("gene_name", "gene", "Name", "gene_symbol"):
            value = attrs.get(key)
            if value:
                gene_symbol = value
                break
        transcript_id = None
        for key in ("transcript_id", "transcript"):
            value = attrs.get(key)
            if value:
                transcript_id = value
                break
        if not transcript_id:
            raw_id = attrs.get("ID")
            if raw_id and raw_id.startswith("transcript:"):
                transcript_id = raw_id.split("transcript:", 1)[1]
        if not transcript_id and not gene_symbol:
            continue
        mane_select = None
        mane_plus = None
        tag = attrs.get("tag", "")
        if "MANE_Select" in tag:
            mane_select = "Y"
        if "MANE_Plus_Clinical" in tag:
            mane_plus = "Y"
        refseq_from_attrs = None
        for key in ("Dbxref", "dbxref", "Db_xref", "db_xref", "xref", "Xref"):
            value = attrs.get(key)
            if not value:
                continue
            for part in value.split(","):
                part = part.strip()
                if "RefSeq:" in part:
                    refseq_from_attrs = part.split("RefSeq:", 1)[1]
                    break
                if part.startswith(("NM_", "NR_", "XM_", "XR_")):
                    refseq_from_attrs = part
                    break
            if refseq_from_attrs:
                break
        gene_id = ""
        for key in ("gene_id", "ID"):
            value = attrs.get(key)
            if value:
                gene_id = value
                break
        protein_id = ""
        for key in ("protein_id", "protein"):
            value = attrs.get(key)
            if value:
                protein_id = value
                break
        coord = _coord_key(
            genome_build,
            parts[0],
            int(parts[3]),
            int(parts[4]),
            parts[6],
            gene_symbol,
        )

        cds_key = None
        cds_intervals = cds_by_tx.get(transcript_id) if transcript_id else None
        if cds_intervals:
            seqid = parts[0]
            strand = parts[6]
            intervals = sorted((start, end) for start, end, _s, _g in cds_intervals)
            cds_key = _cds_key(genome_build, gene_symbol, seqid, strand, intervals)

        refseq_id = (
            transcript_id
            if transcript_id and transcript_id.startswith("NM_")
            else refseq_from_attrs
        )
        mane_refseq_key = None
        if refseq_id and (mane_select or mane_plus):
            mane_refseq_key = _make_key(genome_build, None, refseq_id, None, gene_symbol)

        data = {
            "gene_symbol": gene_symbol,
            "ensembl_gene_id": gene_id if gene_id.startswith("ENSG") else None,
            "enst_id": transcript_id if transcript_id and transcript_id.startswith("ENST") else None,
            "ensp_id": protein_id if protein_id.startswith("ENSP") else None,
            "refseq_cds_complete": refseq_id,
            "refseq_protein_id": protein_id if protein_id.startswith("NP_") else None,
            "mane_select": mane_select,
            "mane_plus_clinical": mane_plus,
            "coord_key": coord,
            "cds_key": cds_key,
            "mane_refseq_key": mane_refseq_key,
        }
        _upsert_model(records, coord_index, cds_index, genome_build, source, source_version, data)
        count += 1
    return count


def _load_lrg_xrefs(
    records: dict,
    coord_index: dict,
    cds_index: dict,
    genome_builds: list[str],
    source: str,
    source_version: str | None,
    path: Path,
) -> int:
    count = 0
    with open(path, "r", encoding="utf-8", errors="ignore") as handle:
        header = handle.readline().rstrip("\n")
        cols = header.split("\t")
        idx = {name.lower(): i for i, name in enumerate(cols)}
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            def pick(keys):
                for key in keys:
                    if key in idx and idx[key] < len(parts):
                        val = parts[idx[key]].strip()
                        if val:
                            return val
                return None

            gene_symbol = pick(["gene", "gene_symbol", "hgnc_symbol"])
            lrg_id = pick(["lrg_id", "lrg"])
            lrg_tx = pick(["lrg_transcript", "lrg_transcript_id"])
            enst_id = pick(["ensembl_transcript", "ensembl_transcript_id"])
            refseq_tx = pick(["refseq_transcript", "refseq_cds", "refseq"])
            refseq_protein = pick(["refseq_protein", "refseq_protein_id"])

            if not any([gene_symbol, lrg_id, lrg_tx, enst_id, refseq_tx]):
                continue

            for genome_build in genome_builds:
                data = {
                    "gene_symbol": gene_symbol,
                    "enst_id": enst_id,
                    "refseq_cds_complete": refseq_tx,
                    "refseq_protein_id": refseq_protein,
                    "lrg_id": lrg_id,
                    "lrg_transcript": lrg_tx,
                }
                _upsert_model(records, coord_index, cds_index, genome_build, source, source_version, data)
                count += 1
    return count


def build_transcript_models(
    db: Session,
    base_dir: str | None = None,
    genome_builds: list[str] | None = None,
    replace: bool = False,
) -> BuildStats:
    root = Path(base_dir or settings.GENE_DATA_DIR)
    genome_builds = genome_builds or ["GRCh37", "GRCh38"]

    if replace:
        db.query(TranscriptModel).delete()
        db.commit()

    records: dict = {}
    coord_index: dict = {}
    cds_index: dict = {}
    sources_count: dict[str, int] = {}

    for source in ["MANE", "GENCODE", "RefSeq", "Ensembl"]:
        source_dir = root / source
        if not source_dir.exists():
            continue
        msg = f" INFO: Building resource {source}"
        print(msg)
        for version_dir in source_dir.iterdir():
            if not version_dir.is_dir():
                continue
            source_version = version_dir.name
            for genome_build in genome_builds:
                gb_dir = version_dir / genome_build
                if not gb_dir.exists():
                    continue
                for path in gb_dir.glob("*.gff*"):
                    count = _load_gff_source(
                        records,
                        coord_index,
                        cds_index,
                        genome_build,
                        source,
                        source_version,
                        path,
                    )
                    sources_count[source] = sources_count.get(source, 0) + count

    lrg_dir = root / "LRG"
    if lrg_dir.exists():
        for version_dir in lrg_dir.iterdir():
            if not version_dir.is_dir():
                continue
            source_version = version_dir.name
            lrg_path = version_dir / "list_LRGs_transcripts_xrefs.txt"
            if lrg_path.exists():
                count = _load_lrg_xrefs(
                    records,
                    coord_index,
                    cds_index,
                    genome_builds,
                    "LRG",
                    source_version,
                    lrg_path,
                )
                sources_count["LRG"] = sources_count.get("LRG", 0) + count

    db.add_all(records.values())
    db.commit()

    return BuildStats(sources=sources_count, records=len(records))
