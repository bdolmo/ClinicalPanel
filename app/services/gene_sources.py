import logging
import re
import urllib.request
from urllib.error import HTTPError
from dataclasses import dataclass
from ftplib import FTP
from pathlib import Path

from app.core.config import settings


logger = logging.getLogger(__name__)


@dataclass
class DownloadStats:
    files: list[str]
    versions: dict[str, str]


def _ftp_connect(host: str) -> FTP:
    ftp = FTP(host)
    ftp.login()
    return ftp


def _ensure_dir(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)


def _ftp_get_text(ftp: FTP, remote_path: str) -> str:
    lines: list[str] = []
    ftp.retrlines(f"RETR {remote_path}", lines.append)
    return "\n".join(lines)


def _ftp_download(ftp: FTP, remote_file: str, local_path: Path, force: bool) -> bool:
    if local_path.exists() and not force:
        return False
    _ensure_dir(local_path.parent)
    with open(local_path, "wb") as handle:
        ftp.retrbinary(f"RETR {remote_file}", handle.write)
    return True


def _http_get_text(url: str) -> str:
    with urllib.request.urlopen(url, timeout=60) as resp:
        return resp.read().decode("utf-8")


def _http_download(url: str, local_path: Path, force: bool) -> bool:
    if local_path.exists() and not force:
        return False
    _ensure_dir(local_path.parent)
    with urllib.request.urlopen(url, timeout=60) as resp, open(local_path, "wb") as out:
        out.write(resp.read())
    return True


def _mane_current_release() -> str:
    base = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current"
    text = _http_get_text(f"{base}/README_versions.txt")
    for line in text.splitlines():
        if line.startswith("MANE"):
            parts = line.split("\t")
            if len(parts) > 1:
                return parts[1]
    raise RuntimeError("MANE release not found")


def download_mane(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    root = Path(output_dir or settings.GENE_DATA_DIR)
    base = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current"
    release = _mane_current_release()

    versions = {"MANE": release}
    files: list[str] = []

    for genome_build in ["GRCh37", "GRCh38"]:
        candidates = [
            f"MANE.{genome_build}.v{release}.ensembl_genomic.gff.gz",
            f"MANE.{genome_build}.v{release}.refseq_genomic.gff.gz",
        ]
        dest_dir = root / "MANE" / release / genome_build
        downloaded = False
        errors = []
        for name in candidates:
            dest = dest_dir / name
            try:
                if _http_download(f"{base}/{name}", dest, force):
                    files.append(str(dest))
                downloaded = True
                break
            except HTTPError as e:
                errors.append(f"{name}: {e.code}")
        if not downloaded and errors:
            msg = f"MANE download failed for {genome_build} (tried {', '.join(errors)})"
            if genome_build == "GRCh37":
                logger.warning(msg + " - skipping GRCh37 MANE")
            else:
                logger.error(msg)
                raise RuntimeError(msg)
    return DownloadStats(files=files, versions=versions)


def _refseq_current_release() -> str:
    base = "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers"
    text = _http_get_text(f"{base}/README.txt")
    for line in text.splitlines():
        if line.startswith("name: Homo sapiens"):
            parts = line.split(" ")
            if parts:
                return parts[-1]
    raise RuntimeError("RefSeq release not found")


def download_refseq(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    root = Path(output_dir or settings.GENE_DATA_DIR)
    release = _refseq_current_release()

    versions = {"RefSeq": release}
    files: list[str] = []

    for genome_build in ["GRCh37", "GRCh38"]:
        base = f"https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/{genome_build}_latest/refseq_identifiers"
        gff_name = f"{genome_build}_latest_genomic.gff.gz"
        dest = root / "RefSeq" / release / genome_build / gff_name
        if _http_download(f"{base}/{gff_name}", dest, force):
            files.append(str(dest))
    return DownloadStats(files=files, versions=versions)


def _gencode_current_release(ftp: FTP) -> str:
    ftp.cwd("/")
    ftp.cwd("pub/databases/gencode/Gencode_human/latest_release")
    files = ftp.nlst()
    target = next((f for f in files if f.startswith("gencode.v")), None)
    if not target:
        raise RuntimeError("GENCODE release not found")
    parts = target.split(".")
    return parts[1].replace("v", "")


def download_gencode(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    root = Path(output_dir or settings.GENE_DATA_DIR)
    ftp = _ftp_connect("ftp.ebi.ac.uk")
    release = _gencode_current_release(ftp)

    versions = {"GENCODE": release}
    files: list[str] = []

    for genome_build in ["GRCh37", "GRCh38"]:
        ftp.cwd("/")
        if genome_build == "GRCh37":
            ftp.cwd("pub/databases/gencode/Gencode_human/latest_release/GRCh37_mapping")
            gff_name = f"gencode.v{release}lift37.annotation.gff3.gz"
        else:
            ftp.cwd("pub/databases/gencode/Gencode_human/latest_release")
            gff_name = f"gencode.v{release}.annotation.gff3.gz"
        dest = root / "GENCODE" / release / genome_build / gff_name
        if _ftp_download(ftp, gff_name, dest, force):
            files.append(str(dest))
    ftp.quit()
    return DownloadStats(files=files, versions=versions)


def _ensembl_current_release(ftp: FTP) -> str:
    ftp.cwd("/")
    text = _ftp_get_text(ftp, "pub/current_README")
    for line in text.splitlines():
        if line.startswith("Ensembl Release"):
            parts = line.split(" ")
            if len(parts) >= 3:
                return parts[2]
    raise RuntimeError("Ensembl release not found")


def download_ensembl(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    root = Path(output_dir or settings.GENE_DATA_DIR)
    ftp = _ftp_connect("ftp.ensembl.org")
    release = _ensembl_current_release(ftp)

    versions = {"Ensembl": release}
    files: list[str] = []

    ftp.cwd("/")
    ftp.cwd("pub/current_gff3/homo_sapiens")
    files_list = ftp.nlst()
    pattern = re.compile(r"Homo_sapiens\.GRCh38\.\d+\.gff3\.gz")
    gff38 = next((f for f in files_list if pattern.match(f)), None)
    if gff38:
        dest = root / "Ensembl" / release / "GRCh38" / gff38
        if _ftp_download(ftp, gff38, dest, force):
            files.append(str(dest))

    ftp.cwd("/")
    ftp.cwd("pub/grch37/current/gff3/homo_sapiens")
    files_list = ftp.nlst()
    pattern = re.compile(r"Homo_sapiens\.GRCh37\.\d+\.gff3\.gz")
    gff37 = next((f for f in files_list if pattern.match(f)), None)
    if gff37:
        dest = root / "Ensembl" / release / "GRCh37" / gff37
        if _ftp_download(ftp, gff37, dest, force):
            files.append(str(dest))

    ftp.quit()
    return DownloadStats(files=files, versions=versions)


def _lrg_current_release() -> str:
    base = "https://ftp.ebi.ac.uk/pub/databases/lrgex"
    text = _http_get_text(f"{base}/current_schema_version.txt")
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines:
        raise RuntimeError("LRG release not found")
    return lines[-1]


def download_lrg(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    root = Path(output_dir or settings.GENE_DATA_DIR)
    base = "https://ftp.ebi.ac.uk/pub/databases/lrgex"
    release = _lrg_current_release()

    versions = {"LRG": release}
    files: list[str] = []

    filename = "list_LRGs_transcripts_xrefs.txt"
    dest = root / "LRG" / release / filename
    if _http_download(f"{base}/{filename}", dest, force):
        files.append(str(dest))
    return DownloadStats(files=files, versions=versions)


def download_hgnc(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    root = Path(output_dir or settings.GENE_DATA_DIR)
    url = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
    dest = root / "HGNC" / "current" / "hgnc_complete_set.txt"
    files: list[str] = []
    if _http_download(url, dest, force):
        files.append(str(dest))
    return DownloadStats(files=files, versions={"HGNC": "current"})


def download_all_sources(output_dir: str | None = None, force: bool = False) -> DownloadStats:
    all_files: list[str] = []
    versions: dict[str, str] = {}

    for downloader in [download_mane, download_gencode, download_refseq, download_ensembl, download_lrg, download_hgnc]:
        stats = downloader(output_dir=output_dir, force=force)
        all_files.extend(stats.files)
        versions.update(stats.versions)

    return DownloadStats(files=all_files, versions=versions)
