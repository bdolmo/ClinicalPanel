from datetime import datetime

from pydantic import BaseModel, Field


class PanelArtifactOut(BaseModel):
    kind: str
    path: str
    sha256: str | None = None
    size_bytes: int | None = None
    created_at: datetime

    class Config:
        from_attributes = True


class PanelVersionOut(BaseModel):
    id: str
    panel_id: str
    version: str
    genome_build: str
    status: str
    created_at: datetime
    created_by: str | None = None

    panel_ext1_id: str
    panel_ext2_id: str
    elid: str

    panel_size_kb: float
    n_regions: int
    mean_target_size: float
    min_target_size: int
    max_target_size: int
    source_hash: str | None = None

    qc_template: dict | None = None
    features_config: dict | None = None
    roi_config: dict | None = None
    analysis_config: dict | None = None
    disclaimers: dict | None = None
    genes: str | None = None

    panel_summary: dict = Field(default_factory=dict)
    artifacts: list[PanelArtifactOut] = Field(default_factory=list)

    class Config:
        from_attributes = True


class PanelOut(BaseModel):
    id: str
    display_name: str | None = None
    description: str | None = None
    created_at: datetime
    latest_version: PanelVersionOut | None = None

    class Config:
        from_attributes = True


class PanelDetailOut(PanelOut):
    versions: list[PanelVersionOut] = Field(default_factory=list)


class PanelListOut(BaseModel):
    panels: list[PanelOut]


class IsoformTranscriptOut(BaseModel):
    id: str
    refseq: str | None = None
    mane_select: bool = False
    mane_plus: bool = False
    covered_exons: str | None = None


class IsoformGeneRowOut(BaseModel):
    gene: str
    primary_gene: str
    requested: str | None = None
    has_any: bool = False
    visible: list[IsoformTranscriptOut] = Field(default_factory=list)
    other: list[IsoformTranscriptOut] = Field(default_factory=list)


class IsoformPageOut(BaseModel):
    panel_id: str
    panel_version: str
    page: int
    per_page: int
    total_genes: int
    total_pages: int
    genes: list[IsoformGeneRowOut] = Field(default_factory=list)
    selected_transcripts: dict[str, list[str]] = Field(default_factory=dict)
    missing_in_bed: list[str] = Field(default_factory=list)
    mane_enabled: bool = False
