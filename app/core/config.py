from pydantic_settings import BaseSettings, SettingsConfigDict


class Settings(BaseSettings):
    model_config = SettingsConfigDict(env_prefix="CLINICALPANEL_", env_file=".env", extra="ignore")

    WORKING_DIRECTORY: str = "./data/panels"
    DB_URL: str = "sqlite:///./data/clinicalpanel.db"
    DEFAULT_GENOME: str = "GRCh37/hg19"
    GENE_DATA_DIR: str = "./data/genes"
    ENSEMBL_REST_BASE: str = "https://rest.ensembl.org"
    ENSEMBL_REST_BASE_GRCH37: str = "https://grch37.rest.ensembl.org"


settings = Settings()
