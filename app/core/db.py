from pathlib import Path

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker, DeclarativeBase

from .config import settings


class Base(DeclarativeBase):
    pass


def _ensure_sqlite_dir(url: str) -> None:
    """
    Create parent directory for SQLite files so the engine can open the database.
    """
    if not url.startswith("sqlite"):
        return
    path_str = None
    if url.startswith("sqlite:///"):
        path_str = url.replace("sqlite:///", "", 1)
    elif url.startswith("sqlite:////"):
        # absolute path on Unix-like (sqlite:////tmp/foo.db)
        path_str = "/" + url.replace("sqlite:////", "", 1)
    if not path_str:
        return
    db_path = Path(path_str)
    if not db_path.is_absolute():
        db_path = Path.cwd() / db_path
    db_path.parent.mkdir(parents=True, exist_ok=True)


# ensure directory exists before engine instantiation
_ensure_sqlite_dir(settings.DB_URL)

# check_same_thread required for SQLite + FastAPI (sync) usage
engine = create_engine(
    settings.DB_URL,
    connect_args={"check_same_thread": False} if settings.DB_URL.startswith("sqlite") else {},
    future=True,
)
SessionLocal = sessionmaker(bind=engine, autoflush=False, autocommit=False, future=True)


def get_db():
    db = SessionLocal()
    try:
        yield db
    finally:
        db.close()
