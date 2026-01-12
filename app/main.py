from fastapi import FastAPI
from fastapi.responses import RedirectResponse
from fastapi.staticfiles import StaticFiles
from pathlib import Path

from app.core.db import Base, SessionLocal, engine
from app.models import gene_identity as _gene_identity
from app.models import gene_synonym as _gene_synonym
from app.models import panel as _panel
from app.models import transcript as _transcript
from app.models import additional_capture as _additional_capture
from app.api.router import api_router
from app.ui.router import router as ui_router
from app.services.migrations import migrate_legacy_panels
from app.services.capture_types import ensure_default_capture_types

def create_app() -> FastAPI:
    app = FastAPI(title="ClinicalPanel", version="0.1.0")

    # DB tables
    Base.metadata.create_all(bind=engine)
    with SessionLocal() as db:
        migrate_legacy_panels(db)
        ensure_default_capture_types(db)

    @app.get("/", include_in_schema=False)
    def root():
        return RedirectResponse(url="/ui/panels")

    # API + UI
    app.include_router(api_router, prefix="/api")
    app.include_router(ui_router, prefix="/ui")
    static_dir = Path(__file__).parent / "static"

    # optional static
    app.mount("/static", StaticFiles(directory="app/static"), name="static")

    return app


app = create_app()
