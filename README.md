# ClinicalPanel (FastAPI skeleton)

Minimal FastAPI app to register and list gene panels (BED upload), inspired by your Flask wizard.

## Quickstart
```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# optional
cp .env.example .env
mkdir -p data/panels

uvicorn app.main:app --reload
```

Open:
- UI: http://127.0.0.1:8000/ui/panels
- API docs: http://127.0.0.1:8000/docs

## What it does today
- Upload a capture BED and register a panel (sort + merge + summarize + create QC JSON).
- List and inspect panels.

Next step (not implemented here): annotation / isoform validation / analysis region selection.
# ClinicalPanel
