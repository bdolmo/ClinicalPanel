from fastapi import APIRouter
from . import genes, panels

api_router = APIRouter()
api_router.include_router(panels.router, prefix="/panels", tags=["panels"])
api_router.include_router(genes.router, prefix="/genes", tags=["genes"])
