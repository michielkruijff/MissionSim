"""FastAPI service for the Delta-Utec mission simulator (deploy on Railway)."""
import os
import time
from pathlib import Path

from fastapi import FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.middleware.gzip import GZipMiddleware
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from missionsim import __version__
from missionsim.sim import simulate, default_config, COLUMNS, ATT_LAWS
from missionsim.atmosphere import MODELS as ATM_MODELS
from missionsim.ionosphere import MODELS as ION_MODELS

app = FastAPI(title="Delta-Utec Mission Simulator", version=__version__)
origins = [o.strip() for o in os.environ.get(
    "ALLOWED_ORIGINS", "https://orbits.delta-utec.com,https://mission.delta-utec.com,http://localhost:8000,http://localhost:8888").split(",")]
app.add_middleware(CORSMiddleware, allow_origins=origins, allow_methods=["*"], allow_headers=["*"])
app.add_middleware(GZipMiddleware, minimum_size=2000)


@app.get("/api/health")
def health():
    return {"status": "ok", "version": __version__}


@app.get("/api/defaults")
def defaults():
    return {"config": default_config(), "columns": COLUMNS,
            "options": {"attitude_laws": ATT_LAWS, "atmosphere_models": ATM_MODELS,
                        "ionosphere_models": ION_MODELS,
                        "thrust_laws": ["off", "constant", "drag_compensation", "intermittent", "perigee", "apogee"],
                        "thruster_modes": ["none", "conventional", "airbreathing"],
                        "initial_types": ["kepler", "cartesian", "tle", "geographic"]}}


@app.post("/api/simulate")
async def run(request: Request):
    try:
        cfg = await request.json()
    except Exception:
        raise HTTPException(400, "request body must be JSON")
    t0 = time.time()
    try:
        out = simulate(cfg)
    except (ValueError, KeyError, TypeError) as ex:
        raise HTTPException(422, f"configuration error: {ex}")
    out["meta"]["runtime_s"] = round(time.time() - t0, 2)
    return out


# Serve the frontend too when it sits next to the backend (local use / single-service deploy).
_front = Path(__file__).resolve().parent.parent / "frontend"
if _front.is_dir():
    @app.get("/")
    def index():
        return FileResponse(_front / "index.html")
    app.mount("/", StaticFiles(directory=_front), name="frontend")
