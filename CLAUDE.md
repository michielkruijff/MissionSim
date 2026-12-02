# MissionSim - instructions for Claude Code

Mission simulator for a box-shaped smallsat in VLEO (drag, electric propulsion, attitude, power,
camera, ground stations). Python physics core + FastAPI backend + static frontend.
Read `docs/HANDOVER.md` first for the current state and open items, then `README.md` (model summary,
deploy) and `docs/LEGACY_MAPPING.md` (what was ported from the owner's 2005 Delphi simulators).

## Commands

```
pip install -r backend/requirements.txt pytest
python -m pytest tests -q                    # physics regression tests, ~15 s, must stay green
cd backend && uvicorn app:app --port 8000    # serves API and frontend at http://localhost:8000
```

## Layout

- `backend/missionsim/sim.py` - main loop, config defaults, output columns. Start here.
- `backend/missionsim/{frames,gravity,atmosphere,ionosphere,magnetic,aero,propulsion,vec,consts}.py`
- `backend/app.py` - `/api/simulate`, `/api/defaults`, `/api/health`; also serves `frontend/`.
- `frontend/app.js` - form schema (`SCHEMA`), presets, plot groups (`GROUPS`), Leaflet map.
- `tests/test_physics.py`

## Conventions that are easy to break

- SI units internally. Inertial frame = mean equatorial of date. Quaternion `(w,x,y,z)` rotates
  body to inertial. Body axes in nominal attitude: +X flight direction, +Z nadir (camera), +Y = Z x X.
- The inner loop uses plain Python floats and tuples on purpose (speed). Do not introduce numpy
  there; numpy is fine in the post-run steps (IRI, IGRF).
- Output: `COLUMNS` in `sim.py` and the `row` tuple in `simulate_one` must stay in the same order.
  A new column also needs an entry in `GROUPS` in `frontend/app.js` to be plotted.
- A new input needs: a default in `default_config()`, reading it in `sim.py`, and a `SCHEMA` entry.
- Docstrings name the Delphi unit a routine was ported from; keep that when editing.
- Do not claim a port is validated against the legacy code: no legacy outputs were compared yet.

## Deploy

Push to `main` -> Railway rebuilds from `Dockerfile` and redeploys (https://orbits.up.railway.app).
After a push, check `/api/health` and load the page once.
