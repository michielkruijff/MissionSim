# Delta-Utec Mission Simulator

Mission simulator for a box-shaped smallsat in (V)LEO with drag, electric propulsion, attitude
dynamics and control, power, camera and ground-station coverage. The physics core is a Python port of
the reusable parts of the 2005-2008 Delphi simulators YESSIM (MTBSim), ETBSIM and REST - see
`docs/LEGACY_MAPPING.md` for what came from which unit and what was left out.

```
backend/            FastAPI service + physics package (deploy on Railway)
  missionsim/       consts, vec, frames, gravity, atmosphere, ionosphere, magnetic, aero, propulsion, sim
  app.py            POST /api/simulate, GET /api/defaults, GET /api/health
frontend/           static site (deploy on Netlify): input form, zoomable ground-track map, plots
tests/              physics regression tests (pytest)
Dockerfile, railway.json, netlify.toml
```

## Run locally

```
pip install -r backend/requirements.txt
cd backend
uvicorn app:app --port 8000
```

Open http://localhost:8000 - the backend also serves the frontend. Tests: `python -m pytest tests`.

## Deploy

Live: API and site on Railway at https://orbits.up.railway.app, public address https://orbits.delta-utec.com.

1. **GitHub** - from this folder:
   `git init && git add . && git commit -m "Mission simulator v0.1" && git branch -M main`
   `git remote add origin https://github.com/<account>/mission-sim.git && git push -u origin main`
   (If this folder is inside OneDrive, copy it to a non-synced location first; OneDrive and `.git` do not mix well.)
2. **Railway** - New project > Deploy from GitHub repo. `railway.json` selects the Dockerfile and the
   health check. Generate a public domain under Settings > Networking.
   Optional variable `ALLOWED_ORIGINS` (default allows `https://orbits.delta-utec.com` and `https://mission.delta-utec.com`).
3. **Netlify** - New site from the same repo; `netlify.toml` publishes `frontend/`.
   Put the Railway domain in `netlify.toml` (the `/api/*` proxy) **or** in `frontend/config.js`
   (`window.MISSIONSIM_API = 'https://<railway-domain>'`). The proxy has a ~26 s limit on Netlify,
   so use `config.js` if you expect long runs.
4. **DNS** - add `orbits.delta-utec.com` as a custom domain in Netlify and create the CNAME record
   Netlify shows you at your DNS provider.

The Railway service alone also serves the complete site, so steps 3-4 can point the domain at
Railway instead if you prefer a single service.

## Model summary

| Topic | Implementation |
|---|---|
| Integrator | fixed-step RK4 on position, velocity, quaternion, body rates, mass |
| Gravity | point mass, J2, J2-J3, J2-J4; Sun and Moon third body (ESA SOLUNA ephemeris) |
| Atmosphere | NRLMSIS 2.1 (pymsis), RefAtm fit, GOST/ATST81, exponential; co-rotating, optional constant wind |
| Aerodynamics | free-molecular panel model (pressure + shear, wall temperature, accommodation), Newtonian continuum side with Knudsen blending; force and torque on 6 box faces + deployed panels; no shadowing |
| Attitude | Euler rigid-body equations, gravity-gradient torque, PD control with per-axis torque limit, determination error as a 30 s Gauss-Markov process; or ideal (kinematic) pointing |
| Control laws | nadir, ram, max_power, inertial, none |
| Power | 2 panels, body-mounted or deployed, optional single-shaft sun tracking, conical umbra/penumbra, battery energy balance |
| Propulsion | conventional (thrust, Isp, propellant) or air-breathing (collected flow x Isp); laws: off, constant, drag compensation, intermittent, perigee, apogee; hollow-cathode or FEAC neutraliser power |
| Camera | boresight +Z: distance to ground point, GSD, incidence, smear in pixels during shutter, swath edges |
| Ground stations | up to 10: best visible station, range, elevation, free-space path loss, visibility circles |
| Ionosphere | IRI via PyIRI (electron density, NmF2, hmF2 along the track), Chapman layer or ETBSIM table; output only |
| Magnetic field | IGRF-14 via ppigrf along the track, in the local east/north/up frame and in body axes; output only |

Body axes in the nominal attitude: +X flight direction, +Z nadir, +Y = Z x X.
Inertial frame: mean equatorial of date. All API output in SI unless the column name says otherwise.

### Known simplifications

- No solar radiation pressure, no magnetic torques (the field is output only), no HWM wind model (constant wind only).
- IRI and IGRF are evaluated at the output samples after the run; IRI layer parameters are interpolated from a 15-minute UT grid.
- Thrust acts through the centre of mass. Reaction-wheel momentum is not tracked (torque limit only).
- Sun-tracking and deployed panels do not shadow the body or each other (power or aerodynamics).
- `perigee` / `apogee` thrusting uses the osculating true anomaly, which is noisy for near-circular orbits.
- Events (AOS/LOS, eclipse entry) are detected at output samples.
- A server limit of 600 000 integration steps per request applies (all satellites together).
