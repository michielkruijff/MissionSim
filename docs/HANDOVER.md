# Handover - 3 December 2026

Written at the end of the first build session (done in Claude chat, not Claude Code) so that work
can continue in Claude Code from a local clone of this repository.

## Where things are

| Thing | Location |
|---|---|
| Source of truth | https://github.com/michielkruijff/MissionSim , branch `main` |
| Live service | https://orbits.up.railway.app (Railway, Dockerfile build, serves API and site) |
| Custom domain | `orbits.delta-utec.com` - CNAME + TXT records were being added in Netlify DNS, pointing at Railway. Not confirmed working at the time of writing. |
| Legacy Delphi sources | on the owner's laptop: `C:\Users\michi\OneDrive\Documents\Delta-Utec IAS\Claude\MissionSim` (YESSIM/MTBSim in the root, `ETBSim\`, REST units, DLLs). Not in this repository. |
| Stale copy | `...\MissionSim\mission-sim\` on the laptop is a file copy of this repo made during the session. Use a fresh clone instead, outside OneDrive. |
| Unused | repo `michielkruijff/QuickOrbit` (created first, never used); `netlify.toml` (only relevant if a Netlify site is put in front; Railway alone serves everything). |
| Original request | `mission spec.txt` in the repo root |

## What exists (v0.1)

- RK4 propagation of position, velocity, attitude quaternion, body rates and mass.
- Gravity J2..J4, Sun/Moon; atmosphere NRLMSIS 2.1 / RefAtm / GOST / exponential; optional constant wind.
- Free-molecular panel aerodynamics (force and torque) on the box and deployed panels.
- Attitude laws nadir, ram, max_power, inertial, none; PD control with torque limits; determination error.
- Two solar panels (body or deployed, optional single-shaft sun tracking), eclipse, battery.
- Thruster: conventional or air-breathing; laws off / constant / drag compensation / intermittent /
  perigee / apogee; hollow-cathode and FEAC neutraliser power.
- Camera GSD, smear, swath; up to 10 ground stations with range and path loss.
- IRI (PyIRI) electron density and IGRF-14 (ppigrf) field along the track, as outputs only.
- Constellations; initial state from elements, Cartesian, TLE (SGP4) or lon/lat/alt/azimuth/flight angle.
- Web UI: input form, presets, zoomable ground track with umbra/penumbra, station circles, swath,
  plots, summary, CSV and config export.

## Verification status

Checked:
- 12 pytest cases pass: time and sidereal angle against the legacy `JD2000`; gravity against the
  potential gradient; element and geodetic round trips; two-body energy; J2 nodal regression
  (-5.001 vs -5.002 deg/day analytic); atmosphere models within a factor of 3 of each other;
  flat-plate free-molecular coefficients; drag compensation balances drag; IRI and IGRF ranges.
- The page was run in a headless browser against a local server without script errors.
- Railway: `/api/health` and `/api/defaults` respond with the current version.

Not checked:
- No comparison against outputs of the legacy simulators (YESSIM, ETBSIM, REST) or their DLLs.
- Map tiles were never seen rendering by the developer session (no tile access there). The first
  tile service (CARTO) asked for an API key; replaced by OpenStreetMap / Esri imagery / OpenTopoMap.
  The owner still has to confirm these show.
- Absolute accuracy of drag coefficients, power and smear figures: plausibility only.
- Long runs on Railway (timeouts, memory) and concurrent users.

## Open items, roughly in priority order

1. Confirm `orbits.delta-utec.com` resolves and has a certificate; confirm the map backgrounds show.
2. HWM wind model: the legacy code used HWM93 via `Atmosphere.dll`. Needs a Fortran build (HWM14) in
   the Docker image; not attempted because the build session had no Fortran compiler.
3. Validation against the legacy code. The DLLs are 32-bit Windows, so this needs a 32-bit Python
   on the laptop with `ctypes`; call signatures are in `RESTglobalvars.pas` (`gtd7_`, `gws5_`) and
   `ETBSim\BEADUTIL.pas` (`iris13`, `igrf`). Compare MSIS density, IRI electron density and IGRF
   field for the same date and position. The `.mtb` / `.ref` case files could also give reference
   trajectories for the orbit propagation.
4. IRI and IGRF are evaluated after the run at output samples. Moving them into the loop is needed
   before magnetic torques (magnetorquers) or plasma effects can act on the dynamics.
5. Re-entry phase, explicitly deferred by the owner: `AntonHeat.pas` (shock, heating),
   `AvanzedTPS.pas` (thermal), `RESTderivative.pas` (flow regimes, Cd vs Mach/Knudsen). The run
   currently stops at 90 km.
6. Known model gaps (see README "Known simplifications"): no solar radiation pressure, no panel
   shadowing, thrust through the centre of mass, no wheel momentum tracking, PD control without
   integral term (steady yaw offset under constant aero torque), events only at output samples.
7. Performance: about 1 s of CPU per orbit at a 1 s step in pure Python; request limit 600 000
   steps. If multi-day runs with attitude dynamics are needed, compile the inner loop (numba or
   similar) or run long jobs asynchronously.

## Interpretations made of the original request

Check these with the owner before building on them:

- "Efficiency at 90 deg" = cell efficiency at normal incidence; power scales with the cosine.
- "Gas inflow into projected front of the box" = rho * V * projected box area * collection efficiency;
  air-breathing thrust = that mass flow * g0 * Isp, no stored propellant used.
- "Attitude determination accuracy" = 1-sigma pointing-knowledge error per axis, 30 s correlated.
- "Max power" = point panel 1 at the Sun, or yaw-steer when the panel is sun-tracking.
- Camera boresight fixed on body +Z. "Smear due to angular motion" is reported twice: total image
  motion (`smear_px`) and the part from body rates relative to the orbit frame (`smear_att_px`).
- Hollow cathode / FEAC models are used as the thruster neutraliser power model.
- Battery and bus load were added (not requested) so thrust can be limited by available power.

## Legacy code findings worth knowing

- `HighOrderAcceleration.pas` overwrites instead of sums dU/dphi in its loop and has all terms
  above J2 set to zero; not ported, replaced by closed-form J3/J4.
- `PR2000Unit.pas`: `PR2000inv` has `/360` where `/3600` is meant on one angle.
- `ETBSim\Beadinit.pas` electron-density table reuses index 8 for its last five rows.
- `RussianSARho` carries the source comment that it does not yet match GOST; ported as is.
