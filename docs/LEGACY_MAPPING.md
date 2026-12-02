# What was taken from YESSIM / ETBSIM / REST

| Legacy unit (Delphi) | Content | Where it went | Notes |
|---|---|---|---|
| `CootUnit.pas` (ESA COOT20) | constants, Greenwich sidereal angle, Earth rotation rate | `consts.py`, `frames.gmst` | GM, radius and flattening updated to WGS84 / EGM96 values |
| `SolLunaUnit.pas` (ESA SOLUNA) | analytical Sun and Moon ephemeris | `frames.soluna` | ported term by term |
| `PR2000Unit.pas` | precession matrix | `frames.precession_matrix` | the unit uses its `DAY` argument directly as Julian centuries, and `PR2000inv` has `/360` instead of `/3600` on one angle; the port converts days to centuries itself. Not used in the loop (frame is mean-of-date) |
| `BEADUTIL.pas` `JD2000` | calendar to MJD2000 | `frames.jd2000_legacy` (test reference), `frames.mjd2000` | |
| `BEADUTIL.pas` `GetInertialState` | orbital elements to inertial state | `frames.kepler_to_cart` | ported |
| `BEADUTIL.pas` `FindOrbitPars` | state to orbital elements | `frames.cart_to_kepler` | replaced by the standard vector formulation, same special-case conventions |
| `BEADUTIL.pas` `GetBulge`, `GEOC2GEOD` | simple flattening / altitude | `frames.get_bulge`, `altitude_simple`, `ecef_to_geodetic` | polynomial ported (agrees within ~100 m); the loop uses the exact WGS84 conversion |
| `BEADUTIL.pas` `GetLVLH` | local orbital frame | `frames.lvlh_matrix` | axis convention changed to X forward, Z nadir |
| `RESTglobalvars.pas` `transformcoor`, `inversetransformcoor` | lon/lat/alt/velocity/flight angle to inertial and back | `frames.state_from_geographic`, `geographic_from_state` | rewritten with azimuth instead of inclination + North flag |
| `MTBMain.pas` (J2 terms), `J2eqm.for` | J2 acceleration | `gravity.accel_earth` | same form |
| `HighOrderAcceleration.pas` | higher-order gravity | `gravity.accel_earth` (J3, J4) | the original overwrote instead of summed dU/dphi in its loop and had all terms above J2 set to zero; replaced by closed-form zonals checked against the potential gradient |
| `MTBMain.pas` Sun/Moon perturbation | third-body gravity | `gravity.accel_third` | |
| `RESTglobalvars.pas` `SARHO`, `SATemp` (= `BEADUTIL.RHO`) | density / temperature fits | `atmosphere.sarho`, `sa_temp` | ported |
| `RESTglobalvars.pas` `ATST81`, `RussianSARho` | GOST atmosphere | `atmosphere.atst81`, `russian_sarho` | ported verbatim, including the 150 km switch |
| `Atmosphere.dll` (`gtd7_`, MSISE) | advanced atmosphere | `atmosphere.Atmosphere` via `pymsis` | the DLL is compiled Fortran without source; NRLMSIS 2.1 takes the same F10.7 / Ap inputs |
| `AeroCalc.pas` `Calc` | rarefied-flow panel aerodynamics | `aero.fm_coeffs`, `newton_cp0`, `fm_weight`, `aero_force_torque` | per-panel kernel ported and applied to flat box faces instead of a body of revolution; accommodation coefficients added |
| `RESTderivative.pas` | Knudsen number, flow regimes | `aero.knudsen`, `fm_weight` | |
| `MiticoDerivative.pas`, `MiticoAttitude.pas` | attitude propagation | `sim.deriv` | Euler equations kept; Euler-angle kinematics replaced by quaternions |
| `DeimosDCM.pas`, `DeimosGetEuler.pas`, `VECTORS.PAS`, `MiticoVectors.pas` | rotations, vector maths | `vec.py` | |
| `tetherVisib.pas` | Sun direction, shadow test, visibility angle | `frames.eclipse`, `sim.footprint_circle`, station loop in `sim.py` | shadow test extended to umbra / penumbra with the solar disc |
| `RESTworldmap.pas` | ground track on a world map | `frontend/app.js` (Leaflet) | |
| `Input/GSData.txt` | station list (lon, lat, name) | not loaded by default | DJS 63.5E 45.7N, KLP 82.9E 58.2N, ULD 107.6E 51.8N, TsUP 37.7E 55.75N, USK 131.6E 43.9N, PAL, ROT, PUA, INS, SAS, HUB, HAL, BEL |
| `ETBSim/ETBCathode.pas`, `Beadinit.pas` (FEACIV), `ETBMain.pas` (`VfromIV`) | FEAC Fowler-Nordheim I-V and fit, fixed hollow-cathode drop | `propulsion.Cathode`, `feac_fit` | used here as the thruster neutraliser power model |
| `ETBSim/Beadinit.pas` electron-density table | ionosphere along the orbit | `ionosphere.ETB_TABLE` | the source reused index 8 for the last five rows; ported as the evident intent |

## Compiled Fortran DLLs

All are 32-bit Windows builds (checked from the file headers), so they can be called from a 32-bit
Python on Windows through `ctypes` but not on a Linux server. They wrap public models, which are
replaced as follows:

| DLL | Model | Replacement | Status |
|---|---|---|---|
| `Atmosphere.dll` `gtd7_` | MSIS density | NRLMSIS 2.1, `pymsis` | in the loop |
| `Atmosphere.dll` `gws5_` | HWM93 wind | none yet (needs a Fortran build of HWM14); constant wind input instead | open |
| `ETBSim/IRI.dll` `iris13` | IRI | `PyIRI` (pure-Python IRI) | along-track output |
| `MagField.dll` `igrf`, Geopack | IGRF | IGRF-14, `ppigrf` | along-track output |
| `WeatherNow.dll` | weather below 60 km | none | not needed above 90 km |

The DLLs remain useful on the laptop as a reference to compare the replacements against the values
YESSIM / ETBSIM computed.

## Not ported

- **Tether dynamics** (bead model, deployment, brake, electrodynamic current collection): out of scope.
- **Re-entry** (`AntonHeat.pas` shock and heating, `AvanzedTPS.pas` thermal protection, capsule
  aerodynamic databases, Monte-Carlo): kept for a later phase. The aerodynamic kernel already includes
  the continuum branch, and the run stops at 90 km.
- GUI, OpenGL visualisation, FFT and genetic-algorithm optimiser units.
