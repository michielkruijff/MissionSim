/* Delta-Utec Mission Simulator - frontend (form, map, plots). */
(() => {
const API = (window.MISSIONSIM_API || '').replace(/\/$/, '');
const $ = s => document.querySelector(s);
const AX = ['+x', '-x', '+y', '-y', '+z', '-z'];
let cfg = null, defaults = null, result = null, sat = 0, extraPlots = [];

// ---------------------------------------------------------------- form schema
const is = (p, ...v) => c => v.includes(get(c, p));
const SCHEMA = [
  ['Run', true, [
    ['epoch', 'Start epoch (UTC)', 'text'],
    ['duration_s', 'Duration', 'num', {u: 's'}],
    ['dt_s', 'Integration step', 'num', {u: 's'}],
    ['output_dt_s', 'Output interval', 'num', {u: 's'}],
    ['note', 'Rule of thumb: attitude dynamics on: step 0.5-2 s. Off (ideal pointing): step 5-20 s, good for multi-day runs.'],
  ]],
  ['Initial conditions', true, [
    ['initial.type', 'Input type', 'sel', {o: ['kepler', 'cartesian', 'tle', 'geographic']}],
    ['initial.kepler.alt_perigee_km', 'Perigee altitude', 'num', {u: 'km', s: is('initial.type', 'kepler')}],
    ['initial.kepler.alt_apogee_km', 'Apogee altitude', 'num', {u: 'km', s: is('initial.type', 'kepler')}],
    ['initial.kepler.inc_deg', 'Inclination', 'num', {u: 'deg', s: is('initial.type', 'kepler')}],
    ['initial.kepler.raan_deg', 'RAAN', 'num', {u: 'deg', s: is('initial.type', 'kepler')}],
    ['initial.kepler.argp_deg', 'Argument of perigee', 'num', {u: 'deg', s: is('initial.type', 'kepler')}],
    ['initial.kepler.nu_deg', 'True anomaly', 'num', {u: 'deg', s: is('initial.type', 'kepler')}],
    ['initial.cartesian.r_km', 'Position X Y Z', 'vec3', {u: 'km', s: is('initial.type', 'cartesian')}],
    ['initial.cartesian.v_km_s', 'Velocity dX dY dZ', 'vec3', {u: 'km/s', s: is('initial.type', 'cartesian')}],
    ['initial.tle.line1', 'TLE line 1', 'area', {s: is('initial.type', 'tle')}],
    ['initial.tle.line2', 'TLE line 2', 'area', {s: is('initial.type', 'tle')}],
    ['note', 'The TLE is propagated with SGP4 to the start epoch.', null, {s: is('initial.type', 'tle')}],
    ['initial.geographic.lat_deg', 'Latitude (geodetic)', 'num', {u: 'deg', s: is('initial.type', 'geographic')}],
    ['initial.geographic.lon_deg', 'Longitude', 'num', {u: 'deg', s: is('initial.type', 'geographic')}],
    ['initial.geographic.alt_km', 'Altitude', 'num', {u: 'km', s: is('initial.type', 'geographic')}],
    ['initial.geographic.speed_m_s', 'Speed', 'num', {u: 'm/s', s: is('initial.type', 'geographic')}],
    ['initial.geographic.azimuth_deg', 'Azimuth (from North)', 'num', {u: 'deg', s: is('initial.type', 'geographic')}],
    ['initial.geographic.flight_path_deg', 'Flight-path angle', 'num', {u: 'deg', s: is('initial.type', 'geographic')}],
    ['initial.geographic.earth_relative', 'Speed is Earth-relative', 'bool', {s: is('initial.type', 'geographic')}],
  ]],
  ['Constellation', false, [
    ['constellation.count', 'Number of satellites', 'num'],
    ['constellation.planes', 'Orbital planes', 'num'],
    ['constellation.raan_spread_deg', 'RAAN spread over planes', 'num', {u: 'deg'}],
    ['constellation.phase_spread_deg', 'In-plane spread', 'num', {u: 'deg'}],
    ['constellation.walker_f', 'Walker phasing factor F', 'num'],
    ['constellation.altitude_offset_km', 'Altitude offset first / last', 'vec2', {u: 'km'}],
  ]],
  ['Spacecraft box', true, [
    ['spacecraft.box_m', 'Box size X Y Z', 'vec3', {u: 'm'}],
    ['spacecraft.mass_kg', 'Dry mass', 'num', {u: 'kg'}],
    ['spacecraft.propellant_kg', 'Propellant', 'num', {u: 'kg'}],
    ['spacecraft.com_offset_m', 'Centre of mass offset', 'vec3', {u: 'm'}],
    ['spacecraft.wall_temp_K', 'Wall temperature', 'num', {u: 'K'}],
    ['spacecraft.sigma_n', 'Normal accommodation', 'num'],
    ['spacecraft.sigma_t', 'Tangential accommodation', 'num'],
    ['spacecraft.battery_Wh', 'Battery', 'num', {u: 'Wh'}],
    ['spacecraft.bus_load_W', 'Bus load', 'num', {u: 'W'}],
    ['note', 'Body axes in nominal attitude: +X flight direction, +Z nadir (camera), +Y completes the triad. Inertia is taken from a uniform box.'],
  ]],
  ['Solar panels', false, [0, 1].flatMap(i => [
    ['h', 'Panel ' + (i + 1)],
    [`spacecraft.panels.${i}.enabled`, 'Enabled', 'bool'],
    [`spacecraft.panels.${i}.mount`, 'Mounting', 'sel', {o: ['body', 'deployed']}],
    [`spacecraft.panels.${i}.normal`, 'Cell normal', 'sel', {o: AX}],
    [`spacecraft.panels.${i}.width_m`, 'Width', 'num', {u: 'm'}],
    [`spacecraft.panels.${i}.length_m`, 'Length', 'num', {u: 'm'}],
    [`spacecraft.panels.${i}.efficiency`, 'Efficiency at 90° incidence', 'num'],
    [`spacecraft.panels.${i}.sun_tracking`, 'Sun tracking (single shaft)', 'bool', {s: c => get(c, `spacecraft.panels.${i}.mount`) === 'deployed'}],
    [`spacecraft.panels.${i}.shaft`, 'Shaft / wing axis', 'sel', {o: ['x', 'y', 'z'], s: c => get(c, `spacecraft.panels.${i}.mount`) === 'deployed'}],
    [`spacecraft.panels.${i}.side`, 'Wing side (+1 / -1)', 'num', {s: c => get(c, `spacecraft.panels.${i}.mount`) === 'deployed'}],
  ]).concat([['note', 'Deployed panels add drag and aerodynamic torque as flat plates; body-mounted panels do not.']])],
  ['Attitude', true, [
    ['attitude.law', 'Control law', 'sel', {o: ['nadir', 'ram', 'max_power', 'inertial', 'none']}],
    ['attitude.dynamics', 'Propagate attitude dynamics', 'bool'],
    ['attitude.max_torque_Nm', 'Max control torque X Y Z', 'vec3', {u: 'N·m'}],
    ['attitude.determination_accuracy_deg', 'Determination accuracy (1σ)', 'num', {u: 'deg'}],
    ['attitude.bandwidth_rad_s', 'Controller bandwidth', 'num', {u: 'rad/s'}],
    ['attitude.damping', 'Damping ratio', 'num'],
    ['attitude.initial_offset_deg', 'Initial roll pitch yaw offset', 'vec3', {u: 'deg'}],
    ['attitude.initial_rates_deg_s', 'Initial extra body rates', 'vec3', {u: 'deg/s'}],
    ['note', 'nadir: camera down, X forward. ram: X into the relative wind. max_power: panel 1 to the Sun (or yaw steering with a tracking panel). none: free motion under aerodynamic and gravity-gradient torque.'],
  ]],
  ['Thruster', true, [
    ['thruster.mode', 'Type', 'sel', {o: ['conventional', 'airbreathing', 'none']}],
    ['thruster.control_law', 'Thrust law', 'sel', {o: ['off', 'constant', 'drag_compensation', 'intermittent', 'perigee', 'apogee']}],
    ['thruster.axis', 'Thrust direction (force on s/c)', 'sel', {o: AX}],
    ['thruster.thrust_N', 'Thrust level', 'num', {u: 'N', s: is('thruster.mode', 'conventional')}],
    ['thruster.isp_s', 'Specific impulse', 'num', {u: 's'}],
    ['thruster.efficiency', 'Thruster efficiency', 'num'],
    ['thruster.collection_efficiency', 'Intake collection efficiency', 'num', {s: is('thruster.mode', 'airbreathing')}],
    ['thruster.intake_area_m2', 'Intake area (0 = projected box front)', 'num', {u: 'm²', s: is('thruster.mode', 'airbreathing')}],
    ['thruster.period_s', 'Cycle period', 'num', {u: 's', s: is('thruster.control_law', 'intermittent')}],
    ['thruster.duty_cycle', 'Duty cycle', 'num', {s: is('thruster.control_law', 'intermittent')}],
    ['thruster.arc_deg', 'Burn arc around apsis', 'num', {u: 'deg', s: is('thruster.control_law', 'perigee', 'apogee')}],
    ['thruster.power_limited', 'Limit thrust to available power', 'bool'],
    ['thruster.ion_molar_mass', 'Propellant molar mass', 'num', {u: 'g/mol', s: is('thruster.mode', 'conventional')}],
    ['h', 'Neutraliser'],
    ['thruster.cathode.model', 'Cathode model', 'sel', {o: ['hollow', 'feac', 'none']}],
    ['thruster.cathode.voltage_drop_V', 'Voltage drop', 'num', {u: 'V', s: is('thruster.cathode.model', 'hollow')}],
    ['thruster.cathode.keeper_power_W', 'Keeper / heater power', 'num', {u: 'W', s: is('thruster.cathode.model', 'hollow')}],
    ['thruster.cathode.feac_a', 'FEAC a (per tip)', 'num', {u: 'A/V²', s: is('thruster.cathode.model', 'feac')}],
    ['thruster.cathode.feac_b', 'FEAC b', 'num', {u: 'V', s: is('thruster.cathode.model', 'feac')}],
    ['thruster.cathode.feac_tips', 'FEAC number of tips', 'num', {s: is('thruster.cathode.model', 'feac')}],
    ['note', 'Air-breathing: thrust = collection efficiency × ρ V A × g₀ Isp, no propellant used.', null, {s: is('thruster.mode', 'airbreathing')}],
  ]],
  ['Camera', false, [
    ['camera.fov_deg', 'Field of view along / across', 'vec2', {u: 'deg'}],
    ['camera.pixels', 'Pixels along / across', 'vec2'],
    ['camera.shutter_s', 'Shutter time', 'num', {u: 's'}],
    ['note', 'Boresight is body +Z.'],
  ]],
  ['Environment models', false, [
    ['models.gravity_degree', 'Earth gravity', 'sel', {o: [0, 2, 3, 4], l: ['point mass', 'J2', 'J2-J3', 'J2-J4']}],
    ['models.sun', 'Sun gravity', 'bool'],
    ['models.moon', 'Moon gravity', 'bool'],
    ['models.gravity_gradient', 'Gravity-gradient torque', 'bool'],
    ['atmosphere.model', 'Atmosphere', 'sel', {o: ['nrlmsis', 'refatm', 'gost', 'exponential'], l: ['NRLMSIS 2.1', 'RefAtm (YESSIM fit)', 'GOST / ATST81', 'Exponential']}],
    ['atmosphere.f107', 'F10.7 daily', 'num', {s: is('atmosphere.model', 'nrlmsis')}],
    ['atmosphere.f107a', 'F10.7 81-day average', 'num', {s: is('atmosphere.model', 'nrlmsis')}],
    ['atmosphere.ap', 'Ap index', 'num', {s: is('atmosphere.model', 'nrlmsis')}],
    ['atmosphere.exospheric_temp_K', 'Exospheric temperature', 'num', {u: 'K', s: is('atmosphere.model', 'refatm', 'exponential')}],
    ['atmosphere.rho0', 'Ground density', 'num', {u: 'kg/m³', s: is('atmosphere.model', 'exponential')}],
    ['atmosphere.scale_height_m', 'Scale height', 'num', {u: 'm', s: is('atmosphere.model', 'exponential')}],
    ['atmosphere.density_scale', 'Density multiplier', 'num'],
    ['atmosphere.wind_east_m_s', 'Wind, eastward', 'num', {u: 'm/s'}],
    ['atmosphere.wind_north_m_s', 'Wind, northward', 'num', {u: 'm/s'}],
    ['ionosphere.model', 'Ionosphere', 'sel', {o: ['iri', 'chapman', 'table', 'none'], l: ['IRI (PyIRI)', 'Chapman layer', 'ETBSIM orbit table', 'none']}],
    ['models.magnetic_field', 'Magnetic field (IGRF-14)', 'bool'],
    ['note', 'IRI and IGRF are evaluated along the track at the output samples. Wind is a constant offset relative to the co-rotating atmosphere.'],
  ]],
  ['Ground stations', false, [['gs'], ['comms.frequency_MHz', 'Downlink frequency', 'num', {u: 'MHz'}]]],
];

const PRESETS = {
  'Default: 250 km SSO, drag compensation': {},
  'Air-breathing EP, 200 km': {initial: {kepler: {alt_perigee_km: 200, alt_apogee_km: 200}},
    thruster: {mode: 'airbreathing', control_law: 'drag_compensation', isp_s: 3500, collection_efficiency: 0.4}},
  'No thrust: decay from 220 km (3 days, ideal pointing)': {duration_s: 259200, dt_s: 10, output_dt_s: 120,
    attitude: {dynamics: false}, thruster: {control_law: 'off'}, initial: {kepler: {alt_perigee_km: 220, alt_apogee_km: 220}}},
  'Free tumbling, no control': {attitude: {law: 'none', initial_offset_deg: [0, 10, 15]}, thruster: {control_law: 'off'}},
  'Sun-tracking wings, max power': {attitude: {law: 'max_power'}, spacecraft: {panels: [
    {enabled: true, normal: '-z', width_m: 0.25, length_m: 0.6, mount: 'deployed', sun_tracking: true, shaft: 'y', side: 1, efficiency: 0.29},
    {enabled: true, normal: '-z', width_m: 0.25, length_m: 0.6, mount: 'deployed', sun_tracking: true, shaft: 'y', side: -1, efficiency: 0.29}]}},
  'Constellation: 6 satellites, 3 planes': {dt_s: 5, attitude: {dynamics: false},
    constellation: {count: 6, planes: 3, raan_spread_deg: 360, phase_spread_deg: 360, walker_f: 1}},
  'Perigee thrusting, 220 x 400 km': {thruster: {control_law: 'perigee', arc_deg: 90}, initial: {kepler: {alt_perigee_km: 220, alt_apogee_km: 400}}},
};

const GROUPS = [
  ['Altitude', ['alt_km', 'alt_perigee_km', 'alt_apogee_km'], 'km', true],
  ['Semi-major axis', ['sma_km'], 'km'],
  ['Eccentricity', ['ecc'], ''],
  ['Inclination / RAAN / arg. perigee', ['inc_deg', 'raan_deg', 'argp_deg'], 'deg'],
  ['Position XYZ', ['x', 'y', 'z'], 'm'],
  ['Velocity', ['vx', 'vy', 'vz'], 'm/s'],
  ['Attitude vs orbit frame', ['roll_deg', 'pitch_deg', 'yaw_deg'], 'deg', true],
  ['Attitude vs velocity', ['aoa_deg', 'sideslip_deg', 'nadir_err_deg'], 'deg'],
  ['Inertial quaternion', ['q0', 'q1', 'q2', 'q3'], ''],
  ['Body rates', ['wx_deg_s', 'wy_deg_s', 'wz_deg_s'], 'deg/s'],
  ['Control torque', ['tq_ctrl_x', 'tq_ctrl_y', 'tq_ctrl_z'], 'N·m', true],
  ['Disturbance torques', ['tq_aero_uNm', 'tq_gg_uNm'], 'µN·m'],
  ['Drag & thrust', ['drag_mN', 'thrust_mN', 'thrust_avail_mN'], 'mN', true],
  ['Solar power', ['p_solar_W', 'p_panel1_W', 'p_panel2_W', 'p_thruster_W'], 'W', true],
  ['Battery', ['battery_Wh'], 'Wh'],
  ['Air density', ['rho'], 'kg/m³', true, 'log'],
  ['Atmosphere temperature', ['temp_K'], 'K'],
  ['Electron density (local, F2 peak)', ['ne_m3', 'nmf2_m3'], 'm⁻³', false, 'log'],
  ['F2 peak height', ['hmf2_km', 'alt_km'], 'km'],
  ['Magnetic field, local frame', ['b_total_nT', 'b_east_nT', 'b_north_nT', 'b_up_nT'], 'nT'],
  ['Magnetic field, body frame', ['b_body_x_nT', 'b_body_y_nT', 'b_body_z_nT'], 'nT'],
  ['Illumination (1 = sun, 0 = umbra)', ['illum'], ''],
  ['Ground station link', ['gs', 'gs_elev_deg'], 'station no. / deg'],
  ['Station range', ['gs_range_km'], 'km'],
  ['Free-space path loss', ['fspl_dB'], 'dB'],
  ['Camera resolution (GSD)', ['gsd_x_m', 'gsd_y_m'], 'm/pixel', true],
  ['Image smear during shutter', ['smear_px', 'smear_att_px'], 'pixels', true],
  ['Camera ground distance & swath', ['cam_range_km', 'swath_km'], 'km'],
  ['Mass & delta-v', ['mass_kg', 'dv_m_s'], 'kg, m/s'],
  ['Drag coefficient & frontal area', ['cd_eff', 'front_area_m2'], ''],
];

// ---------------------------------------------------------------- utilities
function get(o, path) { return path.split('.').reduce((a, k) => (a == null ? a : a[k]), o); }
function set(o, path, v) { const ks = path.split('.'); const last = ks.pop(); ks.reduce((a, k) => a[k], o)[last] = v; }
function merge(a, b) {
  if (Array.isArray(b) || typeof b !== 'object' || b === null) return b;
  const out = Array.isArray(a) ? [...a] : {...a};
  for (const k in b) out[k] = (a && typeof a[k] === 'object' && a[k] !== null && !Array.isArray(b[k])) ? merge(a[k], b[k]) : b[k];
  return out;
}
const clone = o => JSON.parse(JSON.stringify(o));
const el = (tag, attrs = {}, ...kids) => { const e = document.createElement(tag); Object.entries(attrs).forEach(([k, v]) => k in e ? e[k] = v : e.setAttribute(k, v)); kids.forEach(k => e.append(k)); return e; };
const fmt = (v, d = 3) => v == null ? '–' : (Math.abs(v) >= 1e5 || (Math.abs(v) < 1e-3 && v !== 0) ? v.toExponential(2) : (+v.toFixed(d)).toString());
function status(msg, cls = '') { const s = $('#status'); s.textContent = msg; s.className = cls; }

// ---------------------------------------------------------------- form
function numInput(path, idx) {
  const cur = idx == null ? get(cfg, path) : get(cfg, path)[idx];
  const i = el('input', {type: 'text', className: 'num', value: cur ?? ''});
  i.onchange = () => { const v = parseFloat(i.value); if (isNaN(v)) { i.value = cur; return; } idx == null ? set(cfg, path, v) : get(cfg, path)[idx] = v; };
  return i;
}
function renderForm() {
  const open = new Set([...document.querySelectorAll('#form details[open]')].map(d => d.dataset.t));
  const first = !document.querySelector('#form details');
  const form = $('#form'); const scroll = form.scrollTop; form.innerHTML = '';
  for (const [title, defOpen, fields] of SCHEMA) {
    const box = el('div', {className: 'fields'});
    for (const [path, label, type, x = {}] of fields) {
      if (x.s && !x.s(cfg)) continue;
      if (path === 'note') { box.append(el('div', {className: 'note'}, label)); continue; }
      if (path === 'h') { box.append(el('h4', {}, label)); continue; }
      if (path === 'gs') { box.append(gsTable()); continue; }
      const lab = el('label', {}, label); if (x.u) lab.append(el('small', {}, x.u));
      let inp;
      if (type === 'num') inp = numInput(path);
      else if (type === 'vec3' || type === 'vec2') { inp = el('div', {className: type === 'vec3' ? 'vec' : 'vec2'}); get(cfg, path).forEach((_, k) => inp.append(numInput(path, k))); }
      else if (type === 'bool') { inp = el('input', {type: 'checkbox', checked: !!get(cfg, path)}); inp.onchange = () => { set(cfg, path, inp.checked); renderForm(); }; }
      else if (type === 'sel') { inp = el('select'); x.o.forEach((o, k) => inp.append(el('option', {value: o, selected: get(cfg, path) == o}, (x.l ? x.l[k] : String(o)).replace(/_/g, ' ')))); inp.onchange = () => { const o = x.o.find(o => String(o) === inp.value); set(cfg, path, o); renderForm(); }; }
      else if (type === 'area') { box.append(el('label', {className: 'wide'}, label)); inp = el('textarea', {rows: 2, value: get(cfg, path) || '', spellcheck: false}); inp.onchange = () => set(cfg, path, inp.value); box.append(inp); continue; }
      else { inp = el('input', {type: 'text', value: get(cfg, path) ?? '', className: 'wide'}); inp.onchange = () => set(cfg, path, inp.value); lab.className = 'wide'; }
      box.append(lab, inp);
    }
    const d = el('details', {}, el('summary', {}, title), box); d.dataset.t = title;
    if (first ? defOpen : open.has(title)) d.open = true;
    form.append(d);
  }
  form.scrollTop = scroll;
}
function gsTable() {
  const t = el('table', {className: 'gs'}, el('tr', {}, ...['Name', 'Lat', 'Lon', 'Alt m', 'Min el', ''].map(h => el('th', {}, h))));
  cfg.ground_stations.forEach((g, i) => {
    const cell = (k, num) => { const inp = el('input', {type: 'text', value: g[k], className: num ? 'num' : ''}); inp.onchange = () => { g[k] = num ? (parseFloat(inp.value) || 0) : inp.value; }; return el('td', {}, inp); };
    const del = el('button', {title: 'Remove'}, '×'); del.onclick = () => { cfg.ground_stations.splice(i, 1); renderForm(); };
    t.append(el('tr', {}, cell('name'), cell('lat_deg', 1), cell('lon_deg', 1), cell('alt_m', 1), cell('min_elevation_deg', 1), el('td', {}, del)));
  });
  const wrap = el('div', {className: 'wide'}, t);
  if (cfg.ground_stations.length < 10) { const add = el('button', {className: 'ghost'}, '+ Add station'); add.onclick = () => { cfg.ground_stations.push({name: 'GS' + (cfg.ground_stations.length + 1), lat_deg: 0, lon_deg: 0, alt_m: 0, min_elevation_deg: 5}); renderForm(); }; wrap.append(add); }
  return wrap;
}

// ---------------------------------------------------------------- map
let map, layer, marker;
const ECL_COL = ['#f5b301', '#e06c2f', '#3d5afe'];
const SAT_COL = ['#27c4f5', '#ff7ab6', '#9be564', '#c792ea', '#ffb86c', '#7fdbca', '#f78c6c', '#82aaff'];
function initMap() {
  map = L.map('map', {worldCopyJump: true, minZoom: 1, zoomSnap: 0.5}).setView([20, 0], 2);
  // keyless tile services; pick the base map with the layer control (top right)
  const osm = L.tileLayer('https://tile.openstreetmap.org/{z}/{x}/{y}.png', {maxZoom: 19, attribution: '&copy; OpenStreetMap contributors'});
  const sat = L.tileLayer('https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}', {maxZoom: 18,
    attribution: 'Imagery &copy; Esri, Maxar, Earthstar Geographics'});
  const topo = L.tileLayer('https://{s}.tile.opentopomap.org/{z}/{x}/{y}.png', {maxZoom: 17, attribution: '&copy; OpenStreetMap contributors, SRTM | &copy; OpenTopoMap'});
  osm.addTo(map);
  L.control.layers({'Street map': osm, 'Satellite': sat, 'Topographic': topo}, null, {position: 'topright'}).addTo(map);
  // graticule, so the map stays readable if the tile server cannot be reached
  for (let la = -60; la <= 60; la += 30) L.polyline([[la, -540], [la, 540]], {color: '#5b6f8f', opacity: 0.5, weight: la ? 0.6 : 1.2, interactive: false}).addTo(map);
  for (let lo = -540; lo <= 540; lo += 30) L.polyline([[-85, lo], [85, lo]], {color: '#5b6f8f', opacity: 0.5, weight: 0.6, interactive: false}).addTo(map);
  layer = L.layerGroup().addTo(map);
}
function segments(lat, lon, key) {   // split on antimeridian jumps, gaps and key changes
  const out = []; let cur = null;
  for (let i = 0; i < lat.length; i++) {
    if (lat[i] == null || lon[i] == null) { cur = null; continue; }
    const k = key ? key(i) : 0;
    if (!cur || cur.k !== k || Math.abs(lon[i] - lon[i - 1]) > 180) {
      const prev = (cur && cur.k !== k && Math.abs(lon[i] - lon[i - 1]) <= 180) ? [[lat[i - 1], lon[i - 1]]] : [];
      cur = {k, pts: prev}; out.push(cur);
    }
    cur.pts.push([lat[i], lon[i]]);
  }
  return out;
}
function drawMap() {
  layer.clearLayers(); if (!result) return;
  result.stations.forEach((s, i) => {
    segments(s.visibility_circle.map(p => p[0]), s.visibility_circle.map(p => p[1])).forEach(g =>
      L.polyline(g.pts, {color: '#19c37d', weight: 1.2, opacity: 0.8, dashArray: '4 4'}).addTo(layer));
    L.circleMarker([s.lat_deg, s.lon_deg], {radius: 5, color: '#19c37d', fillOpacity: 0.9}).addTo(layer)
      .bindTooltip(`${i + 1}: ${s.name}<br>visibility radius ${s.visibility_radius_km} km (min. elevation ${s.min_elevation_deg}°)`);
  });
  result.satellites.forEach((s, k) => {
    const c = s.columns;
    if (k !== sat) { segments(c.lat_deg, c.lon_deg).forEach(g => L.polyline(g.pts, {color: SAT_COL[k % 8], weight: 1, opacity: 0.55}).addTo(layer).bindTooltip(s.name)); return; }
    // swath quads
    for (let i = 1; i < c.t.length; i++) {
      const q = [[c.swl_lat[i - 1], c.swl_lon[i - 1]], [c.swl_lat[i], c.swl_lon[i]], [c.swr_lat[i], c.swr_lon[i]], [c.swr_lat[i - 1], c.swr_lon[i - 1]]];
      if (q.some(p => p[0] == null) || Math.max(...q.map(p => p[1])) - Math.min(...q.map(p => p[1])) > 180) continue;
      L.polygon(q, {stroke: false, fillColor: '#00c8ff', fillOpacity: 0.35}).addTo(layer);
    }
    segments(c.lat_deg, c.lon_deg, i => c.gs[i] ? 1 : 0).filter(g => g.k).forEach(g => L.polyline(g.pts, {color: '#19c37d', weight: 8, opacity: 0.45}).addTo(layer));
    segments(c.lat_deg, c.lon_deg).forEach(g => L.polyline(g.pts, {color: '#0d1420', weight: 5.5, opacity: 0.75, interactive: false}).addTo(layer));
    segments(c.lat_deg, c.lon_deg, i => c.eclipse[i]).forEach(g => L.polyline(g.pts, {color: ECL_COL[g.k], weight: 3}).addTo(layer));
  });
  marker = L.circleMarker([0, 0], {radius: 7, color: '#fff', weight: 2, fillColor: '#f5b301', fillOpacity: 1}).addTo(layer);
  const n = result.satellites[sat].columns.t.length; const sl = $('#tSlider'); sl.max = n - 1; if (+sl.value > n - 1) sl.value = 0;
  moveMarker();
}
function moveMarker() {
  if (!result) return; const c = result.satellites[sat].columns; const i = +$('#tSlider').value;
  if (c.lat_deg[i] == null) return;
  marker.setLatLng([c.lat_deg[i], c.lon_deg[i]]);
  const st = c.gs[i] ? `${c.gs[i]} ${result.stations[c.gs[i] - 1].name} ${fmt(c.gs_range_km[i], 0)} km, ${fmt(c.fspl_dB[i], 1)} dB` : 'none';
  const epoch = new Date(result.meta.epoch).getTime();
  const rows = [['UTC', new Date(epoch + c.t[i] * 1000).toISOString().slice(0, 19).replace('T', ' ')], ['t', fmt(c.t[i], 0) + ' s'],
    ['alt', fmt(c.alt_km[i], 2) + ' km'], ['lat/lon', fmt(c.lat_deg[i], 2) + ' / ' + fmt(c.lon_deg[i], 2)], ['light', ['sun', 'penumbra', 'umbra'][c.eclipse[i]]],
    ['station', st], ['power', fmt(c.p_solar_W[i], 1) + ' W'], ['ρ', fmt(c.rho[i]) + ' kg/m³'], ['drag', fmt(c.drag_mN[i]) + ' mN'],
    ['thrust', fmt(c.thrust_mN[i]) + ' mN'], ['GSD', fmt(c.gsd_x_m[i], 2) + ' m'], ['smear', fmt(c.smear_px[i], 2) + ' px'], ['cam dist', fmt(c.cam_range_km[i], 1) + ' km'],
    ['r/p/y', [c.roll_deg[i], c.pitch_deg[i], c.yaw_deg[i]].map(v => fmt(v, 2)).join(' / ') + '°']];
  $('#readout').innerHTML = rows.map(([a, b]) => `<span><b>${a}</b> ${b}</span>`).join('');
}

// ---------------------------------------------------------------- plots
function tScale(tmax) { return tmax > 3 * 86400 ? [86400, 'days'] : tmax > 3 * 3600 ? [3600, 'hours'] : tmax > 600 ? [60, 'minutes'] : [1, 's']; }
function renderGroups() {
  const g = $('#groups'); g.innerHTML = '';
  GROUPS.forEach((grp, i) => { const cb = el('input', {type: 'checkbox', checked: !!grp[3]}); cb.onchange = () => { grp[3] = cb.checked; drawPlots(); }; g.append(el('label', {}, cb, el('span', {}, ' ' + grp[0]))); });
}
function drawPlots() {
  const host = $('#plots'); host.innerHTML = ''; if (!result) return;
  const c = result.satellites[sat].columns; const [div, unit] = tScale(c.t[c.t.length - 1]);
  const all = $('#allSats').checked && result.satellites.length > 1;
  const shapes = []; let s0 = null;
  c.eclipse.forEach((e, i) => { if (e === 2 && s0 == null) s0 = c.t[i]; if ((e !== 2 || i === c.eclipse.length - 1) && s0 != null) { shapes.push({type: 'rect', xref: 'x', yref: 'paper', x0: s0 / div, x1: c.t[i] / div, y0: 0, y1: 1, fillcolor: 'rgba(61,90,254,.13)', line: {width: 0}}); s0 = null; } });
  const lay = (title, yu, log, xt) => ({title: {text: title, font: {size: 12, color: '#dfe7f3'}, x: 0.01}, margin: {l: 62, r: 12, t: 30, b: 34}, paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)',
    font: {color: '#8497b3', size: 11}, xaxis: {title: xt, gridcolor: '#263750', zeroline: false}, yaxis: {title: yu, gridcolor: '#263750', zeroline: false, type: log ? 'log' : 'linear', exponentformat: 'e'},
    legend: {orientation: 'h', y: 1.16, x: 1, xanchor: 'right'}, shapes: xt === 'time [' + unit + ']' && shapes.length < 400 ? shapes : [], hovermode: 'x unified'});
  const add = (title, traces, yu, log, xt) => { const d = el('div', {className: 'plot'}); host.append(d); Plotly.newPlot(d, traces, lay(title, yu, log, xt), {displaylogo: false, responsive: true}); };
  GROUPS.filter(g => g[3]).forEach(([title, keys, yu, , log]) => {
    const traces = all ? result.satellites.map((s, k) => ({x: s.columns.t.map(t => t / div), y: s.columns[keys[0]], name: s.name, mode: 'lines', line: {width: 1.4, color: SAT_COL[k % 8]}}))
      : keys.map(k => ({x: c.t.map(t => t / div), y: c[k], name: k.replace(/_/g, ' '), mode: 'lines', line: {width: 1.5}}));
    add(title + (all ? ' – ' + keys[0].replace(/_/g, ' ') : ''), traces, yu, log === 'log', 'time [' + unit + ']');
  });
  extraPlots.forEach(([x, y]) => add(y + ' vs ' + x, [{x: c[x], y: c[y], mode: 'lines', line: {width: 1.5}, name: y}], y, false, x));
}

// ---------------------------------------------------------------- summary
function drawSummary() {
  const host = $('#summary'); host.innerHTML = ''; if (!result) return;
  const s = result.satellites[sat], m = s.summary;
  const cards = [['Status', m.status], ['Altitude start → end', fmt(m.alt_start_km, 1) + ' → ' + fmt(m.alt_end_km, 1) + ' km'], ['Mean SMA change', fmt(m.mean_sma_change_km) + ' km'],
    ['Mean drag', fmt(m.mean_drag_mN) + ' mN'], ['Mean thrust', fmt(m.mean_thrust_mN) + ' mN'], ['Thruster duty', fmt(100 * m.thruster_duty, 1) + ' %'],
    ['Delta-v', fmt(m.delta_v_m_s) + ' m/s'], ['Propellant used', fmt(1000 * m.propellant_used_kg) + ' g'], ['Mean solar power', fmt(m.mean_power_W, 1) + ' W'],
    ['Time in umbra', fmt(100 * m.eclipse_fraction, 1) + ' %'], ['Station contact', fmt(100 * m.contact_fraction, 1) + ' %'], ['Max nadir error', fmt(m.max_nadir_error_deg) + '°'],
    ['Mean GSD', fmt(m.mean_gsd_m, 2) + ' m'], ['Max smear', fmt(m.max_smear_px, 2) + ' px']];
  host.append(el('div', {className: 'cards'}, ...cards.map(([a, b]) => el('div', {className: 'card'}, el('b', {}, String(b)), el('span', {}, a)))));
  if (result.warnings.length) { host.append(el('h3', {}, 'Warnings')); result.warnings.forEach(w => host.append(el('div', {className: 'warn'}, w))); }
  host.append(el('h3', {}, 'Ground stations'));
  const gt = el('table', {}, el('tr', {}, ...['#', 'Name', 'Lat', 'Lon', 'Visibility radius'].map(h => el('th', {}, h))));
  result.stations.forEach((g, i) => gt.append(el('tr', {}, ...[i + 1, g.name, g.lat_deg, g.lon_deg, g.visibility_radius_km + ' km'].map(v => el('td', {}, String(v))))));
  host.append(gt, el('h3', {}, `Events (${s.name}, at output samples)`));
  const epoch = new Date(result.meta.epoch).getTime();
  const et = el('table', {}, el('tr', {}, ...['t [s]', 'UTC', 'Event'].map(h => el('th', {}, h))));
  s.events.forEach(e => et.append(el('tr', {}, ...[fmt(e.t, 0), new Date(epoch + e.t * 1000).toISOString().slice(0, 19).replace('T', ' '), e.event].map(v => el('td', {}, String(v))))));
  host.append(et, el('h3', {}, 'Run'), el('div', {}, `Atmosphere: ${result.meta.atmosphere_model} · step ${result.meta.dt_s} s · frame: ${result.meta.frame} · server time ${result.meta.runtime_s} s · v${result.meta.version}`));
}

// ---------------------------------------------------------------- run / io
function redraw() { drawMap(); drawPlots(); drawSummary(); }
async function run() {
  const b = $('#btnRun'); b.disabled = true; b.classList.add('busy'); b.textContent = 'Running…'; status('Simulating…');
  try {
    const r = await fetch(API + '/api/simulate', {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(cfg)});
    const j = await r.json(); if (!r.ok) throw new Error(j.detail || r.statusText);
    result = j; sat = 0;
    const ss = $('#satSel'); ss.innerHTML = ''; j.satellites.forEach((s, i) => ss.append(el('option', {value: i}, s.name)));
    const cols = j.meta.columns; ['#cx', '#cy'].forEach((id, k) => { const s = $(id); s.innerHTML = ''; cols.forEach(c => s.append(el('option', {value: c, selected: c === (k ? 'rho' : 'alt_km')}, c))); });
    $('#btnCsv').disabled = false; redraw();
    const c = j.satellites[0].columns; const b0 = L.latLngBounds(c.lat_deg.map((la, i) => [la, c.lon_deg[i]])); if (c.t[c.t.length - 1] < 3000) map.fitBounds(b0.pad(0.3));
    status(`Done: ${j.satellites.length} satellite(s), ${c.t.length} samples, ${j.meta.runtime_s} s` + (j.warnings.length ? ` · ${j.warnings.length} warning(s), see Summary` : ''), j.warnings.length ? '' : 'ok');
  } catch (e) { status('Error: ' + e.message, 'err'); }
  b.disabled = false; b.classList.remove('busy'); b.textContent = 'Run simulation';
}
function download(name, text, type) { const a = el('a', {href: URL.createObjectURL(new Blob([text], {type})), download: name}); a.click(); URL.revokeObjectURL(a.href); }
function csv() { const s = result.satellites[sat], cols = result.meta.columns; const rows = [cols.join(',')]; for (let i = 0; i < s.columns.t.length; i++) rows.push(cols.map(c => s.columns[c][i] ?? '').join(',')); download(`missionsim_${s.name}.csv`, rows.join('\n'), 'text/csv'); }

async function init() {
  initMap(); renderGroups();
  try { const r = await fetch(API + '/api/defaults'); defaults = (await r.json()).config; }
  catch (e) { status('Cannot reach the simulation server (' + (API || 'same origin') + '). Check config.js / the Railway service.', 'err'); return; }
  cfg = clone(defaults);
  const ps = $('#preset'); Object.keys(PRESETS).forEach(k => ps.append(el('option', {}, k)));
  ps.onchange = () => { cfg = merge(clone(defaults), PRESETS[ps.value]); renderForm(); };
  renderForm();
  $('#btnRun').onclick = run; $('#btnCsv').onclick = csv;
  $('#btnExport').onclick = () => download('missionsim_config.json', JSON.stringify(cfg, null, 2), 'application/json');
  $('#btnImport').onclick = () => $('#fileIn').click();
  $('#fileIn').onchange = async e => { try { cfg = merge(clone(defaults), JSON.parse(await e.target.files[0].text())); renderForm(); status('Configuration loaded.'); } catch (x) { status('Could not read that file: ' + x.message, 'err'); } e.target.value = ''; };
  $('#satSel').onchange = e => { sat = +e.target.value; redraw(); };
  $('#tSlider').oninput = moveMarker; $('#allSats').onchange = drawPlots;
  $('#btnCustom').onclick = () => { extraPlots.push([$('#cx').value, $('#cy').value]); drawPlots(); };
  document.querySelectorAll('#tabs button').forEach(b => b.onclick = () => {
    document.querySelectorAll('#tabs button').forEach(x => x.classList.toggle('on', x === b));
    document.querySelectorAll('.tab').forEach(t => t.classList.toggle('on', t.id === 'tab-' + b.dataset.tab));
    if (b.dataset.tab === 'map') map.invalidateSize(); else window.dispatchEvent(new Event('resize'));
  });
}
init();
})();
