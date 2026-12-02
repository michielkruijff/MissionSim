// Base URL of the simulation API.
// ''  -> same origin (/api/...): works locally (uvicorn serves the frontend) and on Netlify,
//        where netlify.toml proxies /api/* to the Railway service.
// Or set the Railway URL directly, e.g. 'https://missionsim-production.up.railway.app'
window.MISSIONSIM_API = '';
