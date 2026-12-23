// Runs the Python engine inside the browser of the phone.
import { loadPyodide } from './pyodide/pyodide.mjs';
let py, call, numpy = false;
const ready = (async () => {
  py = await loadPyodide({ indexURL: new URL('./pyodide/', import.meta.url).href, packageBaseUrl: 'https://cdn.jsdelivr.net/pyodide/v314.0.8/full/' });
  postMessage({ stage: 'Loading the numerical library…' });
  const r = await fetch(new URL('./app.zip', import.meta.url)); if (!r.ok) throw Error('app.zip was not found');
  py.unpackArchive(await r.arrayBuffer(), 'zip', { extractDir: '/app' });
  py.runPython("import sys; sys.path.insert(0, '/app'); sys.setrecursionlimit(3000); import api"); call = py.runPython('api.handle');
  postMessage({ stage: '' });
})().catch(e => postMessage({ fatal: String(e.message || e) }));
onmessage = async ({ data }) => {
  await ready; if (!call) return;
  try {
    if (data.name === 'guided_run' && !numpy) { await py.loadPackage('numpy'); numpy = true; }
    postMessage({ id: data.id, text: call(data.name, data.payload) });
  } catch (e) { postMessage({ id: data.id, text: JSON.stringify({ error: data.name === 'guided_run' && !numpy ? 'The guided forms need one connection to download NumPy. The complete form works without it.' : String(e.message || e).trim().split('\n').pop() }) }); }
};
