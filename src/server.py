"""Local server for Numerical_Methods_Library.  Only the Python standard library is needed.

    python src/server.py            then open http://127.0.0.1:8765
"""
import argparse, json, mimetypes, threading, webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import api

WEB = Path(__file__).resolve().parent / 'web'
LOCK = threading.Lock()
mimetypes.add_type('text/javascript', '.js'); mimetypes.add_type('text/javascript', '.mjs'); mimetypes.add_type('application/wasm', '.wasm')

def legacy_menu():
    import nml; return {'version': nml.VERSION, 'methods': nml.menu()}
def legacy(name, q):
    """JSON interface of the guided forms (method, params) kept from the 0.x versions"""
    try:
        if name == 'equation':
            lines = [s for s in q['expression'].splitlines() if s.strip()] if q.get('multiple') else [q['expression']]
            return 200, {'mathml': ''.join(api.expr.mathml(s) for s in lines)}
        import nml; out = nml.calculate(q['method'], q['params']); st, dg = q.get('format', 'standard'), q.get('digits', 6)
        show = lambda x: ('Yes' if x else 'No') if isinstance(x, bool) else 'Not applicable' if x is None else nml.fmt(x, st, dg) if isinstance(x, (int, float)) else str(x)
        return 200, {'result': out, 'display': {'summary': {k: show(v) for k, v in out['summary'].items()}, 'rows': [[show(v) for v in r] for r in out['rows']]}}
    except Exception as e: return 400, {'error': str(e) or type(e).__name__}

class Handler(BaseHTTPRequestHandler):
    def send(self, status, kind, data):
        self.send_response(status); self.send_header('Content-Type', kind); self.send_header('Content-Length', str(len(data)))
        self.send_header('X-Content-Type-Options', 'nosniff'); self.send_header('Cache-Control', 'no-store'); self.end_headers()
        if self.command != 'HEAD': self.wfile.write(data)
    def do_GET(self):
        p = self.path.split('?', 1)[0]
        if p == '/api/ping' and not getattr(self.server, 'static', False): return self.send(200, 'text/plain', b'nml')
        if p == '/api/menu': return self.send(200, 'application/json', json.dumps(legacy_menu(), allow_nan=False).encode())
        f = (WEB / (p.lstrip('/') or 'index.html')).resolve()
        if not f.is_relative_to(WEB) or not f.is_file(): return self.send(404, 'text/plain', b'Not found')
        self.send(200, mimetypes.guess_type(f.name)[0] or 'application/octet-stream', f.read_bytes())
    do_HEAD = do_GET
    def do_POST(self):
        n = int(self.headers.get('Content-Length') or 0); name = self.path.rsplit('/', 1)[-1]
        if self.path in ('/api/calculate', '/api/equation') and 0 < n <= 20_000_000 and self.headers.get('Content-Type', '').startswith('application/json'):
            status, out = legacy(name, json.loads(self.rfile.read(n))); return self.send(status, 'application/json', json.dumps(out, allow_nan=False).encode())
        if name not in api.ROUTES or not 0 < n <= 20_000_000 or self.headers.get('Content-Type', '').split(';')[0] != 'application/json': return self.send(400, 'application/json', b'{"error":"Bad request"}')
        body = self.rfile.read(n).decode('utf-8')
        with LOCK: out = api.handle(name, body)          # translated routines keep SAVE variables, so calls are serialised
        self.send(200, 'application/json', out.encode('utf-8'))
    def log_message(self, *a): pass

def main():
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument('--host', default='127.0.0.1'); q.add_argument('--port', type=int, default=8765); q.add_argument('--no-browser', action='store_true')
    q.add_argument('--static', action='store_true', help='serve the files only; Python then runs inside the browser'); a = q.parse_args()
    s = ThreadingHTTPServer((a.host, a.port), Handler); s.static = a.static; u = 'http://%s:%d' % (a.host, a.port)
    print('Numerical_Methods_Library %s at %s (Ctrl+C stops it)' % (api.VERSION, u))
    if a.host != '127.0.0.1': print('Reachable from the network without a password: use a trusted private network only.')
    if not a.no_browser: threading.Timer(0.6, webbrowser.open, [u]).start()
    try: s.serve_forever()
    except KeyboardInterrupt: pass
if __name__ == '__main__': main()
