"""Pack the Python sources that the browser version loads into src/web/app.zip."""
import json, re, zipfile
from pathlib import Path
SRC = Path(__file__).resolve().parent.parent / 'src'
def main():
    ex = json.loads((SRC / 'nmlib/data/examples.json').read_text()); names = {v[1:].lower() for e in ex.values() for v in e.values() if isinstance(v, str) and v.startswith('@')}
    need = set(); todo = [n for n in names if (SRC / f'nmlib/checks/{n}.py').exists()]
    while todo:
        n = todo.pop()
        if n in need: continue
        need.add(n); todo += re.findall(r'^from \.(\w+) import', (SRC / f'nmlib/checks/{n}.py').read_text(), re.M)
    files = [p for p in SRC.glob('*.py') if p.name != 'server.py'] + [*SRC.glob('*.json'), *SRC.glob('nmlib/*.py'), *SRC.glob('nmlib/data/*.json'), *SRC.glob('nmlib/routines/*.py'), *SRC.glob('nmlib/gsl/**/*.py'), *SRC.glob('nmlib/boost/**/*.py'), *SRC.glob('mpmath/**/*.py'), SRC / 'mpmath/LICENSE', *[p for p in (SRC / 'nmlib/boost/LICENSE_1_0.txt', SRC / "nmlib/gsl/COPYING", SRC / "nmlib/gsl/AUTHORS") if p.exists()], SRC / 'nmlib/checks/__init__.py'] + [SRC / f'nmlib/checks/{n}.py' for n in need]
    out = SRC / 'web/app.zip'
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for p in sorted(files): z.writestr(zipfile.ZipInfo(p.relative_to(SRC).as_posix(), (2026, 1, 1, 0, 0, 0)), p.read_bytes(), zipfile.ZIP_DEFLATED)
    print(len(files), 'files,', out.stat().st_size, 'bytes')
if __name__ == '__main__': main()
