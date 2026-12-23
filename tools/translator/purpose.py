import re
def short(u):
    t = open(u.file, errors='replace').read()
    m = re.search(r'^C\*\*\*PURPOSE\s+(.*?)^C\*\*\*', t, re.M | re.S)
    return re.sub(r'\s*\nC\s*', ' ', m.group(1)).strip() if m else ('Driver ' + u.name if u.kind == 'P' else u.name)
