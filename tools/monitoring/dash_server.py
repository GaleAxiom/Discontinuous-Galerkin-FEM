#!/usr/bin/env python3
"""Dashboard HTTP server with automatic run discovery.

Serves --directory like `python -m http.server`, plus one dynamic endpoint:
  GET /flat_plate/running.json
which scans the process table for DG-FEM flat-plate solvers (sst_flat_plate, sa_flat_plate, ...),
reads `output: dir:` from each one's YAML, links that dir into flat_plate/auto/<name> (when it is
outside the dashboard tree), and records it in flat_plate/auto/registry.json so finished runs stay
listed. Returns {"running": [...], "recent": [...]} with {value, label, started, running}.

Optional in a run YAML:  `# dashboard: <plain-English label>`  (used as the dropdown label).
"""
import argparse, http.server, json, os, re, subprocess, time
from functools import partial

SOLVERS = re.compile(r'(sst_flat_plate|sa_flat_plate|sst_wall_flow|sa_wall_flow)[^/\s]*$')


def proc_cwd(pid):
    try:
        out = subprocess.run(['lsof', '-a', '-p', str(pid), '-d', 'cwd', '-Fn'], capture_output=True, text=True, timeout=5).stdout
        for line in out.splitlines():
            if line.startswith('n'):
                return line[1:]
    except Exception:
        pass
    return None


def scan():
    out = subprocess.run(['ps', '-axo', 'pid=,lstart=,command='], capture_output=True, text=True, timeout=10).stdout
    runs = []
    for line in out.splitlines():
        m = re.match(r'\s*(\d+)\s+(\w{3}\s+\w{3}\s+\d+\s+[\d:]+\s+\d{4})\s+(.*)', line)
        if not m:
            continue
        pid, start, cmd = int(m.group(1)), m.group(2), m.group(3)
        parts = cmd.split()
        if not parts or not SOLVERS.search(parts[0]):
            continue
        yamls = [p for p in parts[1:] if p.endswith(('.yaml', '.yml'))]
        if not yamls:
            continue
        y = yamls[0]
        if not os.path.isabs(y):
            cwd = proc_cwd(pid)
            if not cwd:
                continue
            y = os.path.join(cwd, y)
        runs.append((pid, start, os.path.basename(parts[0]), y))
    return runs


def parse_yaml(path):
    try:
        text = open(path).read()
    except Exception:
        return None, None
    label = None
    lm = re.search(r'^\s*#\s*dashboard:\s*(.+)$', text, re.M)
    if lm:
        label = lm.group(1).strip()
    om = re.search(r'^(\s*)output:\s*$', text, re.M)
    if not om:
        return None, label
    dm = re.search(r'^\s+dir:\s*(\S+)', text[om.end():], re.M)
    return (dm.group(1) if dm else None), label


class Handler(http.server.SimpleHTTPRequestHandler):
    def do_GET(self):
        if self.path.split('?')[0] == '/flat_plate/running.json':
            return self.running()
        return super().do_GET()

    def log_message(self, *a):
        pass

    def running(self):
        fp = os.path.join(self.directory, 'flat_plate')
        auto = os.path.join(fp, 'auto')
        os.makedirs(auto, exist_ok=True)
        regf = os.path.join(auto, 'registry.json')
        try:
            reg = json.load(open(regf))
        except Exception:
            reg = {}
        live = set()
        fp_real = os.path.realpath(fp)
        for pid, start, exe, y in scan():
            d, label = parse_yaml(y)
            if not d:
                continue
            d = os.path.realpath(d)
            if d.startswith(fp_real + os.sep):
                value = os.path.relpath(d, fp_real)
            else:
                stem = os.path.basename(os.path.dirname(d)) + '_' + os.path.basename(d)
                link = os.path.join(auto, re.sub(r'[^A-Za-z0-9_.-]', '_', stem))
                if not os.path.islink(link) or os.readlink(link) != d:
                    if os.path.islink(link):
                        os.unlink(link)
                    os.symlink(d, link)
                value = 'auto/' + os.path.basename(link)
            live.add(value)
            name = os.path.splitext(os.path.basename(y))[0]
            reg[value] = {'value': value, 'label': label or f'{name} ({exe})', 'yaml': y, 'started': start,
                          'seen': time.time()}
        json.dump(reg, open(regf + '.tmp', 'w'), indent=1)
        os.replace(regf + '.tmp', regf)
        items = sorted(reg.values(), key=lambda r: -r['seen'])
        for r in items:
            r['running'] = r['value'] in live
        body = json.dumps({'running': [r for r in items if r['running']],
                           'recent': [r for r in items if not r['running']][:40]}).encode()
        self.send_response(200)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Cache-Control', 'no-store')
        self.send_header('Content-Length', str(len(body)))
        self.end_headers()
        self.wfile.write(body)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('port', type=int, nargs='?', default=8765)
    ap.add_argument('--bind', default='127.0.0.1')
    ap.add_argument('--directory', required=True)
    a = ap.parse_args()
    http.server.ThreadingHTTPServer((a.bind, a.port), partial(Handler, directory=a.directory)).serve_forever()
