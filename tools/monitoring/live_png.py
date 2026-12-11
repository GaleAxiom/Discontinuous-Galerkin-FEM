#!/opt/homebrew/opt/python@3.13/bin/python3.13
"""Write <run>/live/status.png for every running DG-FEM flat-plate run (auto-discovered).

Loop: every 20 s, find running solvers (same discovery as dash_server.py), and for each run whose
live/history.csv has advanced by >= EVERY steps (or 120 s) since the last render, redraw one PNG:
  residuals per equation, CFL, wall cf(x) on log-x with earlier steps faded + TMR SST-Vm,
  cf(0.97)/C_D vs step, negative-k count/min k, and AUTOMATIC RED FLAGS (cf <= 0, element-to-element
  cf oscillation, frozen residual / CFL collapse, divergence).
Also usable once:  live_png.py [--zoom X0 X1] <run_dir> [<run_dir> ...]
"""
import csv, json, os, sys, time, math
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dash_server import scan, parse_yaml  # noqa: E402

EVERY = 10
REF = '/Users/florentdistree/Documents/Uni/dgfem-wt-D-channel/output/verification/sst_channel/flat_plate/reference.json'
EQ = [('r_rho', 'ρ'), ('r_rho_u', 'ρu'), ('r_rho_v', 'ρv'), ('r_rho_E', 'ρE'), ('r_rho_nu_tilde', 'ρν̃'),
      ('r_rho_k', 'ρk'), ('r_rho_log_omega', 'ρ ln ω')]


def rows(path):
    with open(path) as f:
        out = []
        for r in csv.DictReader(f):
            d = {}
            for k, v in r.items():
                try:
                    d[k] = float(v)
                except (TypeError, ValueError):
                    d[k] = math.nan
            out.append(d)
        return out


def flags(hist, wall_last):
    fl = []
    xs = [r['x'] for r in wall_last]
    cf = [r['cf'] for r in wall_last]
    neg = [x for x, c in zip(xs, cf) if c <= 0]
    if neg:
        fl.append(f'cf <= 0 at {len(neg)} wall pts (x = {neg[0]:.2e}{" …" if len(neg) > 1 else ""})')
    osc = [xs[i] for i in range(1, len(cf) - 1) if (cf[i] - cf[i - 1]) * (cf[i + 1] - cf[i]) < 0]
    if osc:
        fl.append(f'cf zig-zag (local extrema) at {len(osc)} pts, first x = {osc[0]:.2e}')
    if len(hist) >= 20:
        m = [h['max_relative'] for h in hist[-20:]]
        c = [h['cfl'] for h in hist[-20:]]
        if max(m) / max(min(m), 1e-300) < 1.2 and m[-1] > 1e-9:
            fl.append(f'FROZEN residual: max_rel ~{m[-1]:.2e} unchanged over last 20 steps')
        peak = max(h['cfl'] for h in hist)
        if c[-1] < 1e-3 * peak:
            fl.append(f'CFL COLLAPSE: {c[-1]:.1e} vs peak {peak:.1e}')
        best = min(h['max_relative'] for h in hist)
        if hist[-1]['max_relative'] > 1e3 * best:
            fl.append(f'DIVERGING: max_rel {hist[-1]["max_relative"]:.1e} vs best {best:.1e}')
    return fl


def render(run_dir, label='', zoom=None):
    live = os.path.join(run_dir, 'live')
    hist = rows(os.path.join(live, 'history.csv'))
    if not hist:
        return None
    wall = rows(os.path.join(live, 'wall.csv')) if os.path.exists(os.path.join(live, 'wall.csv')) else []
    snaps = {}
    for r in wall:
        snaps.setdefault(int(r['global_step']), []).append(r)
    steps = sorted(snaps)
    try:
        R = json.load(open(REF))['tmr_sst']
        # TMR cf starts at x = 0 (singular point; log axes would draw it as a flat segment): drop x <= 0.
        keep = [i for i, x in enumerate(R['cf_x']) if x > 0]
        R['cf_x'] = [R['cf_x'][i] for i in keep]; R['cf_vals'] = [R['cf_vals'][i] for i in keep]
    except Exception:
        R = None
    s = [h['global_step'] for h in hist]
    last = hist[-1]
    wl = sorted(snaps[steps[-1]], key=lambda r: r['x']) if steps else []
    fl = flags(hist, wl)

    fig, ax = plt.subplots(3, 3, figsize=(19, 15), dpi=85)
    # residuals
    a = ax[0, 0]
    for k, n in EQ:
        if k in last and not math.isnan(last[k]):
            a.semilogy(s, [max(h[k], 1e-30) for h in hist], lw=1, label=n)
    a.semilogy(s, [h['max_relative'] for h in hist], 'k--', lw=2, label='max relative (stop)')
    a.axhline(1e-10, color='green', lw=0.8, ls=':')
    a.set_title('residuals'); a.set_xlabel('PTC step'); a.legend(fontsize=8, ncol=2); a.grid(alpha=.3)
    # CFL
    a = ax[0, 1]
    a.semilogy(s, [h['cfl'] for h in hist], 'b.-', ms=3)
    rej = [h['global_step'] for h in hist if h.get('rejections', 0) and h['rejections'] > 0]
    for g in rej:
        a.axvline(g, color='red', alpha=.25, lw=1)
    a.set_title('CFL (red lines: steps with rejections)'); a.set_xlabel('PTC step'); a.grid(alpha=.3)
    # cf(0.97), C_D
    a = ax[0, 2]
    if 'cf_x0.97' in last:
        a.plot(s, [abs(h['cf_x0.97']) for h in hist], label='cf(0.97)')
        a.plot(s, [h['c_d'] for h in hist], label='C_D')
        if R:
            a.axhline(R['cf'], color='C0', ls=':', label=f'TMR cf {R["cf"]:.4e}')
            a.axhline(R['c_d'], color='C1', ls=':', label=f'TMR C_D {R["c_d"]:.4e}')
        a.set_ylim(0, 0.006)
    a.set_title(f'cf(0.97)={abs(last.get("cf_x0.97", math.nan)):.4e}  C_D={last.get("c_d", math.nan):.4e}')
    a.set_xlabel('PTC step'); a.legend(fontsize=8); a.grid(alpha=.3)
    # wall cf: (1) full, autoscaled to ALL data; (2) |cf| log-log, negative points in blue;
    # (3) auto-zoom on the first anomaly (or user zoom); (4) DG - TMR in % of local TMR cf.
    X = [r['x'] for r in wl]; C = [r['cf'] for r in wl]
    def faded(a):
        for k, st in enumerate(steps[-6:-1]):
            w = sorted(snaps[st], key=lambda r: r['x'])
            a.plot([r['x'] for r in w], [r['cf'] for r in w], color='gray', alpha=0.15 + 0.1 * k, lw=1)
    a = ax[1, 0]; faded(a)
    a.plot(X, C, 'r.-', ms=4, lw=1.2, label=f'DG step {steps[-1] if steps else "-"}')
    if R: a.plot(R['cf_x'], R['cf_vals'], 'k-', lw=1.5, label='TMR SST-Vm')
    a.axhline(0, color='k', lw=0.6); a.set_xscale('log'); a.autoscale(axis='y')
    a.set_title('wall cf, ALL points, autoscaled (faded: earlier steps)'); a.legend(fontsize=8); a.grid(alpha=.3, which='both'); a.set_xlabel('x')
    a = ax[1, 1]
    a.loglog([x for x, c in zip(X, C) if c > 0], [c for c in C if c > 0], 'r.-', ms=4, lw=1, label='DG cf > 0')
    neg = [(x, -c) for x, c in zip(X, C) if c <= 0]
    if neg: a.loglog([n[0] for n in neg], [max(n[1], 1e-8) for n in neg], 'bs', ms=8, label='DG cf <= 0 (|cf| shown)')
    if R: a.loglog([x for x, c in zip(R['cf_x'], R['cf_vals']) if x > 0 and c > 0], [c for x, c in zip(R['cf_x'], R['cf_vals']) if x > 0 and c > 0], 'k-', lw=1.5, label='TMR SST-Vm')
    a.set_title('|cf| log-log (whole range, every wall point)'); a.legend(fontsize=8); a.grid(alpha=.3, which='both'); a.set_xlabel('x')
    a = ax[1, 2]
    if zoom:
        z0, z1 = zoom
    else:
        bad = [X[i] for i in range(len(C)) if C[i] <= 0 or (0 < i < len(C) - 1 and (C[i] - C[i-1]) * (C[i+1] - C[i]) < 0)]
        z0, z1 = (bad[0] / 5, bad[0] * 20) if bad else (X[0] if X else 1e-6, (X[0] if X else 1e-6) * 100)
    faded(a)
    a.plot(X, C, 'r.-', ms=6, lw=1.2)
    if R: a.plot(R['cf_x'], R['cf_vals'], 'k-', lw=1.5)
    a.axhline(0, color='k', lw=0.6); a.set_xscale('log'); a.set_xlim(z0, z1)
    ys = [c for x, c in zip(X, C) if z0 <= x <= z1]
    if ys:
        lo, hi = min(ys + [0]), max(ys); pad = 0.08 * (hi - lo + 1e-12); a.set_ylim(lo - pad, hi + pad)
    a.set_title(f'ZOOM x in [{z0:.1e}, {z1:.1e}] ({"user" if zoom else "auto: first anomaly"})'); a.grid(alpha=.3, which='both'); a.set_xlabel('x')
    a = ax[2, 0]
    if R and X:
        import bisect
        rx, rv = R['cf_x'], R['cf_vals']
        def ip(x):
            i = bisect.bisect_left(rx, x)
            if i <= 0 or i >= len(rx): return math.nan
            t = (x - rx[i-1]) / (rx[i] - rx[i-1]); return rv[i-1] + t * (rv[i] - rv[i-1])
        d = [(x, 100 * (c - ip(x)) / ip(x)) for x, c in zip(X, C) if ip(x) == ip(x) and ip(x) > 0]
        a.semilogx([q[0] for q in d], [q[1] for q in d], 'r.-', ms=4)
        a.axhline(0, color='k', lw=0.8); a.axhspan(-1, 1, color='green', alpha=0.08)
        far = [q[1] for q in d if q[0] > 0.05]
        if far: a.set_ylim(min(far + [-5]) - 2, max(far + [5]) + 2)
    a.set_title('(DG − TMR) / TMR cf, %  (y-range set by x > 0.05; band ±1 %)'); a.grid(alpha=.3, which='both'); a.set_xlabel('x')
    a = ax[2, 1]
    if wl and 'y_plus_1' in wl[0]:
        a.semilogx(X, [r['y_plus_1'] for r in wl], 'g.-', ms=4); a.axhline(1, color='k', lw=0.6, ls=':')
    a.set_title('first-cell y+ at the wall'); a.grid(alpha=.3, which='both'); a.set_xlabel('x')
    # negative k
    a = ax[2, 2]
    if 'negative_k_points' in last:
        a.plot(s, [h['negative_k_points'] for h in hist], 'm-', label='# points with k < 0')
        a2 = a.twinx()
        a2.semilogy(s, [max(-h['min_k'], 1e-30) for h in hist], 'c--', label='−min k')
        a2.set_ylabel('−min k')
    a.set_title('negative k'); a.set_xlabel('PTC step'); a.grid(alpha=.3); a.legend(fontsize=8, loc='upper left')

    head = (f'{label or os.path.basename(run_dir)}   step {int(last["global_step"])}   max_rel {last["max_relative"]:.2e}'
            f'   CFL {last["cfl"]:.2e}   updated {time.strftime("%H:%M:%S")}')
    fig.suptitle(head + ('\nFLAGS: ' + ' | '.join(fl) if fl else '\nno automatic flags'),
                 color='red' if fl else 'green', fontsize=12, x=0.01, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out = os.path.join(live, 'status.png' if not zoom else f'zoom_{zoom[0]:.0e}_{zoom[1]:.0e}.png')
    fig.savefig(out + '.tmp.png'); plt.close(fig)
    os.replace(out + '.tmp.png', out)
    return out


def main():
    if len(sys.argv) > 1:
        a = sys.argv[1:]; zoom = None
        if a[0] == '--zoom':  # live_png.py --zoom X0 X1 <run_dir> ...  -> live/zoom_X0_X1.png
            zoom = (float(a[1]), float(a[2])); a = a[3:]
        for d in a:
            print(render(os.path.abspath(d), zoom=zoom))
        return
    seen = {}
    while True:
        try:
            for pid, start, exe, y in scan():
                d, label = parse_yaml(y)
                if not d or not os.path.exists(os.path.join(d, 'live', 'history.csv')):
                    continue
                try:
                    n = sum(1 for _ in open(os.path.join(d, 'live', 'history.csv'))) - 1
                except Exception:
                    continue
                last_n, last_t = seen.get(d, (-10**9, 0))
                if n - last_n >= EVERY or (n != last_n and time.time() - last_t > 120):
                    try:
                        render(d, label or os.path.splitext(os.path.basename(y))[0])
                        seen[d] = (n, time.time())
                    except Exception as e:
                        print('render failed', d, e, flush=True)
        except Exception as e:
            print('scan failed', e, flush=True)
        time.sleep(20)


if __name__ == '__main__':
    main()
