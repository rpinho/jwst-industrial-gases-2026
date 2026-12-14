"""Parse archive .tbl spectra + planet parameters into work/spectra.pkl and data/spectra/PROVENANCE.csv."""
import csv, glob, hashlib, os, pickle, sys, urllib.parse, urllib.request
import numpy as np

H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SP = os.path.join(H, 'data', 'spectra')


def parse_tbl(path):
    meta, cols, rows = {}, None, []
    with open(path) as f:
        lines = f.read().splitlines()
    pipes = [l for l in lines if l.startswith('|')]
    for l in lines:
        if l.startswith('\\') and '=' in l:
            k, v = l[1:].split('=', 1)
            meta[k.strip()] = v.strip()
    hdr = pipes[0]
    # column boundaries from the header's pipe positions
    pos = [i for i, c in enumerate(hdr) if c == '|']
    cols = [hdr[pos[i] + 1:pos[i + 1]].strip() for i in range(len(pos) - 1)]
    for l in lines:
        if l.startswith('\\') or l.startswith('|') or not l.strip():
            continue
        vals = [l[pos[i]:pos[i + 1] + 1].strip() for i in range(len(pos) - 1)]
        rows.append(dict(zip(cols, vals)))
    return meta, rows


def fnum(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else np.nan
    except Exception:
        return np.nan


def to_arrays(meta, rows):
    ecl = 'ESPECLIPDEP' in rows[0]
    wl, bw, d, e, tb = [], [], [], [], []
    for r in rows:
        w = fnum(r['CENTRALWAVELNG']); b = fnum(r['BANDWIDTH'])
        if ecl:
            v = fnum(r['ESPECLIPDEP']); e1 = fnum(r['ESPECLIPDEPERR1']); e2 = fnum(r['ESPECLIPDEPERR2'])
            lim = r.get('ESPECLIPDEPLIM', '0'); t = fnum(r.get('ESPBRITEMP', 'nan'))
        else:
            v = fnum(r['PL_TRANDEP']); e1 = fnum(r['PL_TRANDEPERR1']); e2 = fnum(r['PL_TRANDEPERR2'])
            lim = r.get('PL_TRANDEPLIM', '0'); t = np.nan
            if not np.isfinite(v):
                k = fnum(r['PL_RATROR']); k1 = fnum(r['PL_RATRORERR1']); k2 = fnum(r['PL_RATRORERR2'])
                lim = r.get('PL_RATRORLIM', '0')
                if np.isfinite(k):
                    v = 100 * k * k; e1 = 100 * 2 * k * abs(k1); e2 = 100 * 2 * k * abs(k2)
        try:
            limf = int(float(lim)) if lim not in ('', 'null') else 0
        except Exception:
            limf = 0
        err = np.nanmean([abs(e1), abs(e2)])
        # PL_RATRORLIM==2 in some files marks a derived value, not a limit; accept 0 and 2 for ratror only
        ok_lim = limf == 0 or (not ecl and limf == 2 and np.isfinite(fnum(r.get('PL_TRANDEP'))))
        if np.isfinite(w) and np.isfinite(v) and np.isfinite(err) and err > 0 and ok_lim:
            wl.append(w); bw.append(b if np.isfinite(b) and b > 0 else np.nan); d.append(v / 100); e.append(err / 100); tb.append(t)
    wl, bw, d, e, tb = map(np.array, (wl, bw, d, e, tb))
    o = np.argsort(wl)
    wl, bw, d, e, tb = wl[o], bw[o], d[o], e[o], tb[o]
    # fill missing bandwidths with local spacing
    if len(wl) > 1 and np.any(~np.isfinite(bw)):
        sp = np.gradient(wl)
        bw = np.where(np.isfinite(bw), bw, sp)
    return dict(wl=wl, bw=bw, d=d, e=e, tb=tb, kind='eclipse' if ecl else 'transmission')


def segments(wl):
    if len(wl) < 2:
        return np.zeros(len(wl), int)
    dw = np.diff(wl)
    med = np.median(dw[dw > 0]) if np.any(dw > 0) else 1.0
    cut = np.r_[0, np.cumsum(dw > 5 * med)]
    return cut


def planet_params(names):
    q = ("select pl_name,pl_rade,pl_bmasse,pl_eqt,pl_orbsmax,pl_ratror,st_rad,st_teff,st_mass "
         "from pscomppars where pl_name in (%s)" % ','.join("'%s'" % n.replace("'", "''") for n in names))
    url = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode({'query': q, 'format': 'csv'})
    out = os.path.join(SP, 'pscomppars.csv')
    if not os.path.exists(out):
        urllib.request.urlretrieve(url, out)
    return {r['pl_name']: r for r in csv.DictReader(open(out))}


def main():
    meta = list(csv.DictReader(open(os.path.join(SP, 'archive_jwst_spectra.csv'))))
    meta = [m for m in meta if m['spec_type'] in ('Transmission', 'Eclipse')]
    pp = planet_params(sorted(set(m['pl_name'] for m in meta)))
    specs, prov = [], []
    for i, m in enumerate(meta):
        f = os.path.join(SP, 'tbl', m['spec_path'].replace('/', '_'))
        raw = open(f, 'rb').read()
        hd, rows = parse_tbl(f)
        a = to_arrays(hd, rows) if rows else dict(wl=np.array([]), kind='?')
        a['seg'] = segments(a['wl'])
        sid = 'S%03d' % i
        a.update(sid=sid, pl_name=m['pl_name'], instrument=m['instrument'], authors=m['authors'],
                 bibcode=m['bibcode'], note=m['note'], spec_path=m['spec_path'], params=pp.get(m['pl_name'], {}))
        specs.append(a)
        prov.append(dict(sid=sid, pl_name=m['pl_name'], spec_type=m['spec_type'], instrument=m['instrument'],
                         authors=m['authors'], bibcode=m['bibcode'], note=m['note'], n_points_archive=m['num_datapoints'],
                         n_points_used=len(a['wl']), wl_min=m['minwavelng'], wl_max=m['maxwavelng'],
                         n_segments=int(a['seg'].max() + 1) if len(a['wl']) else 0,
                         archive_spec_path=m['spec_path'], sha256=hashlib.sha256(raw).hexdigest()[:16]))
    os.makedirs(os.path.join(H, 'work'), exist_ok=True)
    pickle.dump(specs, open(os.path.join(H, 'work', 'spectra.pkl'), 'wb'))
    with open(os.path.join(SP, 'PROVENANCE.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(prov[0].keys())); w.writeheader(); w.writerows(prov)
    bad = [p for p in prov if p['n_points_used'] < 3]
    print(len(specs), 'spectra;', len(bad), 'with <3 usable points:', [(p['sid'], p['pl_name'], p['n_points_used']) for p in bad][:20])
    missing = sorted(set(m['pl_name'] for m in meta) - set(pp))
    print('planets missing in pscomppars:', missing)


if __name__ == '__main__':
    main()
