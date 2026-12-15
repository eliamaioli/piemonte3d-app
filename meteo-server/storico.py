"""Archive of the reconstructions (branch "storico"): one folder per day with the snow on the ground and the wet snow.

storico/neve/AAAA-MM-GG/meta.json   snow formula of the day (b, z0, A, S, local factor grid, stations) as in neve/meta.json,
  with the radar passes ("radar", as neve/radar.json); rewritten at most every 6 hours
storico/neve/s-<date>.png, w-<date>.png  satellite cover and radar wet snow, stored only when they change: the day's
  meta.json says which file it uses ("s_png", "w_png"). The last run of the day wins.
Also moves the archive that was kept in the "meteo" branch (first version, 14 dic 2026) into the archive branch.
usage: storico.py OUT ARCH"""
import os, sys, json, shutil, hashlib, datetime

OUT, ARCH = sys.argv[1], sys.argv[2]


def md5(f):
    return hashlib.md5(open(f, 'rb').read()).hexdigest()


def keep(src, kind, dn):
    """copy src as <kind>-<date>.png unless the newest stored one is identical; return its name"""
    old = sorted(f for f in os.listdir(dn) if f.startswith(kind + '-') and f.endswith('.png'))
    if old and md5(os.path.join(dn, old[-1])) == md5(src):
        return old[-1]
    name = f'{kind}-{datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d}.png'
    shutil.copyfile(src, os.path.join(dn, name))
    return name


def main():
    old = os.path.join(OUT, 'storico')
    if os.path.isdir(old):
        for root, _, files in os.walk(old):
            for f in files:
                rel = os.path.relpath(os.path.join(root, f), old)
                if f.endswith('.json.gz') and os.sep not in rel:
                    rel = os.path.join('stazioni', rel)
                dst = os.path.join(ARCH, rel)
                if not os.path.exists(dst):
                    os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.move(os.path.join(root, f), dst)
        shutil.rmtree(old)
    src = os.path.join(OUT, 'neve')
    if not os.path.exists(os.path.join(src, 'meta.json')):
        return
    dn = os.path.join(ARCH, 'neve'); os.makedirs(dn, exist_ok=True)
    m = json.load(open(os.path.join(src, 'meta.json')))
    m['s_png'] = keep(os.path.join(src, 's.png'), 's', dn)
    day = os.path.join(dn, f'{datetime.datetime.now(datetime.timezone.utc):%Y-%m-%d}'); os.makedirs(day, exist_ok=True)
    if os.path.exists(os.path.join(src, 'radar.json')) and os.path.exists(os.path.join(src, 'w.png')):
        m['w_png'] = keep(os.path.join(src, 'w.png'), 'w', dn)
        m['radar'] = json.load(open(os.path.join(src, 'radar.json')))
    if os.path.exists(os.path.join(src, 'hn.json')) and os.path.exists(os.path.join(src, 'hn.png')):   # fresh snow (nevefresca.py)
        m['hn_png'] = keep(os.path.join(src, 'hn.png'), 'hn', dn)
        m['hn'] = json.load(open(os.path.join(src, 'hn.json')))
    if os.path.exists(os.path.join(src, 'tn.png')):                  # type of the fallen snow (nevefresca.py, 15 Dec 2026)
        m['tn_png'] = keep(os.path.join(src, 'tn.png'), 'tn', dn)
    if os.path.exists(os.path.join(src, 'tv.json')) and os.path.exists(os.path.join(src, 'tv.png')):   # wind-blown snow (trasporto.py)
        m['tv_png'] = keep(os.path.join(src, 'tv.png'), 'tv', dn)
        m['tv'] = json.load(open(os.path.join(src, 'tv.json')))
    if os.path.exists(os.path.join(src, 'ns.json')) and os.path.exists(os.path.join(src, 'ns.png')):   # snow for skiing (sci.py)
        m['ns_png'] = keep(os.path.join(src, 'ns.png'), 'ns', dn)
        m['ns'] = json.load(open(os.path.join(src, 'ns.json')))
    if os.path.exists(os.path.join(src, 'rg.json')) and os.path.exists(os.path.join(src, 'rg.png')):   # melt-freeze (rigelo.py)
        m['rg_png'] = keep(os.path.join(src, 'rg.png'), 'rg', dn)
        m['rg'] = json.load(open(os.path.join(src, 'rg.json')))
    if os.path.exists(os.path.join(src, 'sd.json')) and os.path.exists(os.path.join(src, 'sd.png')):   # weak layers (rigelo.py)
        m['sd_png'] = keep(os.path.join(src, 'sd.png'), 'sd', dn)
        m['sd'] = json.load(open(os.path.join(src, 'sd.json')))
    try:   # the day's snapshot is rewritten at most every 6 hours (keeps the archive history small); the last one stays
        made = json.load(open(os.path.join(day, 'meta.json')))['made']
        if (datetime.datetime.fromisoformat(m['made'].replace('Z', '+00:00')) - datetime.datetime.fromisoformat(made.replace('Z', '+00:00'))).total_seconds() < 6 * 3600:
            return
    except Exception:
        pass
    json.dump(m, open(os.path.join(day, 'meta.json'), 'w'), ensure_ascii=False, separators=(',', ':'))


if __name__ == '__main__':
    main()
