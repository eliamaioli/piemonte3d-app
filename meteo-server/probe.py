import json, urllib.request, subprocess, collections, re, sys
def get(u): return urllib.request.urlopen(urllib.request.Request(u, headers={'User-Agent':'piemonte3d-probe'}), timeout=120).read()
for ds in ['paquets-arome-resolution-0-01deg', 'paquets-arome-resolution-0-025deg']:
    j = json.loads(get('https://www.data.gouv.fr/api/1/datasets/%s/' % ds))
    res = j['resources']; print('\n==', ds, len(res), 'resources')
    pk = collections.Counter(); ex = {}
    for r in res:
        m = re.match(r'arome__\w+?__(\w+?)__(\w+)__(.+)\.grib2', r['title'])
        if m: pk[m.group(1)] += 1; ex.setdefault(m.group(1), []).append((m.group(2), m.group(3), r['url']))
        else: print('other', r['title'], r['url'])
    for k, n in pk.items():
        e = ex[k]; print(k, n, 'hours', e[0][0], '..', e[-1][0], 'run', e[0][1], 'url', e[0][2])
    for k in pk:
        e = ex[k]; pick = e[min(3, len(e) - 1)]
        fn = '/tmp/%s_%s.grib2' % (ds[-6:], k)
        try:
            open(fn, 'wb').write(get(pick[2]))
            out = subprocess.run(['grib_ls', '-p', 'shortName,name,typeOfLevel,level,stepRange', fn], capture_output=True, text=True).stdout
            lines = sorted(set(l.strip() for l in out.splitlines()[2:] if l.strip() and 'messages' not in l))
            print('\n--', ds, k, pick[0], 'size', len(open(fn,'rb').read()) // 1e6, 'MB, fields', len(lines))
            print('\n'.join(lines[:120]))
        except Exception as x: print('ERR', k, x)
