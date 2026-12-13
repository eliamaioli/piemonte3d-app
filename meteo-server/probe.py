import json, urllib.request, subprocess, time, re
def req(u, rng=None):
    h={'User-Agent':'piemonte3d-probe'}
    if rng: h['Range']=rng
    return urllib.request.urlopen(urllib.request.Request(u, headers=h), timeout=300)
j = json.loads(req('https://www.data.gouv.fr/api/1/datasets/paquets-arome-resolution-0-025deg/').read())
urls = {}
for r in j['resources']:
    m = re.match(r'arome__0025__(\w+?)__(\w+)__(.+)\.grib2', r['title'])
    if m: urls.setdefault(m.group(1), []).append((m.group(2), r['url']))
for k in urls: print(k, [h for h, _ in urls[k]])
u = urls['IP1'][0][1]
r = req(u, 'bytes=0-99'); print('range status', r.status, r.headers.get('Content-Range'), r.headers.get('Accept-Ranges'))
for k in ['IP1', 'IP2', 'HP2', 'HP1']:
    t = time.time(); fn = '/tmp/%s.grib2' % k
    with req(urls[k][0][1]) as r, open(fn, 'wb') as f:
        while True:
            b = r.read(1 << 22)
            if not b: break
            f.write(b)
    sz = len(open(fn, 'rb').read()) / 1e6
    out = subprocess.run(['grib_ls', '-p', 'shortName,typeOfLevel,level,stepRange', fn], capture_output=True, text=True).stdout
    d = {}
    for l in out.splitlines():
        p = l.split()
        if len(p) == 4 and p[3][0].isdigit(): d.setdefault(p[0] + '/' + p[1], set()).add(int(p[2])); d.setdefault('steps', set()).add(p[3])
    print('\n##', k, '%.0f MB in %.0f s' % (sz, time.time() - t))
    for a, s in d.items(): print('  ', a, sorted(s, key=str))
    subprocess.run(['grib_ls', '-g', '-p', 'Ni,Nj,latitudeOfFirstGridPointInDegrees,longitudeOfFirstGridPointInDegrees,iDirectionIncrementInDegrees', '-w', 'count=1', fn])
