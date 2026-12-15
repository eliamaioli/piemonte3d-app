"""Download with retries, shared by the hourly scripts (ARPA Piemonte, AWS, EUMETSAT). arome.py keeps its own (streams the files)."""
import time, urllib.request

UA = {'User-Agent': 'piemonte3d-meteo'}   # ARPA stalls requests without a User-Agent


def get(u, tries=4, timeout=60):
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(u, headers=UA), timeout=timeout) as r:
                return r.read()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(5 * (k + 1))
