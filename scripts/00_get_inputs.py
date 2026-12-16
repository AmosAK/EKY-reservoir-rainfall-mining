"""Download the station-level satellite water-quality series used as input.

Source: Akwemoh et al. (under review), archived on Zenodo
(https://doi.org/10.5281/zenodo.24413005, release v1.2.1 of
github.com/AmosAK/EKY-reservoir-satellite-transfer). Files are checked
against the SHA-256 checksums below. If you have no internet access, copy the
three files from the Zenodo archive into data/paper1/ yourself.
"""
import hashlib
import os
import urllib.request

BASE = "https://raw.githubusercontent.com/AmosAK/EKY-reservoir-satellite-transfer/v1.2.1/data/"
FILES = {
    "eky_timeseries_sentinel2.csv": "380d47847fcf9f509bb9255cb616a6eee362f0d68a38caf12b0ccf63e75cb065",
    "eky_timeseries_landsat89.csv": "96306e5927463c15698e5173412e6c02500b6cf5065f9744bac51d1af0153783",
    "eky_stations.csv": "3b2a860c1c54f3a695d062fb7545da55d13c0116f8afc20d68095fefb5fc370a",
}
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "paper1")
os.makedirs(OUT, exist_ok=True)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


for f, h in FILES.items():
    p = os.path.join(OUT, f)
    if not (os.path.exists(p) and sha(p) == h):
        print("downloading", f)
        urllib.request.urlretrieve(BASE + f, p)
    assert sha(p) == h, f"checksum mismatch for {f}"
    print("ok", f)
