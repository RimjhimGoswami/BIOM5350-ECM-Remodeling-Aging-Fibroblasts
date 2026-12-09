import urllib.request
import gzip
import shutil
import os
import re

os.makedirs("data", exist_ok=True)
base_ftp = "https://" + "ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/"
headers = {"User-Agent": "Mozilla/5.0"}

def fetch_and_unzip(url, dest_gz):
    print("Downloading:", os.path.basename(dest_gz))
    req = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(req) as resp, open(dest_gz, "wb") as out:
        shutil.copyfileobj(resp, out)
    dest_out = dest_gz[:-3]
    with gzip.open(dest_gz, "rb") as f_in, open(dest_out, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)
    os.remove(dest_gz)
    print(" -> Saved:", dest_out, f"({os.path.getsize(dest_out)/1e6:.2f} MB)")

# 1. Download Series Matrix (sample metadata)
fetch_and_unzip(base_ftp + "matrix/GSE63577_series_matrix.txt.gz", "data/GSE63577_series_matrix.txt.gz")

# 2. List supplementary files on NCBI FTP and download all .gz count tables
html = urllib.request.urlopen(urllib.request.Request(base_ftp + "suppl/", headers=headers)).read().decode("utf-8")
supp_files = sorted(set(re.findall(r'href="(GSE63577[^"]+\.gz)"', html)))
print("Found supplementary files:", supp_files)

for fname in supp_files:
    fetch_and_unzip(base_ftp + "suppl/" + fname, "data/" + fname)
