"""Extract the three public IL6R instrument rows from the original GWAS files."""
import concurrent.futures
import gzip
import io
import re
import time
from pathlib import Path

import requests

ROOT = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
STUDIES = {
    "CAD": ("GCST003116", "cad.add.160614.website.txt"),
    "HF": ("GCST009541", "ShahS_31919418_HeartFailure.gz"),
    "Stroke_trans": ("GCST005838", "MEGASTROKE.1.AS.TRANS.out"),
    "Stroke_eur": ("GCST006906", "MEGASTROKE.1.AS.EUR.out"),
    "Infection": ("GCST90038709", "GCST90038709_buildGRCh37.tsv"),
}
TARGETS = {b"rs11265611", b"rs3766924", b"rs72700223"}
MATCH = re.compile(rb"(?<![A-Za-z0-9])(?:rs11265611|rs3766924|rs72700223)(?![A-Za-z0-9])")
OUT = Path("data/processed")


def catalog_url(code, filename):
    start = ((int(code[4:]) - 1) // 1000) * 1000 + 1
    return f"{ROOT}GCST{start:06d}-GCST{start+999:06d}/{code}/{filename}"


class RangeReader(io.RawIOBase):
    """Stream large public files in resumable chunks, checking returned byte ranges."""
    def __init__(self, url):
        self.url = url
        self.offset = 0
        self.size = None
        self.buffer = b""
        self.session = requests.Session()

    def readable(self):
        return True

    def readinto(self, dest):
        if not self.buffer:
            if self.offset == self.size:
                return 0
            end = self.offset + 4 * 1024**2 - 1
            if self.size is not None:
                end = min(self.size - 1, end)
            for attempt in range(5):
                try:
                    r = self.session.get(self.url, headers={"Range": f"bytes={self.offset}-{end}",
                                         "Accept-Encoding": "identity"}, params={"range_start": self.offset},
                                         timeout=(20, 90))
                    r.raise_for_status()
                    hdr = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", r.headers.get("Content-Range", ""))
                    if not hdr or int(hdr[1]) != self.offset or len(r.content) != int(hdr[2])-self.offset+1:
                        raise ValueError("Unexpected byte range: " + str(r.headers.get("Content-Range")))
                    self.size = int(hdr[3])
                    self.buffer = r.content
                    self.offset += len(self.buffer)
                    break
                except (ValueError, requests.RequestException):
                    if attempt == 4:
                        raise
                    time.sleep(attempt + 1)
        n = min(len(dest), len(self.buffer))
        dest[:n], self.buffer = self.buffer[:n], self.buffer[n:]
        return n


def extract(item):
    name, (code, filename) = item
    url = catalog_url(code, filename)
    reader = RangeReader(url)
    with io.BufferedReader(reader) as stream:
        data = gzip.GzipFile(fileobj=stream) if filename.endswith(".gz") else stream
        header = data.readline().rstrip(b"\r\n")
        rows = {}
        for line in data:
            m = MATCH.search(line)
            if m:
                if m[0] in rows:
                    raise ValueError(f"Duplicate variant in {code}: {m[0]}")
                rows[m[0]] = line.rstrip(b"\r\n")
                if set(rows) == TARGETS:
                    break
        if set(rows) != TARGETS:
            raise ValueError(f"{name} missing {TARGETS-set(rows)}; header={header!r}")
    file = OUT / f"{code}_audit_instruments.tsv"
    file.write_bytes(b"\n".join(b"\t".join(line.split()) for line in [header, *[rows[x] for x in sorted(rows)]])+b"\n")
    print(name, code, header.decode(), file, flush=True)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(5) as pool:
        futures = [pool.submit(extract, x) for x in STUDIES.items()]
        for f in concurrent.futures.as_completed(futures):
            f.result()
