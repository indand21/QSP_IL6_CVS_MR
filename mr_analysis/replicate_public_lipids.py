"""Extract GLGC 2021 European lipid results at the three IL6R sites, using their public TBI indices."""
import concurrent.futures
import csv
import gzip
import io
import struct
import zlib
from pathlib import Path
import requests

BASE = "https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/"
with open("output/il6r_instruments.csv",newline="") as f:
    TARGETS = {r["SNP"]:(int(r["position"]),{r["effect_allele"],r["other_allele"]}) for r in csv.DictReader(f)}


def first_chromosome_offsets(data):
    # TBI v1: names follow eight 32-bit fields. Only chromosome 1 is required.
    assert data[:4] == b"TBI\x01"
    names_size = struct.unpack_from("<i",data,32)[0]
    assert data[36:36+names_size].split(b"\0")[0] in (b"1",b"chr1")
    pos = 36 + names_size
    bins = struct.unpack_from("<i",data,pos)[0]
    pos += 4
    for _ in range(bins):
        chunks = struct.unpack_from("<i",data,pos+4)[0]
        pos += 8 + chunks*16
    count = struct.unpack_from("<i",data,pos)[0]
    return struct.unpack_from(f"<{count}Q",data,pos+4)


def blocks(url,start,end):
    response=requests.get(url,headers={"Range":f"bytes={start}-{end}","Accept-Encoding":"identity"},
                          params={"region_offset":start},timeout=60)
    response.raise_for_status()
    assert response.status_code==206 and response.headers["Content-Range"].startswith(f"bytes {start}-")
    blob=response.content
    result=[]
    while len(blob)>=18:
        size=struct.unpack_from("<H",blob,16)[0]+1
        if size>len(blob):
            break
        result.append(zlib.decompress(blob[:size],31))
        blob=blob[size:]
    return b"".join(result)


def extract(trait):
    prefix = "logTG" if trait == "TG" else trait
    url=BASE+f"{prefix}_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz"
    index=requests.get(url+".tbi",timeout=60)
    index.raise_for_status()
    offsets=first_chromosome_offsets(gzip.decompress(index.content))
    positions=[v[0] for v in TARGETS.values()]
    first=(min(positions)-1)>>14
    last=(max(positions)-1)>>14
    start=offsets[first]>>16
    end=(offsets[last+2]>>16)+65535
    header=blocks(url,0,65535).splitlines()[0].decode().split()
    body=blocks(url,start,end)
    found={}
    for line in body.splitlines():
        cols=line.decode().split()
        if len(cols)!=len(header) or cols[0] not in TARGETS:
            continue
        r=dict(zip(header,cols))
        pos,alleles=TARGETS[r["rsID"]]
        if int(r["POS_b37"])==pos and r["CHROM"]=="1" and {r["REF"],r["ALT"]}==alleles:
            assert r["rsID"] not in found
            found[r["rsID"]]=r
    assert set(found)==set(TARGETS),(trait, list(found))
    with open(Path("data/processed")/f"GLGC2021_EUR_{trait}_instruments.tsv","w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=header,delimiter="\t")
        writer.writeheader()
        writer.writerows(found[k] for k in sorted(found))
    print(trait,len(found),"allele- and position-matched rows",flush=True)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        list(ex.map(extract,["LDL","HDL","TG"]))
