#!/usr/bin/env python
"""Download STARsolo _Gene.zip count matrices for OSD-402/403/404 from OSDR."""
import json, os, sys, time, urllib.request, ssl
BASE="https://osdr.nasa.gov"
ctx=ssl.create_default_context(); ctx.check_hostname=False; ctx.verify_mode=ssl.CERT_NONE
def fetch_json(url):
    req=urllib.request.Request(url, headers={"User-Agent":"curl/8"})
    return json.load(urllib.request.urlopen(req, timeout=60, context=ctx))
def dl(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest)>1e6:
        return os.path.getsize(dest)
    req=urllib.request.Request(url, headers={"User-Agent":"curl/8"})
    with urllib.request.urlopen(req, timeout=600, context=ctx) as r, open(dest+".part","wb") as f:
        while True:
            chunk=r.read(1<<20)
            if not chunk: break
            f.write(chunk)
    os.rename(dest+".part", dest)
    return os.path.getsize(dest)
for osd in ["402","403","404"]:
    outdir=f"/home/raony/bioinfo/osd_crosstissue/{osd}"
    meta=fetch_json(f"{BASE}/osdr/data/osd/files/{osd}")
    files=meta["studies"][f"OSD-{osd}"]["study_files"]
    gz=[f for f in files if f["file_name"].endswith("_Gene.zip")]
    print(f"[OSD-{osd}] {len(gz)} Gene.zip files", flush=True)
    for i,f in enumerate(gz,1):
        dest=os.path.join(outdir, f["file_name"])
        t0=time.time()
        try:
            sz=dl(BASE+f["remote_url"], dest)
            print(f"  [{osd} {i}/{len(gz)}] {f['file_name']} {sz/1e6:.0f}MB {time.time()-t0:.0f}s", flush=True)
        except Exception as e:
            print(f"  [{osd} {i}/{len(gz)}] FAIL {f['file_name']}: {e}", flush=True)
    open(f"{outdir}/DOWNLOAD.DONE","w").write("ok")
    print(f"[OSD-{osd}] download done", flush=True)
print("ALL DOWNLOADS DONE", flush=True)
