#!/usr/bin/env python3
"""W5-b: download all BacDive strain records through the public API v2 (no account needed).

Runs on a Shaheen login node (compute nodes have no internet). Resumable: each block of
10,000 BacDive ids is written to one gzipped JSONL file (one strain record per line) and
skipped on restart once its .done marker exists. Polite: one request of <=100 ids at a time,
1 s pause. No names or e-mail addresses are sent; plain user agent.

Usage: python3 w5_fetch_bacdive.py OUTDIR [MAX_ID]
"""
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.request
import urllib.error

API = "https://api.bacdive.dsmz.de/v2/fetch/"
BLOCK = 10000
BATCH = 100
UA = "Mozilla/5.0 (research data download)"


def fetch(ids, tries=6):
    url = API + ";".join(str(i) for i in ids)
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=120) as r:
                body = r.read()
            d = json.loads(body)
            res = d.get("results") or {}
            if isinstance(res, list):  # empty batch comes back as []
                res = {}
            return res
        except (urllib.error.URLError, json.JSONDecodeError, TimeoutError, ConnectionError) as e:
            wait = 10 * (k + 1)
            sys.stderr.write(f"retry {k+1} for ids {ids[0]}-{ids[-1]}: {e}; sleep {wait}s\n")
            time.sleep(wait)
    raise RuntimeError(f"failed ids {ids[0]}-{ids[-1]}")


def main():
    out = sys.argv[1]
    max_id = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    os.makedirs(out, exist_ok=True)
    log = open(os.path.join(out, "fetch_log.tsv"), "a")
    empty_blocks = 0
    for b0 in range(1, max_id + 1, BLOCK):
        b1 = b0 + BLOCK - 1
        fn = os.path.join(out, f"bacdive_{b0:06d}_{b1:06d}.jsonl.gz")
        done = fn + ".done"
        if os.path.exists(done):
            n = int(open(done).read().split()[0])
            empty_blocks = empty_blocks + 1 if n == 0 else 0
            continue
        n = 0
        tmp = fn + ".part"
        with gzip.open(tmp, "wt") as fo:
            for s in range(b0, b1 + 1, BATCH):
                ids = list(range(s, min(s + BATCH, b1 + 1)))
                res = fetch(ids)
                for k in sorted(res, key=lambda x: int(x)):
                    fo.write(json.dumps({"bacdive_id": int(k), "record": res[k]}, ensure_ascii=False) + "\n")
                    n += 1
                time.sleep(1.0)
        os.replace(tmp, fn)
        h = hashlib.sha256(open(fn, "rb").read()).hexdigest()
        with open(done, "w") as f:
            f.write(f"{n} {h}\n")
        log.write(f"{time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\t{b0}\t{b1}\t{n}\t{h}\n")
        log.flush()
        # no early stop: BacDive ids have a gap (about 26,000-99,999) and resume near 100,000 (probed 2026-12-12)
    with open(os.path.join(out, "FETCH_COMPLETE"), "w") as f:
        f.write(time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()) + "\n")


if __name__ == "__main__":
    main()
