"""Shared utilities: config, cached HTTP, FDR, logging, provenance."""
import hashlib, json, logging, os, random, time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import requests
import yaml

ROOT = Path(__file__).resolve().parent

def load_yaml(path):
    with open(ROOT / path) as f:
        return yaml.safe_load(f)

def now_iso():
    return datetime.now(timezone.utc).isoformat()

def set_seed(seed=42):
    random.seed(seed); np.random.seed(seed)
    try:
        import torch; torch.manual_seed(seed)
    except Exception:
        pass

_cache_dir = None
def cache_dir():
    global _cache_dir
    if _cache_dir is None:
        cfg = load_yaml("config/config.yaml")
        _cache_dir = ROOT / cfg["paths"]["raw_dir"] / "cache"
        _cache_dir.mkdir(parents=True, exist_ok=True)
    return _cache_dir

def fetch(url, params=None, timeout=60, retries=3, use_cache=True, cache_key=None, binary=False):
    """Cached GET with retry. Returns text (or bytes). Raises after retries."""
    key = cache_key or hashlib.sha256((url + json.dumps(params or {}, sort_keys=True, default=str)).encode()).hexdigest()[:24]
    ext = "bin" if binary else "txt"
    cpath = cache_dir() / f"{key}.{ext}"
    if use_cache and cpath.exists() and cpath.stat().st_size > 0:
        return cpath.read_bytes() if binary else cpath.read_text(encoding="utf-8", errors="replace")
    headers = {"User-Agent": "SALT-GRN/1.0 research pipeline"}
    last = None
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, timeout=timeout, headers=headers)
            r.raise_for_status()
            if binary:
                cpath.write_bytes(r.content); return r.content
            text = r.text
            cpath.write_text(text, encoding="utf-8"); return text
        except Exception as e:  # noqa
            last = e; time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"fetch failed after {retries} retries: {url} :: {last}")

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p); order = np.argsort(p); ranked = p[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n); out[order] = np.clip(q, 0, 1)
    out[np.isnan(p)] = np.nan
    return out

def setup_logger(name):
    logging.basicConfig(level=logging.INFO, format="%(asctime)s | %(name)s | %(levelname)s | %(message)s")
    return logging.getLogger(name)

def write_json(obj, path):
    p = ROOT / path; p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w") as f: json.dump(obj, f, indent=2, default=str)
    return str(p)

class Progress:
    """Dependency-free progress bar with debug text (stderr, flushed)."""
    def __init__(self, total, desc=""):
        self.total = max(int(total), 1); self.desc = desc; self.n = 0
        self._t0 = time.time()
        print(f"\n[{desc}] 0/{self.total}", end="", flush=True)

    def update(self, step=1, msg=""):
        self.n = min(self.n + step, self.total)
        pct = 100.0 * self.n / self.total
        bar = "#" * int(pct / 4) + "-" * (25 - int(pct / 4))
        elapsed = time.time() - self._t0
        eta = elapsed * (self.total - self.n) / max(self.n, 1)
        txt = f"\r[{self.desc}] |{bar}| {self.n}/{self.total} {pct:5.1f}% elapsed {elapsed:6.1f}s eta {eta:5.1f}s"
        if msg: txt += f"  {msg}"
        print(txt, end="", flush=True)
        return self

    def close(self, msg="done"):
        self.update(self.total - self.n)
        print(f"  [{self.desc}] {msg}", flush=True)

def pbar(iterable, total, desc):
    p = Progress(total, desc)
    for i, item in enumerate(iterable):
        yield item
        p.update(1, msg=str(item)[:60] if isinstance(item, (str, int)) else "")
    p.close()

def phase(title, detail=""):
    print(f"\n{'=' * 72}\n>>> {title}" + (f"  |  {detail}" if detail else "") + f"\n{'=' * 72}", flush=True)
    return time.time()

def phase_done(t0, msg):
    print(f"<<< done in {time.time() - t0:.1f}s | {msg}", flush=True)

def provenance(source, accession, retrieved=None):
    return {"source_database": source, "source_accession": accession,
            "retrieval_timestamp": retrieved or now_iso()}
