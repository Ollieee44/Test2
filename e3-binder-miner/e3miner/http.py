"""Small HTTP layer: one shared session, per-host politeness delays, retries with
backoff on 429/5xx, and an on-disk response cache so re-runs are cheap."""

from __future__ import annotations

import hashlib
import json
import logging
import os
import threading
import time
from pathlib import Path
from urllib.parse import urlparse

import requests

log = logging.getLogger("e3miner.http")

USER_AGENT = "e3miner/0.1 (research literature miner; +https://github.com/)"

# Minimum seconds between requests to the same host.
HOST_DELAY = {
    "eutils.ncbi.nlm.nih.gov": 0.4,       # 3 req/s without an API key
    "patents.google.com": 2.0,            # be gentle: undocumented endpoint
    "news.google.com": 1.5,
    "www.bing.com": 1.5,
    "www.prnewswire.com": 2.0,
    "api.semanticscholar.org": 1.2,
    "api.openalex.org": 0.6,
    "www.ebi.ac.uk": 0.2,
    "www.surechembl.org": 0.8,            # structure search / Solr: throttles under rapid fire
    "zenodo.org": 1.0,
    "api.figshare.com": 0.5,
    "bindingdb.org": 1.0,
}
DEFAULT_DELAY = 0.3
# Hosts that answer transient throttling with something other than 429
RETRY_EXTRA: dict[str, tuple] = {}


class Http:
    def __init__(self, cache_dir: str | os.PathLike | None = None, cache_ttl: float = 7 * 86400,
                 timeout: float = 90, retries: int = 4):
        self.s = requests.Session()
        self.s.headers["User-Agent"] = USER_AGENT
        self.timeout = timeout
        self.retries = retries
        self.cache_ttl = cache_ttl
        self.cache_dir = Path(cache_dir) if cache_dir else None
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)
        self._last: dict[str, float] = {}
        self._locks: dict[str, threading.Lock] = {}
        self._glock = threading.Lock()

    # ------------------------------------------------------------------ cache
    def _key(self, method, url, params, body):
        raw = json.dumps([method, url, params, body], sort_keys=True, default=str)
        return hashlib.sha1(raw.encode()).hexdigest()

    def _cache_get(self, key):
        if not self.cache_dir:
            return None
        p = self.cache_dir / key[:2] / key
        if p.exists() and time.time() - p.stat().st_mtime < self.cache_ttl:
            return p.read_text(encoding="utf-8")
        return None

    def _cache_put(self, key, text):
        if not self.cache_dir:
            return
        p = self.cache_dir / key[:2] / key
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")

    def _cache_drop(self, key):
        if self.cache_dir:
            (self.cache_dir / key[:2] / key).unlink(missing_ok=True)

    # --------------------------------------------------------------- throttle
    def _throttle(self, host):
        with self._glock:
            lock = self._locks.setdefault(host, threading.Lock())
        with lock:
            delay = HOST_DELAY.get(host, DEFAULT_DELAY)
            wait = self._last.get(host, 0) + delay - time.time()
            if wait > 0:
                time.sleep(wait)
            self._last[host] = time.time()

    # ---------------------------------------------------------------- request
    def text(self, url, params=None, method="GET", json_body=None, headers=None,
             use_cache=True) -> str:
        key = self._key(method, url, params, json_body)
        if use_cache:
            hit = self._cache_get(key)
            if hit is not None:
                return hit
        host = urlparse(url).netloc
        last_exc = None
        for attempt in range(self.retries + 1):
            self._throttle(host)
            try:
                r = self.s.request(method, url, params=params, json=json_body,
                                   headers=headers, timeout=self.timeout)
            except requests.RequestException as e:
                last_exc = e
                log.debug("%s %s failed: %s", method, url, e)
                time.sleep(2 ** attempt)
                continue
            retry_codes = (429, 500, 502, 503, 504) + RETRY_EXTRA.get(host, ())
            if r.status_code in retry_codes:
                ra = r.headers.get("Retry-After")
                wait = float(ra) if ra and ra.isdigit() else 2 ** (attempt + 1)
                log.debug("%s -> %s, retrying in %ss", r.url, r.status_code, wait)
                time.sleep(min(wait, 60))
                last_exc = requests.HTTPError(f"{r.status_code} for {r.url}")
                continue
            r.raise_for_status()
            txt = r.text
            if not txt.strip() and r.status_code == 200 and attempt < self.retries:
                # some APIs (BindingDB) intermittently answer 200 with no body
                last_exc = RuntimeError(f"empty response from {r.url}")
                time.sleep(2 ** attempt)
                continue
            if use_cache:
                self._cache_put(key, txt)
            return txt
        raise last_exc or RuntimeError(f"request failed: {url}")

    def json(self, url, params=None, method="GET", json_body=None, headers=None,
             use_cache=True):
        txt = self.text(url, params, method, json_body, headers, use_cache)
        try:
            return json.loads(txt)
        except json.JSONDecodeError:
            # a truncated / HTML error page got through: drop it and retry once
            self._cache_drop(self._key(method, url, params, json_body))
            return json.loads(self.text(url, params, method, json_body, headers, use_cache=False))
