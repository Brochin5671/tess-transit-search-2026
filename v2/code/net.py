"""Network access for v2.

Every request goes through `fetch`:
- a requests Session with urllib3 Retry: 4 tries, backoff factor 2, on HTTP 429, 500, 502, 503,
  504 and on connection errors
- timeouts on every call: 10 s to connect, 60 s to read
- a hard wall limit on each call (SIGALRM), since some calls do not pass a timeout down
- a limit on calls at once for each service, shared by all worker processes (lock files)
- mirrors, tried in order
- a local cache: each reply is saved before it is parsed, and read first next time

When every try and mirror fails, `fetch` raises `Unavailable`. A test turns that into the result
UNAVAILABLE and the run goes on.
"""
import fcntl
import hashlib
import json
import os
import signal
import time
from contextlib import contextmanager

import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # the repository's main folder
CACHE = os.environ.get("V2_CACHE_DIR") or os.path.join(ROOT, "data", "cache")
SLOTS_DIR = os.environ.get("V2_SLOTS_DIR") or os.path.join(ROOT, "data", ".net_slots")

UNAVAILABLE = "UNAVAILABLE"
NO_DATA = "NO DATA"

TIMEOUT = (10, 60)  # connect, read (seconds)
WALL = 300  # hard limit on one call, seconds, retries included
SLOTS = {"mast": 4, "gaia": 1, "vizier": 2, "simbad": 2, "trilegal": 1}  # calls at once, per service
DEFAULT_SLOTS = 2

# Mirrors, tried in order
MIRRORS = {
    "simbad": ["https://simbad.cds.unistra.fr", "https://simbad.idia.ac.za",
               "https://simbad.cfa.harvard.edu"],
    "vizier": ["https://vizier.idia.ac.za", "https://vizier.cfa.harvard.edu",
               "https://vizier.cds.unistra.fr"],
}

_session = None
_down = {}  # base URL -> time until which it is skipped, in this process
WAIT = {}  # service -> seconds spent on network calls in this process, cache hits not counted
DOWN_S = 900  # a mirror that failed is skipped for 15 minutes


class Unavailable(Exception):
    """Every try and every mirror failed."""


class NotFound(Exception):
    """The server answered that the file does not exist (HTTP 404). Not a network failure."""


class WallTimeout(Exception):
    """A network call ran over its wall limit. `fetch` treats it as a failed try."""


class StarTimeout(Exception):
    """A star ran over its wall limit. Network code does not catch it."""


class CapReached(Exception):
    """A total wait cap over every mirror and retry ran out. Network
    code does not catch it, so it ends the whole call."""


RETRYABLE, FINAL = "retryable", "final"  # cause classes of an UNAVAILABLE


def session():
    global _session
    if _session is None:
        retry = Retry(total=4, connect=4, read=4, status=4, other=0, backoff_factor=2,
                      status_forcelist=(429, 500, 502, 503, 504), allowed_methods=None,
                      raise_on_status=False, respect_retry_after_header=True)
        s = requests.Session()
        s.mount("https://", HTTPAdapter(max_retries=retry))
        s.mount("http://", HTTPAdapter(max_retries=retry))
        s.headers["User-Agent"] = "tess-transit-search-v2 (python-requests)"
        _session = s
    return _session


@contextmanager
def slot(service):
    """Hold one of the service's lock files, so all workers together keep at most SLOTS[service]
    calls open. A lock is released when its process ends, too."""
    n = SLOTS.get(service, DEFAULT_SLOTS)
    d = os.path.join(SLOTS_DIR, service)
    os.makedirs(d, exist_ok=True)
    while True:
        for i in range(n):
            fh = open(os.path.join(d, f"slot{i}"), "w")
            try:
                fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                fh.close()
                continue
            try:
                yield
            finally:
                fcntl.flock(fh, fcntl.LOCK_UN)
                fh.close()
            return
        time.sleep(0.5)


_deadlines = []  # stack of (deadline, exception class), outermost first


def _arm():
    if _deadlines:
        left = min(d for d, _ in _deadlines) - time.time()
        signal.alarm(max(1, int(np.ceil(left))))
    else:
        signal.alarm(0)


def _alarm(signum, frame):
    now = time.time()
    for d, exc in _deadlines:  # the outermost expired limit wins
        if d <= now + 0.5:
            raise exc("wall limit reached")
    _arm()


@contextmanager
def wall_limit(seconds=WALL, exc=WallTimeout):
    """Hard wall-clock limit by SIGALRM, in the main thread of each worker process. Limits nest:
    an inner one never cancels an outer one, and each raises its own exception class."""
    if not _deadlines:
        signal.signal(signal.SIGALRM, _alarm)
    _deadlines.append((time.time() + seconds, exc))
    _arm()
    try:
        yield
    finally:
        _deadlines.pop()
        _arm()


def cache_key(method, url, params=None, data=None):
    blob = json.dumps([method, url, params, data], sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


def cache_paths(service, key):
    d = os.path.join(CACHE, service)
    return os.path.join(d, key + ".bin"), os.path.join(d, key + ".json")


def _store(service, key, url, content, status):
    body, meta = cache_paths(service, key)
    os.makedirs(os.path.dirname(body), exist_ok=True)
    tmp = f"{body}.{os.getpid()}.tmp"
    with open(tmp, "wb") as fh:
        fh.write(content)
    os.replace(tmp, body)
    with open(meta, "w") as fh:
        json.dump({"url": url, "status": status, "fetched_utc":
                   time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, fh)


def fetch(service, path_or_url, params=None, data=None, method=None, use_cache=True,
          mirrors=None, wall=WALL, ok_status=(200,), timeout=TIMEOUT):
    """Bytes of one reply. `path_or_url` is a full URL, or a path joined to each mirror of
    `service`. A reply whose status is in `ok_status` is cached and returned. Raises
    `Unavailable` when every mirror fails. `timeout` is (connect, read) in seconds."""
    method = method or ("POST" if data is not None else "GET")
    bases = mirrors if mirrors is not None else MIRRORS.get(service, [None])
    errors = []
    for base in bases:
        url = path_or_url if base is None else base.rstrip("/") + "/" + path_or_url.lstrip("/")
        key = cache_key(method, url, params, data)
        body, _ = cache_paths(service, key)
        if use_cache and os.path.exists(body):
            with open(body, "rb") as fh:
                return fh.read()
        host = base or url.split("/")[2]
        if _down.get(host, 0) > time.time():
            errors.append(f"{url}: skipped, failed within the last {DOWN_S // 60} minutes")
            continue
        t_call = time.time()
        try:
            try:
                with slot(service), wall_limit(wall):
                    r = session().request(method, url, params=params, data=data, timeout=timeout)
            finally:
                WAIT[service] = WAIT.get(service, 0.0) + time.time() - t_call
            if r.status_code in ok_status:
                _store(service, key, url, r.content, r.status_code)
                return r.content
            errors.append(f"{url}: HTTP {r.status_code}")
            if r.status_code >= 500:
                _down[host] = time.time() + DOWN_S
        except (requests.RequestException, WallTimeout, OSError) as e:
            errors.append(f"{url}: {type(e).__name__}: {e}"[:300])
            _down[host] = time.time() + DOWN_S
    raise Unavailable("; ".join(errors))


def fetch_file(service, url, dest, wall=WALL):
    """Download `url` to `dest` once (the file itself is the cache). Raises `Unavailable`."""
    if os.path.exists(dest):
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = f"{dest}.{os.getpid()}.tmp"
    t_call = time.time()
    try:
        try:
            with slot(service), wall_limit(wall):
                r = session().get(url, timeout=TIMEOUT, stream=True)
                if r.status_code == 404:
                    raise NotFound(url)
                if r.status_code != 200:
                    raise Unavailable(f"{url}: HTTP {r.status_code}")
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
        finally:
            WAIT[service] = WAIT.get(service, 0.0) + time.time() - t_call
        os.replace(tmp, dest)
        return dest
    except (requests.RequestException, WallTimeout, OSError) as e:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise Unavailable(f"{url}: {type(e).__name__}: {e}"[:300])
    except (Unavailable, NotFound):
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def tested(fn, *args, **kwargs):
    """Run one network-dependent test. Returns its result, or {"result": UNAVAILABLE, ...}
    when the network fails, so the run goes on."""
    try:
        return fn(*args, **kwargs)
    except Unavailable as e:
        return {"result": UNAVAILABLE, "cause": getattr(e, "cause", "network"),
                "cause_class": RETRYABLE, "detail": str(e)[:500]}
