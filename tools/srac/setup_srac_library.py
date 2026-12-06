#!/usr/bin/env python3
"""
setup_srac_library.py -- install the SRAC cross-section library into data/srac/library.

The library is not stored in git (about 220 MB). After cloning, run once, BEFORE `pip install .`:

    python3 tools/srac/setup_srac_library.py

That downloads srac_raw.zip (66 MB) from the link recorded in data/srac/srac_library.lock,
checks it, and builds the MCMR files from it (about 15 s). Other sources:

    python3 tools/srac/setup_srac_library.py --raw-zip ~/Downloads/srac_raw.zip   # downloaded by hand
    python3 tools/srac/setup_srac_library.py --pds ~/SRACW/SRACLIB-EDF70/pds     # from an SRAC install
    python3 tools/srac/setup_srac_library.py --check                              # report the state

Maintainer commands (on a computer that already has the library):

    python3 tools/srac/setup_srac_library.py --pack                 # write srac_raw.zip to upload
    python3 tools/srac/setup_srac_library.py --write-lock --url <Google Drive FILE link> --zip srac_raw.zip

Every source is checked against srac_library.lock: the content fingerprint of every SRAC member
must match, so every computer ends up with exactly the same library.

Only the Python standard library and numpy are needed.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import urllib.error
import urllib.request
import zipfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
from extract_srac_public import archive_all, build_mcmr  # noqa: E402

LIB = os.path.join(ROOT, "data", "srac", "library")
RAW = os.path.join(LIB, "raw")
LOCK = os.path.join(ROOT, "data", "srac", "srac_library.lock")
PDS_NAMES = ("pfast", "pthml", "pmcrs")
DEFAULT_PDS = [os.path.expanduser("~/SRACW/SRACLIB-EDF70/pds"), os.path.expanduser("~/SRACLIB-EDF70/pds"),
               "/opt/SRACW/SRACLIB-EDF70/pds", "C:/SRACW/SRACLIB-EDF70/pds", "D:/SRACW/SRACLIB-EDF70/pds"]
MANUAL = ("Download it by hand instead:\n"
          "  1. open {page} in a browser and download srac_raw.zip\n"
          "  2. python3 tools/srac/setup_srac_library.py --raw-zip <path to srac_raw.zip>")


# ------------------------------------------------------------------ lock / state
def load_lock():
    return json.load(open(LOCK)) if os.path.exists(LOCK) else None


def fingerprint(npz_path):
    """SHA-256 over (member name, int32 words) of every member, in name order. It describes the
    content, not the file, so archives rebuilt from the same SRAC library give the same value."""
    h = hashlib.sha256()
    with np.load(npz_path) as z:
        names = sorted(z.files)
        for n in names:
            h.update(n.encode())
            h.update(np.asarray(z[n], "<i4").tobytes())
    return h.hexdigest(), len(names)


def raw_fingerprints(raw_dir=RAW):
    out = {}
    for p in PDS_NAMES:
        f = os.path.join(raw_dir, f"{p}.npz")
        if not os.path.exists(f):
            return None
        fp, n = fingerprint(f)
        out[p] = dict(sha256=fp, members=n)
    return out


def matches_lock(fps, quiet=False):
    lock = load_lock()
    if lock is None or "pds" not in lock:
        if not quiet:
            print("  no srac_library.lock: content not verified")
        return True
    bad = [p for p in PDS_NAMES if fps[p]["sha256"] != lock["pds"][p]["sha256"]]
    if not quiet:
        print("  content matches srac_library.lock" if not bad else
              f"  content of {bad} does NOT match srac_library.lock (different SRAC library)")
    return not bad


FORMAT_VERSION = 3   # must match extract_srac_public.py and mcmr/srac.py


def mcmr_state():
    idx = os.path.join(LIB, "index.json")
    if not os.path.exists(idx):
        return False, "not built"
    index = json.load(open(idx))
    if index.get("format_version", 0) < FORMAT_VERSION:
        return False, f"older layout (format {index.get('format_version', 0)}), needs rebuilding"
    files = [f for v in index.get("nuclides", {}).values() for f in v.get("files", {}).values()]
    missing = sum(not os.path.exists(os.path.join(LIB, f)) for f in files)
    return missing == 0 and bool(files), f"{len(files) - missing}/{len(files)} files"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------ Google Drive
def drive_file_id(url):
    """File id from a Google Drive file link; SystemExit with advice for a folder link."""
    if re.search(r"drive\.google\.com/(drive/)?(u/\d+/)?folders/", url):
        sys.exit("That is a Google Drive FOLDER link. A folder cannot be downloaded by a script.\n"
                 "Open the folder, right-click srac_raw.zip > Share > 'Anyone with the link', "
                 "Copy link, and use that FILE link (https://drive.google.com/file/d/<ID>/view...).")
    for pat in (r"/file/d/([A-Za-z0-9_-]{10,})", r"[?&]id=([A-Za-z0-9_-]{10,})"):
        m = re.search(pat, url)
        if m:
            return m.group(1)
    return None


def direct_urls(url):
    """Candidate direct-download URLs for a link (Drive file links are rewritten)."""
    fid = drive_file_id(url) if "google.com" in url else None
    if fid:
        return [f"https://drive.usercontent.google.com/download?id={fid}&export=download&confirm=t",
                f"https://drive.google.com/uc?export=download&id={fid}&confirm=t"]
    return [url]


def download(url, dest):
    """Download to dest; returns True when dest is a zip file."""
    last = None
    for u in direct_urls(url):
        try:
            req = urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0 (mcmr setup)"})
            with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as out:
                total = int(r.headers.get("Content-Length") or 0)
                done = 0
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    out.write(chunk)
                    done += len(chunk)
                    pct = f" ({100 * done / total:.0f}%)" if total else ""
                    print(f"\r  downloaded {done / 1e6:.1f} MB{pct}", end="", flush=True)
            print()
        except (urllib.error.URLError, OSError) as e:
            last = e
            continue
        with open(dest, "rb") as fh:
            if fh.read(4) == b"PK\x03\x04":
                return True
        last = "the link returned a web page, not the zip (file not shared publicly, or a Drive warning page)"
    print(f"  download failed: {last}")
    return False


# ------------------------------------------------------------------ sources
def find_pds(given):
    cands = [given] if given else ([os.environ["SRACLIB_PDS"]] if os.environ.get("SRACLIB_PDS") else []) + DEFAULT_PDS
    for c in cands:
        if c and all(os.path.isdir(os.path.join(c, p)) for p in PDS_NAMES):
            return c
    if given:
        sys.exit(f"--pds {given}: the folders {', '.join(PDS_NAMES)} are not there")
    return None


def unpack_raw_zip(path):
    tmp = tempfile.mkdtemp(prefix="srac_raw_")
    try:
        with zipfile.ZipFile(path) as z:
            for p in PDS_NAMES:
                member = next((n for n in z.namelist() if os.path.basename(n) == f"{p}.npz"), None)
                if member is None:
                    sys.exit(f"{path}: {p}.npz not found in the archive")
                with z.open(member) as src, open(os.path.join(tmp, f"{p}.npz"), "wb") as dst:
                    shutil.copyfileobj(src, dst)
        fps = raw_fingerprints(tmp)
        if not matches_lock(fps):
            sys.exit("stopping: this archive is a different SRAC library than srac_library.lock")
        os.makedirs(RAW, exist_ok=True)
        for p in PDS_NAMES:
            shutil.move(os.path.join(tmp, f"{p}.npz"), os.path.join(RAW, f"{p}.npz"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print(f"  raw/ installed from {os.path.basename(path)}")


def build():
    fps = raw_fingerprints()
    if not matches_lock(fps, quiet=True):
        sys.exit("stopping: raw/ is a different SRAC library than srac_library.lock")
    print("  building MCMR files from raw/ ...")
    build_mcmr(LIB)
    ok, msg = mcmr_state()
    print(("\nREADY: SRAC library installed (" if ok else "\nINCOMPLETE (") + msg + f") in {os.path.relpath(LIB, os.getcwd())}")
    if ok:
        print("Next: pip install .")


def from_lock_download(url_override=None):
    lock = load_lock() or {}
    info = lock.get("download", {})
    url = url_override or info.get("url")
    if not url:
        return False
    tmp = os.path.join(tempfile.mkdtemp(prefix="srac_dl_"), "srac_raw.zip")
    print(f"downloading srac_raw.zip from {url}")
    try:
        if not download(url, tmp):
            sys.exit(MANUAL.format(page=url))
        want = info.get("sha256")
        if want and not url_override:
            got = sha256_file(tmp)
            if got != want:
                sys.exit(f"downloaded file sha256 {got}\n  expected            {want}\n"
                         "The file on the link is not the one recorded in srac_library.lock.\n"
                         + MANUAL.format(page=url))
            print("  file sha256 matches srac_library.lock")
        unpack_raw_zip(tmp)
    finally:
        shutil.rmtree(os.path.dirname(tmp), ignore_errors=True)
    return True


# ------------------------------------------------------------------ maintainer
def pack(dest):
    if raw_fingerprints() is None:
        sys.exit("raw/ is missing: install the library first")
    with zipfile.ZipFile(dest, "w", compression=zipfile.ZIP_STORED) as z:   # npz files are compressed
        for p in PDS_NAMES:
            z.write(os.path.join(RAW, f"{p}.npz"), arcname=f"{p}.npz")
    print(f"wrote {dest} ({os.path.getsize(dest) / 1e6:.0f} MB), sha256 {sha256_file(dest)}\n"
          "Upload it (e.g. Google Drive, shared as 'Anyone with the link'), then run\n"
          f"  python3 tools/srac/setup_srac_library.py --write-lock --url <FILE link> --zip {dest}")


def write_lock(url, zip_path, source):
    fps = raw_fingerprints()
    if fps is None:
        sys.exit("raw/ is missing: install the library first (the lock records its content)")
    lock = dict(description="SRAC public library used by MCMR. Written by tools/srac/setup_srac_library.py "
                            "--write-lock; commit this file.",
                library="SRAC 2006 public library SRACLIB-EDF70 (ENDF/B-VII.0): PFAST, PTHERMAL, PMCROSS",
                source=source, pds=fps)
    if url:
        if "google.com" in url and not drive_file_id(url):
            sys.exit(f"{url}: no Google Drive file id found in the link")
        if not zip_path:
            sys.exit("--write-lock --url needs --zip <the srac_raw.zip you uploaded>, to record its sha256")
        tmp = tempfile.mkdtemp(prefix="srac_chk_")
        try:
            with zipfile.ZipFile(zip_path) as z:
                z.extractall(tmp)
            if raw_fingerprints(tmp) != fps:
                sys.exit(f"{zip_path} does not hold the same content as raw/")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        lock["download"] = dict(url=url, file="srac_raw.zip", sha256=sha256_file(zip_path),
                                size_bytes=os.path.getsize(zip_path))
    elif (load_lock() or {}).get("download"):
        lock["download"] = load_lock()["download"]
    with open(LOCK, "w") as fh:
        json.dump(lock, fh, indent=1)
        fh.write("\n")
    print(f"wrote {os.path.relpath(LOCK, ROOT)}" + (f" (download link: {url})" if url else ""))


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw-zip", metavar="ZIP", help="install from a downloaded srac_raw.zip")
    ap.add_argument("--url", help="download link (default: the one in srac_library.lock)")
    ap.add_argument("--pds", help="SRACLIB-EDF70/pds folder of an SRAC installation")
    ap.add_argument("--check", action="store_true", help="only report the state of the library")
    ap.add_argument("--force", action="store_true", help="reinstall even if the library is complete")
    ap.add_argument("--pack", nargs="?", const="srac_raw.zip", metavar="ZIP", help="(maintainer) write the archive")
    ap.add_argument("--write-lock", action="store_true", help="(maintainer) record raw/ content and link")
    ap.add_argument("--zip", help="(maintainer, with --write-lock) the srac_raw.zip that was uploaded")
    a = ap.parse_args()

    if a.pack:
        return pack(a.pack)
    if a.write_lock:
        return write_lock(a.url, a.zip, a.pds or "SRACLIB-EDF70/pds")
    if a.check:
        fps = raw_fingerprints()
        print("raw/  :", "present" if fps else "missing")
        if fps:
            matches_lock(fps)
        print("mcmr/ :", mcmr_state()[1])
        lock = load_lock() or {}
        print("link  :", lock.get("download", {}).get("url", "none in srac_library.lock"))
        return

    if a.raw_zip:
        unpack_raw_zip(a.raw_zip)
        return build()
    if a.pds:
        archive_all(find_pds(a.pds), LIB)
        return build()
    if a.url:
        from_lock_download(a.url)
        return build()

    ok, msg = mcmr_state()
    if ok and raw_fingerprints() and not a.force:
        print(f"SRAC library already installed ({msg}). Use --force to reinstall, --check to verify.")
        return
    if raw_fingerprints():
        print("raw/ present: rebuilding the MCMR files")
        return build()
    pds = find_pds(None)
    if pds:
        print(f"SRAC installation found at {pds}")
        archive_all(pds, LIB)
        return build()
    if from_lock_download():
        return build()
    sys.exit("No source for the SRAC library: srac_library.lock has no download link and no SRAC "
             "installation was found. Use --raw-zip, --pds or --url (see data/srac/README.md).")


if __name__ == "__main__":
    main()
