"""r0_restore_raw.py -- restore the missing ds004117 raw files (sub-*/).

Every file and its expected size/MD5 is read from the dataset's own git history
(release 1.0.1), so nothing is guessed. Small text files are written straight
from git; the recordings (.set/.fdt) come from OpenNeuro's public S3 bucket.
An existing file is never overwritten: if it is wrong it is reported instead.
Interrupted downloads resume from their .part file; just run it again.

    python r0_restore_raw.py --check     lists what is missing, downloads nothing
    python r0_restore_raw.py             restores it
"""
import argparse, concurrent.futures as cf, hashlib, pathlib, re, shutil, subprocess, sys
import time, urllib.parse, urllib.request

ROOT = r"D:\DataSets\Sternberg Working Memory Dataset\ds004117"
BASE = "https://s3.amazonaws.com/openneuro.org/ds004117/"
KEY = re.compile(rb"MD5E-s(\d+)--([0-9a-f]{32})")


def git(root, *args, data=None):
    return subprocess.run(["git", "-C", str(root), *args], input=data,
                          capture_output=True, check=True).stdout


def catalogue(root):
    """[(path, blob or None, size, md5)] for every sub-* file in HEAD."""
    rows = [r.split("\t", 1) for r in git(root, "ls-tree", "-r", "-z", "HEAD").decode().split("\0") if r]
    rows = [(meta.split()[2], path) for meta, path in rows if path.startswith("sub-")]
    raw = git(root, "cat-file", "--batch", data="".join(s + "\n" for s, _ in rows).encode())
    out, pos = [], 0
    for _, path in rows:
        eol = raw.index(b"\n", pos)
        size = int(raw[pos:eol].split()[2])
        blob = raw[eol + 1:eol + 1 + size]
        pos = eol + size + 2
        m = KEY.search(blob) if size < 1000 and b"annex/objects" in blob else None
        if m:
            out.append((path, None, int(m[1]), m[2].decode()))
        else:
            out.append((path, blob, size, hashlib.md5(blob).hexdigest()))
    return out


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def fetch(base, dest, path, size, want, tries=5):
    target = dest / path
    part = target.with_name(target.name + ".part")
    target.parent.mkdir(parents=True, exist_ok=True)
    err = None
    for attempt in range(tries):
        try:
            have = part.stat().st_size if part.exists() else 0
            if have > size:
                part.unlink(); have = 0
            if have < size:
                req = urllib.request.Request(base + urllib.parse.quote(path))
                if have:
                    req.add_header("Range", f"bytes={have}-")
                with urllib.request.urlopen(req, timeout=60) as r:
                    with open(part, "ab" if r.status == 206 else "wb") as f:
                        shutil.copyfileobj(r, f, 1 << 20)
            if part.stat().st_size == size and md5(part) == want:
                part.rename(target)          # only a verified file gets its real name
                return None
            if part.stat().st_size >= size:
                part.unlink()                # complete but wrong: start this file again
            err = "size or MD5 mismatch"
        except OSError as e:                 # includes URLError, timeouts, resets
            err = repr(e)
        time.sleep(min(2 ** attempt, 15))
    return err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--dest", default=None, help="default: same as --root")
    ap.add_argument("--base", default=BASE)
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    dest = pathlib.Path(a.dest or a.root)

    todo, ok, wrong = [], 0, []
    for item in catalogue(a.root):
        p = dest / item[0]
        if not p.is_file():
            todo.append(item)
        elif p.stat().st_size == item[2] and md5(p) == item[3]:
            ok += 1
        else:
            wrong.append(item[0])
    big = [t for t in todo if t[1] is None]
    need = sum(t[2] for t in todo)
    free = shutil.disk_usage(dest).free
    print(f"already correct: {ok}   missing: {len(todo)} ({len(big)} recordings, "
          f"{need / 2**30:.2f} GiB)   wrong: {len(wrong)}   free: {free / 2**30:.1f} GiB")
    for w in wrong:
        print("  present but different, left untouched:", w)
    if a.check:
        return 1 if wrong else 0
    if free < need + 2**30:
        print("Not enough free space; nothing written.")
        return 1

    for path, blob, _, _ in todo:
        if blob is not None:
            (dest / path).parent.mkdir(parents=True, exist_ok=True)
            (dest / path).write_bytes(blob)
    failed, got, t0 = [], 0, time.time()
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        jobs = {ex.submit(fetch, a.base, dest, p, s, h): (p, s) for p, _, s, h in big}
        for n, j in enumerate(cf.as_completed(jobs), 1):
            path, size = jobs[j]
            if j.result():
                failed.append(path)
                print(f"FAILED {path}: {j.result()}")
                continue
            got += size
            print(f"[{n}/{len(big)}] {path}  {got / 2**30:.2f} GiB  {(time.time() - t0) / 60:.1f} min", flush=True)
    if failed or wrong:
        print(f"\nINCOMPLETE: {len(failed)} failed, {len(wrong)} wrong. Run again to resume.")
        return 1
    print("\nCOMPLETE: every sub-* file is present and matches its recorded MD5.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
