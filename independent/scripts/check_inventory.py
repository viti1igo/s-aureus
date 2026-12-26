"""Inspect a read-only file inventory. No biological parsing or ingestion."""
import hashlib
import os
from pathlib import Path
import re
import stat
import sys

ROOT = Path(os.path.abspath(__file__)).parents[1]
DATA = ROOT / "data"
MANIFEST = "files.tsv"
HEADER = "id\tpath\tbytes\tsha256"


def collect(folder, files, errors):
    info = folder.lstat()
    if not stat.S_ISDIR(info.st_mode):
        errors.append(f"{folder.name} expected local directory, found link or non-directory")
        return
    if info.st_mode & 0o222:
        errors.append(f"data/{folder.relative_to(DATA)} expected read-only directory")
    for path in sorted(folder.iterdir()):
        name = path.relative_to(DATA).as_posix()
        info = path.lstat()
        if stat.S_ISDIR(info.st_mode):
            if not any(path.iterdir()):
                errors.append(f"unexpected empty directory {name}")
            collect(path, files, errors)
        elif not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            errors.append(f"{name} expected regular file, found link or special file")
        elif info.st_mode & 0o222:
            errors.append(f"{name} expected read-only file")
        else:
            files[name] = info.st_size


def read_manifest(errors):
    lines = (DATA / MANIFEST).read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != HEADER:
        errors.append(f"{MANIFEST}:1 expected {HEADER!r}")
        return {}
    entries = {}
    seen = set()
    for number, line in enumerate(lines[1:], 2):
        where = f"{MANIFEST}:{number}"
        fields = line.split("\t")
        if len(fields) != 4:
            errors.append(f"{where} expected 4 fields, found {len(fields)}")
            continue
        key, name, size, digest = fields
        if not key.strip() or key != key.strip() or key in seen:
            errors.append(f"{where} blank, padded or duplicate ID {key!r}")
        seen.add(key)
        if (name == MANIFEST or "\\" in name or name != name.strip()
                or any(part in ("", ".", "..") for part in name.split("/"))):
            errors.append(f"{where} unsafe path {name!r}")
        elif name in entries:
            errors.append(f"{where} duplicate path {name!r}")
        elif not re.fullmatch(r"[1-9][0-9]{0,18}", size) or not re.fullmatch(r"[a-f0-9]{64}", digest):
            errors.append(f"{where} expected positive bytes and lowercase SHA-256 for {name!r}")
        else:
            entries[name] = (int(size), digest)
    if not entries:
        errors.append(f"{MANIFEST} expected at least one valid file row")
    return entries


def check(require_data):
    files, errors = {}, []
    collect(DATA, files, errors)
    if not files:
        if require_data:
            errors.append("NO_DATA | expected data/files.tsv and payloads, found none")
        return errors, "NO_DATA | 0 files | research blocked"
    if not require_data:
        errors.append(f"data/ expected empty, found {len(files)} file(s), first {min(files)!r}")
    elif MANIFEST not in files:
        errors.append("missing read-only data/files.tsv")
    else:
        files.pop(MANIFEST)
        entries = read_manifest(errors)
        for name in sorted(entries.keys() - files.keys()):
            errors.append(f"missing {name}")
        for name in sorted(files.keys() - entries.keys()):
            errors.append(f"unexpected {name}")
        # Open only regular files observed locally, never a path supplied solely by the manifest.
        for name in sorted(files.keys() & entries.keys()):
            size, digest = entries[name]
            if files[name] != size:
                errors.append(f"{name} bytes expected {size}, found {files[name]}")
                continue
            with (DATA / name).open("rb") as stream:
                hasher = hashlib.sha256()
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    hasher.update(block)
                actual = hasher.hexdigest()
            if actual != digest:
                errors.append(f"{name} SHA-256 expected {digest}, found {actual}")
    return errors, f"{len(files)} file(s), {sum(files.values())} bytes | file integrity only"


if __name__ == "__main__":
    if Path(__file__).is_symlink() or (ROOT / "scripts").is_symlink():
        print("FAIL inventory | linked scripts are not allowed")
        sys.exit(1)
    if sys.argv[1:] not in ([], ["--require-data"]):
        print("FAIL inventory | expected no arguments or --require-data")
        sys.exit(2)
    try:
        problems, summary = check(bool(sys.argv[1:]))
    except (OSError, UnicodeError) as exc:
        print(f"FAIL inventory | cannot inspect data/ or data/files.tsv | {exc}")
        sys.exit(2)
    if problems:
        print("FAIL inventory | " + "\n".join(problems))
        sys.exit(1)
    print(f"PASS inventory | {summary}")
