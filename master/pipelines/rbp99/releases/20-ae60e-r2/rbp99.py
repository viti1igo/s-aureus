"""Read-only input checks and a new, non-overwriting Master run for item 2."""
import argparse
import hashlib
import io
import json
import os
import platform
import re
import stat
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from zipfile import BadZipFile, ZipFile

HERE = Path(__file__).resolve().parent
BOOK = "final_PhARIS_results.xlsx"
BOOK_HASH = "500b2624375098e87b092c90c2a6d465a613ccbbef85003a6f09e7b800d9bda6"
PYTHON = "3.14.7"
ROWS, PRIMARY, BLANK = 887, 633, 254
TRIAL_GROUPS = 153  # Deliberate review stop if the observed count differs from the reference trial.
SEED = 20261226
ID = re.compile(r"[A-Za-z0-9_]+\.[0-9]+")
AA = re.compile(r"[A-Z]+")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    info = path.lstat()
    require(stat.S_ISREG(info.st_mode) and info.st_nlink == 1 and info.st_size,
            f"{path.name}: expected a nonempty regular file without links")
    return path.read_bytes()


def save(path, text):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(text)


def write_json(path, obj):
    save(path, json.dumps(obj, indent=2, ensure_ascii=False, sort_keys=True) + "\n")


def stamp():
    return datetime.now(timezone.utc).isoformat()


def text_value(element):
    return "".join(t.text or "" for t in element.findall(".//{*}t"))


def records(data):
    """Parse the pinned workbook layout. Empty Q is missing, never a negative call."""
    with ZipFile(io.BytesIO(data)) as book:
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            strings = [text_value(i) for i in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        xml = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
    seen, accepted, missing = set(), {}, []
    for number, row in enumerate(xml.findall(".//{*}sheetData/{*}row"), 1):
        cells = {}
        for cell in row.findall("{*}c"):
            ref = cell.get("r", "")
            key = ref.rstrip("0123456789")
            if key not in ("A", "Q"):
                continue
            require(key not in cells and cell.find("{*}f") is None,
                    f"row {number}: duplicate or computed {key}")
            value = cell.findtext("{*}v") or ""
            if cell.get("t") == "s":
                require(value.isdecimal() and int(value) < len(strings), f"{ref}: bad string index")
                value = strings[int(value)]
            elif cell.get("t") == "inlineStr":
                value = text_value(cell)
            cells[key] = value.strip()
        if number == 1:
            require(cells == {"A": "Accession ID", "Q": "RBP_sequence_primary"},
                    "expected Accession ID in A and RBP_sequence_primary in Q")
            continue
        key, seq = cells.get("A", ""), cells.get("Q", "")
        require(ID.fullmatch(key) and key not in seen, f"row {number}: invalid or duplicate accession")
        seen.add(key)
        if seq:
            require(AA.fullmatch(seq), f"row {number}: invalid primary field")
            accepted[key] = seq
        else:
            missing.append(key)
    sizes = len(seen), len(accepted), len(missing)
    require(sizes == (ROWS, PRIMARY, BLANK), f"rows, primary, missing: expected {(ROWS, PRIMARY, BLANK)}, got {sizes}")
    return accepted, missing


def inventory(master):
    require(platform.python_implementation() == "CPython" and platform.python_version() == PYTHON,
            f"expected CPython {PYTHON}, found {platform.python_implementation()} {platform.python_version()}")
    data = read(master / BOOK)
    actual = digest(data)
    require(actual == BOOK_HASH, f"{BOOK}: expected SHA256 {BOOK_HASH}, got {actual}")
    accepted, missing = records(data)
    print(f"PASS input: {BOOK} XLSX {len(data)} bytes SHA256={actual} "
          f"rows={ROWS} unique_accessions={ROWS} primary={len(accepted)} blank={len(missing)}")
    return accepted, missing


def fasta(path, *, mmseqs_rep=False):
    result = {}
    key = None
    for n, line in enumerate(read(path).decode("ascii").splitlines(), 1):
        if line.startswith(">"):
            key = line[1:]
            if mmseqs_rep:
                # MMseqs2 20-ae60e can emit a space before an empty description.
                key = key.removesuffix(" ")
            require(ID.fullmatch(key) and key not in result, f"{path.name}:{n}: invalid/duplicate header")
            result[key] = ""
        else:
            require(key and re.fullmatch(r"[a-zA-Z-]+", line), f"{path.name}:{n}: invalid FASTA line")
            result[key] += line.upper()
    require(result and all(result.values()), f"{path.name}: empty record or no records")
    return result


def export(path, seqs):
    save(path, "".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    require(fasta(path) == seqs, f"{path.name}: export mismatch")


def membership(path, seqs):
    members = {}
    for n, row in enumerate(read(path).decode("ascii").splitlines(), 1):
        entry = row.split("\t")
        require(len(entry) == 2, f"{path.name}:{n}: expected two columns")
        rep, key = entry
        require(rep in seqs and key in seqs, f"{path.name}:{n}: unknown ID")
        require(key not in members, f"{path.name}:{n}: repeated member")
        members[key] = rep
    require(members.keys() == seqs.keys(), f"membership: expected {len(seqs)} IDs, got {len(members)}")
    reps = set(members.values())
    require(all(members[rep] == rep for rep in reps), "representative missing from own group")
    return {key: seqs[key] for key in sorted(reps)}


def check_alignment(path, reps):
    aln = fasta(path)
    require(list(aln) == list(reps), f"{path.name}: alignment IDs or order changed")
    widths = {len(seq) for seq in aln.values()}
    require(len(widths) == 1, f"{path.name}: unequal widths")
    for key, seq in aln.items():
        require(seq.replace("-", "") == reps[key], f"{path.name}: residue mismatch for {key}")
    return widths.pop()


def check_tree(tree_path, report_path, log_path, reps):
    """Validate the narrow unquoted Newick dialect written by IQ-TREE."""
    tree = read(tree_path).decode("ascii").strip()
    number = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
    pos = pairs = unlabelled = 0
    leaves = set()

    def accept(pattern):
        nonlocal pos
        match = re.match(pattern, tree[pos:])
        require(match, f"{tree_path.name}: unexpected Newick syntax at offset {pos}")
        pos += match.end()
        return match.group()

    def node(root=False):
        nonlocal pairs, unlabelled
        if tree[pos:pos+1] == "(":
            accept(r"\(")
            node()
            accept(",")
            node()
            while tree[pos:pos+1] == ",":
                accept(",")
                node()
            accept(r"\)")
            if not root and tree[pos:pos+1] != ":":
                left, right = accept(number + "/" + number).split("/")
                require(max(float(left), float(right)) <= 100, "support outside 0..100")
                pairs += 1
            elif not root:
                unlabelled += 1
        else:
            tip = accept(ID.pattern)
            require(tip in reps and tip not in leaves, "unknown or duplicate tree tip")
            leaves.add(tip)
        if not root:
            accept(":" + number)

    node(root=True)
    require(tree[pos:] == ";" and pairs > 0 and leaves == reps.keys(),
            f"tree: expected support labels and {len(reps)} leaves, got {len(leaves)} leaves")
    report = read(report_path).decode()
    log = read(log_path).decode()
    model = re.search(r"Best-fit model (?:according to BIC|according to AICc|according to AIC):\s*(\S+)", report)
    require(model, "no selected model in IQ-TREE report")
    require("SH-aLRT" in report and "ultrafast bootstrap" in report.lower(),
            "missing support method labels")
    require("Total wall-clock time" in log, "no IQ-TREE completion time")
    require(not re.search(r"(?:did not converge|not converged|failed to converge|^ERROR:)", log + "\n" + report, re.I | re.M),
            "IQ-TREE error or nonconvergence: retain run for review")
    if unlabelled:
        print(f"NOTICE {unlabelled} internal branches without support labels")
    return model[1], pairs, unlabelled


PROBES = {
    "mmseqs": ("mmseqs", "version", r"^(\S+)$"),
    "mafft": ("mafft", "--version", r"^v(\S+)(?:\s|$)"),
    "iqtree": ("iqtree3", "--version", r"^IQ-TREE.*?\bversion\s+(\S+)(?:\s|$)"),
}


def mafft_helpers(exe):
    prefix = Path(exe).resolve(strict=True).parent.parent
    candidates = [prefix / d / "mafft" for d in ("libexec", "lib")]
    paths = {p.resolve() for p in candidates if (p / "version").is_file()}
    require(len(paths) == 1, "expected one MAFFT helper directory with a version executable")
    return paths.pop()


def tool_env(exe):
    env = {key: val for key, val in os.environ.items() if key != "MAFFT_BINARIES"}
    if Path(exe).name == "mafft":
        env["MAFFT_BINARIES"] = str(mafft_helpers(exe))
    return env


def toolchain(location):
    lock = json.loads(read(HERE / "tools.lock.json"))
    require(lock["python"] == PYTHON, "wrong Python lock")
    require(lock["tools"].keys() == PROBES.keys(), "incomplete tool lock")
    paths = {}
    errors = []
    for name, spec in lock["tools"].items():
        exe, flag, pattern = PROBES[name]
        require((spec["file"], spec["probe"]) == (exe, flag), f"invalid tool specification: {name}")
        path = location / exe
        if not (path.is_file() and os.access(path, os.X_OK)):
            errors.append(f"missing {exe} {spec['version']} at {path}")
            continue
        sha = digest(path.read_bytes())
        require(spec["sha256"] in (None, sha), f"{name}: SHA256 mismatch {sha}")
        probe = subprocess.run([str(path), flag], text=True, timeout=30, env=tool_env(path),
                               capture_output=True, check=True)
        result = (probe.stdout + "\n" + probe.stderr).strip().splitlines()
        found = re.match(pattern, result[0].strip()) if result else None
        require(found and found[1] == spec["version"],
                f"{name}: expected {spec['version']}, got {result[:1]}")
        paths[name] = str(path)
        print(f"PASS tool: {name} {spec['version']} SHA256={sha}")
    require(not errors, " / ".join(errors))
    return paths


def binary_hashes(binaries):
    def fail(exc):
        raise exc

    hashes = {key: digest(Path(path).read_bytes()) for key, path in binaries.items()}
    helpers = mafft_helpers(binaries["mafft"])
    for folder, dirs, files in helpers.walk(on_error=fail):
        for name in files:
            child = folder / name
            require(child.is_file(), f"unexpected MAFFT helper: {child}")
            hashes["mafft/" + str(child.relative_to(helpers))] = digest(child.read_bytes())
    require("mafft/version" in hashes, "MAFFT helpers missing")
    return hashes


def environment_id(hashes):
    return digest(json.dumps(hashes, sort_keys=True, separators=(",", ":")).encode("utf-8"))


def run_stage(folder, stage, cmd, stdout_file=None):
    print(f"START {stage} {stamp()}", flush=True)
    entry = {"stage": stage, "argv": cmd, "cwd": str(folder), "start": stamp(),
             "stdout": stdout_file or stage + ".out", "stderr": stage + ".err"}
    write_json(folder / (stage + ".start.json"), entry)
    with (folder / entry["stdout"]).open("xb") as out, (folder / entry["stderr"]).open("xb") as err:
        proc = subprocess.run(cmd, cwd=folder, stdin=subprocess.DEVNULL, stdout=out, stderr=err,
                              env=tool_env(cmd[0]))
    entry.update(end=stamp(), exit=proc.returncode)
    write_json(folder / (stage + ".exit.json"), entry)
    require(proc.returncode == 0, f"{stage}: exit {proc.returncode}, inspect {entry['stderr']}")


def check_groups(folder, seqs):
    reps = membership(folder / "groups_cluster.tsv", seqs)
    require(fasta(folder / "groups_rep_seq.fasta", mmseqs_rep=True) == reps, "MMseqs2 representatives disagree with membership")
    print(f"CHECK complete partition: {len(seqs)} members, {len(reps)} groups", flush=True)
    require(len(reps) == TRIAL_GROUPS, f"review stop: external reference {TRIAL_GROUPS} groups, observed {len(reps)}. Keep the observed partition.")
    return reps


def check_products(folder, seqs, missing):
    require(fasta(folder / "primary.faa") == seqs, "input FASTA changed")
    require(read(folder / "missing.txt").decode().splitlines() == missing, "missing IDs changed")
    reps = check_groups(folder, seqs)
    require(fasta(folder / "representatives.faa") == reps, "representative export changed")
    width = check_alignment(folder / "aligned.faa", reps)
    model, pairs, unlabelled = check_tree(folder / "tree.treefile", folder / "tree.iqtree",
                                          folder / "tree.log", reps)
    return {"records": len(seqs), "blank": len(missing), "clusters": len(reps),
            "representatives": len(reps), "alignment_width": width, "tree_leaves": len(reps),
            "model": model, "trial_width_match": width == 1366,
            "labelled_internal": pairs, "unlabelled_internal": unlabelled}


def commands(binaries, threads):
    return [
        ("cluster", [binaries["mmseqs"], "easy-cluster", "primary.faa", "groups", "scratch",
                     "--min-seq-id", "0.99", "-c", "0.8", "--cov-mode", "0", "-s", "7.5",
                     "--threads", "1"]),
        ("align", [binaries["mafft"], "--amino", "--auto", "--inputorder", "--thread", "1",
                   "representatives.faa"]),
        ("infer", [binaries["iqtree"], "-s", "aligned.faa", "-st", "AA", "-m", "MFP",
                   "-B", "1000", "--alrt", "1000", "-seed", str(SEED),
                   "-T", str(threads), "--prefix", "tree"]),
    ]


PRODUCTS = ["primary.faa", "missing.txt", "groups_cluster.tsv", "groups_rep_seq.fasta",
            "representatives.faa", "aligned.faa", "tree.treefile", "tree.iqtree", "tree.log",
            "context.json"] + [stage + suffix for stage in ("cluster", "align", "infer")
                               for suffix in (".start.json", ".exit.json")]


def results(folder, master, seqs, missing):
    qc = check_products(folder, seqs, missing)
    context = json.loads(read(folder / "context.json"))
    require(context["input_sha256"] == digest(read(master / BOOK)) == BOOK_HASH, "workbook changed")
    require(context["code_sha256"] == digest(read(HERE / "rbp99.py")), "runner changed")
    require(context["lock_sha256"] == digest(read(HERE / "tools.lock.json")), "tool lock changed")
    require(environment_id(context["binary_sha256"]) == context["environment_sha256"],
            "recorded environment fingerprint mismatch")
    for stage, cmd in commands(context["binaries"], context["threads"]):
        start = json.loads(read(folder / (stage + ".start.json")))
        end = json.loads(read(folder / (stage + ".exit.json")))
        require(start["argv"] == end["argv"] == cmd and end["exit"] == 0, f"{stage}: run record mismatch")
    return {"qc": qc, "sha256": {n: digest(read(folder / n)) for n in PRODUCTS}}


def run(master, seqs, missing, binaries, threads, approved_digest):
    hashes = binary_hashes(binaries)
    require(environment_id(hashes) == approved_digest, "run needs the reviewed preflight --environment-sha256")
    parent = master / "rbp99-runs"
    parent.mkdir(exist_ok=True)
    require(not parent.is_symlink() and parent.resolve() == parent, "unsafe run parent")
    folder = Path(tempfile.mkdtemp(prefix="run-", dir=parent))
    print(f"NEW {folder}", flush=True)
    try:
        write_json(folder / "context.json", {
            "started": stamp(), "input": BOOK, "input_sha256": BOOK_HASH,
            "code_sha256": digest(read(HERE / "rbp99.py")),
            "lock_sha256": digest(read(HERE / "tools.lock.json")),
            "binaries": binaries, "binary_sha256": hashes, "environment_sha256": approved_digest,
            "threads": threads, "python": platform.python_version(),
            "system": platform.system(), "machine": platform.machine()})
        export(folder / "primary.faa", seqs)
        save(folder / "missing.txt", "\n".join(missing) + "\n")
        cluster, align, infer = commands(binaries, threads)
        run_stage(folder, *cluster)
        reps = check_groups(folder, seqs)
        export(folder / "representatives.faa", reps)
        run_stage(folder, *align, stdout_file="aligned.faa")
        width = check_alignment(folder / "aligned.faa", reps)
        print(f"PASS alignment: {len(reps)} rows, {width} columns", flush=True)
        if width != 1366:
            print("NOTICE width differs from the reported external trial (1366)", flush=True)
        run_stage(folder, *infer)
        require(binary_hashes(binaries) == json.loads(read(folder / "context.json"))["binary_sha256"],
                "executable changed during run")
        record = results(folder, master, seqs, missing)
        write_json(folder / "manifest.json", record)
        return folder.name, record
    except Exception as exc:
        write_json(folder / "failure.json", {"when": stamp(), "error": str(exc)})
        raise


def verify(master, seqs, missing, run_id, expected_environment=None):
    require(re.fullmatch(r"run-[a-z0-9_]{8}", run_id), "invalid run ID")
    folder = master / "rbp99-runs" / run_id
    require(folder.resolve(strict=True) == folder, "unsafe run directory")
    require(not (folder / "failure.json").exists(), "failed run")
    if expected_environment is not None:
        require(json.loads(read(folder / "context.json"))["environment_sha256"] == expected_environment,
                "unexpected recorded environment fingerprint")
    saved = json.loads(read(folder / "manifest.json"))
    fresh = results(folder, master, seqs, missing)
    require(saved == fresh, "run manifest mismatch")
    return fresh


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("action", choices=("inventory", "preflight", "run", "verify"))
    parser.add_argument("--master", type=Path, required=True)
    parser.add_argument("--bin", type=Path, help="directory of the pinned executables")
    parser.add_argument("--threads", type=int, default=4, choices=(1, 2, 4))
    parser.add_argument("--run-id")
    parser.add_argument("--environment-sha256", help="reviewed preflight fingerprint of executables and MAFFT helpers")
    parser.add_argument("--approved", action="store_true", help="only after explicit approval")
    args = parser.parse_args()
    try:
        master = args.master.absolute()
        require(master.resolve(strict=True) == master, "use the physical Master path")
        seqs, missing = inventory(master)
        if args.action == "inventory":
            return 0
        if args.action == "verify":
            require(args.run_id, "verify needs --run-id")
            record = verify(master, seqs, missing, args.run_id, args.environment_sha256)
        else:
            require(args.bin, "provide --bin for the locked environment")
            binaries = toolchain(args.bin.absolute())
            if args.action == "preflight":
                fingerprint = environment_id(binary_hashes(binaries))
                if args.environment_sha256 is not None:
                    require(fingerprint == args.environment_sha256, "environment fingerprint changed")
                print(f"CHECK environment SHA256={fingerprint}")
                print("PASS preflight only, no analysis")
                return 0
            require(args.approved, "run needs explicit approval and --approved")
            run_id, record = run(master, seqs, missing, binaries, args.threads, args.environment_sha256)
            require(verify(master, seqs, missing, run_id, args.environment_sha256) == record,
                    "readback failed")
        print("PASS verified products", json.dumps(record["qc"], sort_keys=True))
        return 0
    except (ValueError, OSError, BadZipFile, ET.ParseError, KeyError, TypeError,
            subprocess.SubprocessError, RuntimeError) as error:
        print(f"FAIL {args.action}: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
