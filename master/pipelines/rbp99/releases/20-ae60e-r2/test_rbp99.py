"""Tests use synthetic labels only. They never invoke a scientific tool."""
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import rbp99 as r


def workbook(rows):
    buf = io.BytesIO()
    xml = ["<worksheet><sheetData>"]
    for n, (key, value) in enumerate([("Accession ID", "RBP_sequence_primary")] + rows, 1):
        xml.append(f'<row r="{n}">')
        for col, text in (("A", key), ("Q", value)):
            if text is not None:
                xml.append(f'<c r="{col}{n}" t="inlineStr"><is><t>{text}</t></is></c>')
        xml.append("</row>")
    with ZipFile(buf, "w") as z:
        z.writestr("xl/worksheets/sheet1.xml", "".join(xml) + "</sheetData></worksheet>")
    return buf.getvalue()


class Checks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.data = {f"X{i}.1": chr(65 + i) * 4 for i in range(5)}
        self.keys = list(self.data)
        self.input = list(self.data.items()) + [("X5.1", None)]
        self.raw = workbook(self.input)
        (self.root / r.BOOK).write_bytes(self.raw)
        settings = patch.multiple(r, PRIMARY=5, BLANK=1, ROWS=6, TRIAL_GROUPS=4,
                                  BOOK_HASH=r.digest(self.raw))
        settings.start()
        self.addCleanup(settings.stop)
        self.reps = {k: self.data[k] for k in self.keys[:4]}
        self.table = [f"{k}\t{k}" for k in self.reps] + ["X0.1\tX4.1"]
        self.tree = "(X0.1:0,X1.1:1.2e-4,(X2.1:0.2,X3.1:1)90.1/87:0.1);"
        self.report = ("Best-fit model according to BIC: demo\n"
                       "SH-aLRT support (%) / ultrafast bootstrap support (%)\n")
        self.log = "Total wall-clock time used: mock\n"

    def test_inventory_without_legacy(self):
        self.assertEqual(r.inventory(self.root), (self.data, ["X5.1"]))

    def test_preflight_version_and_hash(self):
        spec = json.loads(r.read(r.HERE / "tools.lock.json"))
        bindir = self.root / "bin"
        bindir.mkdir()
        helpers = self.root / "libexec" / "mafft"
        helpers.mkdir(parents=True)
        r.save(helpers / "version", "fixture")
        r.save(helpers / "align", "original")
        answers = {}
        for name, entry in spec["tools"].items():
            exe = bindir / entry["file"]
            r.save(exe, "fixture")
            exe.chmod(0o700)
            entry["sha256"] = r.digest(r.read(exe))
            label = {"mafft": "v", "iqtree": "IQ-TREE multicore version ", "mmseqs": ""}[name]
            answers[str(exe)] = label + entry["version"]
        r.write_json(self.root / "tools.lock.json", spec)

        def probe(cmd, **kwargs):
            if Path(cmd[0]).name == "mafft":
                self.assertEqual(kwargs["env"]["MAFFT_BINARIES"], str(helpers))
            else:
                self.assertNotIn("MAFFT_BINARIES", kwargs["env"])
            return subprocess.CompletedProcess(cmd, 0, "", answers[cmd[0]])

        with patch.object(r, "HERE", self.root), patch.object(subprocess, "run", side_effect=probe), \
                patch.dict(os.environ, MAFFT_BINARIES="wrong"):
            tools = r.toolchain(bindir)
            self.assertEqual(set(tools), set(spec["tools"]))
            approved = r.environment_id(r.binary_hashes(tools))
            (helpers / "align").write_text("modified fixture")
            with self.assertRaisesRegex(ValueError, "reviewed preflight"):
                r.run(self.root, self.data, ["X5.1"], tools, 2, approved)
            self.assertFalse((self.root / "rbp99-runs").exists())
            answers[str(bindir / "mafft")] += "0"
            with self.assertRaisesRegex(ValueError, "expected"):
                r.toolchain(bindir)
            answers[str(bindir / "mafft")] = answers[str(bindir / "mafft")][:-1]
            (bindir / "mmseqs").write_text("modified fixture")
            with self.assertRaisesRegex(ValueError, "SHA256"):
                r.toolchain(bindir)

    def test_helper_override_during_run(self):
        exe = self.root / "bin" / "mafft"
        exe.parent.mkdir()
        r.save(exe, "fixture")
        helpers = self.root / "lib" / "mafft"
        helpers.mkdir(parents=True)
        r.save(helpers / "version", "fixture")
        with patch.dict(os.environ, MAFFT_BINARIES="wrong"), \
                patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 0)) as call:
            r.run_stage(self.root, "mock", [str(exe)])
            self.assertEqual(call.call_args.kwargs["env"]["MAFFT_BINARIES"], str(helpers))

    def test_no_approval_no_run(self):
        argv = ["rbp99", "run", "--master", str(self.root), "--bin", str(self.root)]
        with patch.object(sys, "argv", argv), patch.object(r, "toolchain", return_value={}), \
                patch.object(r, "run") as action:
            self.assertEqual(r.main(), 1)
            action.assert_not_called()
            self.assertFalse((self.root / "rbp99-runs").exists())

    def test_changed_source(self):
        (self.root / r.BOOK).write_bytes(self.raw + b"!")
        with self.assertRaisesRegex(ValueError, "SHA256"):
            r.inventory(self.root)

    def test_missing_source(self):
        with tempfile.TemporaryDirectory() as tmp, self.assertRaises(FileNotFoundError):
            r.inventory(Path(tmp))

    def test_wrong_counts(self):
        with self.assertRaisesRegex(ValueError, "expected"):
            r.records(workbook(self.input[:-1]))

    def test_duplicate_and_unsafe_id(self):
        for key in ("X1.1", "../sample", "X0", ""):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "invalid or duplicate"):
                r.records(workbook([(key, self.input[0][1])] + self.input[1:]))

    def test_bad_primary_field(self):
        with self.assertRaisesRegex(ValueError, "invalid primary"):
            r.records(workbook([("X0.1", "1-2")] + self.input[1:]))

    def test_source_link(self):
        link = self.root / "link"
        link.symlink_to(self.root / r.BOOK)
        with self.assertRaisesRegex(ValueError, "without links"):
            r.read(link)

    def test_no_overwrite(self):
        before = r.read(self.root / r.BOOK)
        with self.assertRaises(FileExistsError):
            r.save(self.root / r.BOOK, "bad")
        self.assertEqual(before, r.read(self.root / r.BOOK))

    def test_membership(self):
        path = self.root / "table"
        r.save(path, "\n".join(self.table))
        self.assertEqual(r.membership(path, self.data), self.reps)

    def test_incomplete_or_bad_partition(self):
        for i, entries in enumerate((self.table[:-1], self.table + [self.table[0]],
                                     self.table + ["Z9.1\tX2.1"],
                                     ["X1.1\tX0.1"] + self.table[1:], ["bad"])):
            path = self.root / f"table{i}"
            r.save(path, "\n".join(entries))
            with self.subTest(i=i), self.assertRaises(ValueError):
                r.membership(path, self.data)

    def test_mmseqs_empty_description(self):
        r.save(self.root / "groups_cluster.tsv", "\n".join(self.table))
        path = self.root / "groups_rep_seq.fasta"
        raw = "".join(f">{k} \n{v}\n" for k, v in self.reps.items())
        r.save(path, raw)
        with self.assertRaisesRegex(ValueError, "header"):
            r.fasta(path)
        self.assertEqual(r.check_groups(self.root, self.data), self.reps)
        self.assertEqual(r.read(path), raw.encode("ascii"))

    def test_mmseqs_header_stays_strict(self):
        for i, header in enumerate((" X0.1", "X0.1  ", "X0.1\t", "X0.1 desc",
                                    "X0.1\t ", "X0 .1", " ", "X0 ", "X0.1 \nAAAA\n>X0.1")):
            with self.subTest(header=header):
                path = self.root / f"header{i}"
                r.save(path, f">{header}\nAAAA\n")
                with self.assertRaisesRegex(ValueError, "header"):
                    r.fasta(path, mmseqs_rep=True)

    def test_mmseqs_space_does_not_hide_wrong_content(self):
        r.save(self.root / "groups_cluster.tsv", "\n".join(self.table))
        raw = "".join(f">{k} \n{v}\n" for k, v in self.reps.items())
        r.save(self.root / "groups_rep_seq.fasta", raw.replace("AAAA", "CCCC", 1))
        with self.assertRaisesRegex(ValueError, "disagree"):
            r.check_groups(self.root, self.data)

    def test_benchmark_mismatch(self):
        r.save(self.root / "groups_cluster.tsv", "\n".join(self.table))
        r.export(self.root / "groups_rep_seq.fasta", self.reps)
        with patch.object(r, "TRIAL_GROUPS", 7), self.assertRaisesRegex(ValueError, "observed 4"):
            r.check_groups(self.root, self.data)

    def test_alignment(self):
        alignment = self.root / "aligned"
        r.export(alignment, {k: "-" + v for k, v in self.reps.items()})
        self.assertEqual(r.check_alignment(alignment, self.reps), 5)

    def test_bad_alignment(self):
        for i, variant in enumerate((dict(reversed(list(self.reps.items()))),
                                     {**self.reps, "X0.1": "----"},
                                     {**self.reps, "X0.1": "-"})):
            path = self.root / f"aln{i}"
            r.export(path, variant)
            with self.assertRaises(ValueError):
                r.check_alignment(path, self.reps)

    def test_tree_labels_and_nonconvergence(self):
        for i, (tree, log) in enumerate(((self.tree.replace("X1", "X0"), self.log),
                                        (self.tree.replace("X1", "X8"), self.log),
                                        (self.tree[:-1], self.log),
                                        (self.tree.replace("90.1/87", "201/87"), self.log),
                                        (self.tree, self.log + "WARNING: bootstrap analysis did not converge"))):
            paths = [self.root / f"{i}.{j}" for j in range(3)]
            for p, text in zip(paths, [tree, self.report, log]):
                r.save(p, text)
            with self.subTest(i=i), self.assertRaises(ValueError):
                r.check_tree(*paths, self.reps)

    def test_unlabelled_internal_branch_recorded(self):
        tree = self.tree.replace("X0.1:0,X1.1:1.2e-4", "(X0.1:0,X1.1:1.2e-4):0.01")
        paths = [self.root / f"tree.{j}" for j in range(3)]
        for p, text in zip(paths, [tree, self.report, self.log]):
            r.save(p, text)
        self.assertEqual(r.check_tree(*paths, self.reps), ("demo", 1, 1))

    def test_nonzero_exit_stops(self):
        with patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 9)):
            with self.assertRaisesRegex(ValueError, "exit 9"):
                r.run_stage(self.root, "fake", ["fake"])
        self.assertEqual(json.loads(r.read(self.root / "fake.exit.json"))["exit"], 9)

    def test_options(self):
        cmds = dict(r.commands(dict.fromkeys(("mmseqs", "mafft", "iqtree"), "mock"), 2))
        for arg, expected in (("--min-seq-id", "0.99"), ("-s", "7.5"), ("-c", "0.8"), ("--cov-mode", "0")):
            self.assertEqual(cmds["cluster"][cmds["cluster"].index(arg) + 1], expected)
        for arg, expected in (("-m", "MFP"), ("-B", "1000"), ("--alrt", "1000")):
            self.assertEqual(cmds["infer"][cmds["infer"].index(arg) + 1], expected)
        self.assertNotIn("-redo", cmds["infer"])

    def test_bad_run_id(self):
        with self.assertRaisesRegex(ValueError, "invalid run ID"):
            r.verify(self.root, self.data, ["X5.1"], "../old")

    def test_replay_and_tamper(self):
        def fake(cmd, cwd, stdout, **kwargs):
            if cmd[0] == "cluster":
                r.save(cwd / "groups_cluster.tsv", "\n".join(self.table))
                r.export(cwd / "groups_rep_seq.fasta", self.reps)
            elif cmd[0] == "align":
                stdout.write(r.read(cwd / "representatives.faa"))
            elif cmd[0] == "infer":
                for ext, text in (("treefile", self.tree), ("iqtree", self.report), ("log", self.log)):
                    r.save(cwd / ("tree." + ext), text)
            else:
                self.fail("unexpected command")
            return subprocess.CompletedProcess(cmd, 0)

        tools = {"mmseqs": "cluster", "mafft": "align", "iqtree": "infer"}
        for name in ("rbp99.py", "tools.lock.json"):
            r.save(self.root / name, "fixture")
        with patch.object(r, "HERE", self.root), patch.object(subprocess, "run", side_effect=fake), \
                patch.object(r, "binary_hashes", return_value=dict.fromkeys(tools, "mock")):
            approved = r.environment_id(r.binary_hashes(tools))
            first, qc = r.run(self.root, self.data, ["X5.1"], tools, 2, approved)
            second, _ = r.run(self.root, self.data, ["X5.1"], tools, 2, approved)
            self.assertNotEqual(first, second)
            self.assertEqual(r.verify(self.root, self.data, ["X5.1"], first), qc)
            self.assertEqual(r.verify(self.root, self.data, ["X5.1"], first, approved), qc)
            with self.assertRaisesRegex(ValueError, "unexpected recorded environment"):
                r.verify(self.root, self.data, ["X5.1"], first, "wrong")
            self.assertEqual(qc["qc"]["tree_leaves"], 4)
            path = self.root / "rbp99-runs" / first / "tree.treefile"
            path.write_text(self.tree.replace("90.1", "90.2"))
            with self.assertRaisesRegex(ValueError, "manifest mismatch"):
                r.verify(self.root, self.data, ["X5.1"], first)
        self.assertEqual(r.read(self.root / r.BOOK), self.raw)


if __name__ == "__main__":
    unittest.main(buffer=True, verbosity=2)
