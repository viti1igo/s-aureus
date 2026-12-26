"""Descriptive support audit of three pinned, unrooted IQ-TREE outputs."""
from collections import defaultdict, Counter
from pathlib import Path
from zipfile import ZipFile
from datetime import datetime, timezone
import csv
import hashlib
import io
import json
import math
import os
import platform
import re
import statistics as st
import sys
import xml.etree.ElementTree as ET
from importlib.metadata import version
from Bio import Phylo, SeqIO

NAMES = ("old", "raw", "trim")
FIELDS = ("Cluster_primary", "Binding_group_primary")
PINS = {"biopython":"1.88", "matplotlib":"3.10.9", "numpy":"2.5.4", "pillow":"13.0.0",
        "contourpy":"1.4.0", "cycler":"0.12.1", "fonttools":"4.68.0",
        "kiwisolver":"1.5.1", "packaging":"26.3", "pyparsing":"3.3.3", "python-dateutil":"4.0.0", "six":"1.17.0"}
HERE = Path(__file__).resolve().parent
ID = re.compile(r"[A-Za-z0-9_]+\.[0-9]+")
TAG = {"old":"H", "raw":"U", "trim":"T"}


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def accession(raw, historic):
    key = re.sub(r"_orf\d+$", "", raw, flags=re.I) if historic else raw
    check(ID.fullmatch(key), "unknown accession syntax")
    return key


def workbook(data):
    def words(node):
        return "".join(t.text or "" for t in node.findall(".//{*}t"))

    with ZipFile(io.BytesIO(data)) as z:
        shared = ([words(i) for i in ET.fromstring(z.read("xl/sharedStrings.xml"))]
                  if "xl/sharedStrings.xml" in z.namelist() else [])
        rows = ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}sheetData/{*}row")
    labels, seqs, seen = {}, {}, set()
    header = dict(zip("AKOQ", ("Accession ID", *FIELDS, "RBP_sequence_primary")))
    for i, row in enumerate(rows):
        d = {}
        for c in row.findall("{*}c"):
            k = c.get("r").rstrip("0123456789")
            if k not in header:
                continue
            check(k not in d and c.find("{*}f") is None, "duplicate or calculated field")
            v = c.findtext("{*}v") or ""
            if c.get("t") == "inlineStr":
                v = words(c)
            elif c.get("t") == "s":
                check(v.isdigit() and int(v)<len(shared), "shared string")
                v = shared[int(v)]
            d[k] = v.strip()
        if i == 0:
            check(d == header, "unexpected Sheet1 columns")
            continue
        key = accession(d["A"], False)
        check(key not in seen, "duplicate accession in workbook")
        seen.add(key)
        if d.get("Q"):
            check(d.get("K") and d.get("O"), "unlabelled primary accession")
            labels[key] = (d["K"], d["O"])
            seqs[key] = d["Q"]
    check((len(seen),len(labels)) == (887,633), "workbook counts")
    return labels, seqs


def alignment(text, old=False, *, aligned=True):
    rows = {}
    for rec in SeqIO.parse(io.StringIO(text), "fasta"):
        key = accession(rec.id, old)
        seq = str(rec.seq).upper()
        check(key not in rows and re.fullmatch("[A-Z-]+" if aligned else "[A-Z]+",seq)
              and seq.strip("-"), "bad FASTA record")
        rows[key] = seq
    check(rows and (not aligned or len({len(v) for v in rows.values()}) == 1),
          "empty or ragged alignment")
    return rows


def map_columns(before, after, columns):
    tag, raw = columns.strip().split("\t")
    idx = list(map(int, raw.split(",")))
    check(tag == "#ColumnsMap" and list(before)==list(after), "map or ID order")
    check(idx == sorted(set(idx)) and idx[0]>=0 and idx[-1]<len(next(iter(before.values()))), "column indices")
    for k,v in before.items():
        check("".join(v[i] for i in idx)==after[k], "retained content differs")
    return idx


def canon(side, all_ids):
    side = frozenset(side)
    other = frozenset(all_ids - side)
    return min((side,other),key=lambda x:(len(x),sorted(x)))


def support(label):
    if label is None:
        return None
    check(re.fullmatch(r"\d+(?:\.\d+)?/\d+(?:\.\d+)?",label), "unrecognized support")
    p = tuple(map(float,label.split("/")))
    check(all(0<=v<=100 for v in p), "support outside range")
    return p


def flags(p):
    if p is None:
        return ("","","")
    return (int(p[0]>=80),int(p[1]>=95),int(p[0]>=80 and p[1]>=95))


def readtree(text, name, ids):
    ids = frozenset(ids)
    t = Phylo.read(io.StringIO(text), "newick")
    check(text.strip().endswith(";") and len(t.root.clades)==3 and not t.root.name, "expect unrooted IQ-TREE")
    tips = set()
    edges = {}
    for c in t.find_clades(order="postorder"):
        if c is t.root:
            continue
        check(c.branch_length is not None and math.isfinite(c.branch_length) and c.branch_length>=0, "branch length")
        if c.is_terminal():
            c.name = accession(c.name, name=="old")
            check(c.name in ids and c.name not in tips, "unknown or duplicate tree ID")
            tips.add(c.name)
            c.side = frozenset([c.name])
        else:
            check(len(c.clades)==2 and c.confidence is None,"unexpected topology or label")
            c.side = frozenset().union(*(x.side for x in c.clades))
            split = canon(c.side, ids)
            check(len(split)>=2 and split not in edges, "invalid or duplicate split")
            c.pair = support(c.name)
            c.eid = TAG[name]+str(len(edges)+1).zfill(3)
            edges[split] = (c.eid,c.pair,c.branch_length)
    check(tips==ids and len(edges)==len(ids)-3,"tip set or internal edge count")
    return t, edges


def summarize(edges):
    pairs = [p for _,p,_ in edges.values() if p is not None]
    check(pairs, "no paired supports")
    sh,uf = zip(*pairs)
    counts = [sum(a) for a in zip(*(flags(p) for p in pairs))]
    return dict(internal=len(edges), labelled=len(pairs), missing=len(edges)-len(pairs),
                sh_median=st.median(sh), sh_mean=st.mean(sh), uf_median=st.median(uf),
                uf_mean=st.mean(uf), sh80=counts[0], uf95=counts[1], both=counts[2],
                both_pct=100*counts[2]/len(pairs))


def project(edges, keep):
    """Restrict original splits, never invent support on contracted paths."""
    out = defaultdict(list)
    for side,e in edges.items():
        split = canon(side & keep, keep)
        if len(split)>=2:
            out[split].append(e)
    return dict(out)


def status(entries):
    if not entries:
        return "absent"
    if len(entries)>1:
        return "collapsed"
    return "missing" if entries[0][1] is None else "unique"


def pair(entries):
    return entries[0][1] if status(entries)=="unique" else None


def comparison(first,second):
    p,q = pair(first),pair(second)
    if p is None or q is None:
        return "NA"
    if p==q:
        return "same"
    if all(a<b for a,b in zip(p,q)):
        return "both up"
    if all(a>b for a,b in zip(p,q)):
        return "both down"
    return "mixed or tied"


def describe(entries):
    return ";".join(f"{i}={p[0]:g}/{p[1]:g}" if p else i+"=NA" for i,p,_ in entries)


def group_result(target, universe, mapping):
    """Exact unrooted separation. Either side can carry the group."""
    n=len(target)
    if n==0 or n==1 or len(universe-target)<2:
        return ("absent" if not n else "untestable", n, [])
    hit=mapping.get(canon(target,universe),[])
    if hit:
        return ("intact", n, hit)
    best=max([1]+[len(a) for s in mapping for a in (s,universe-s) if a<=target])
    return ("split", best, [])


def group_rows(views, labels):
    rows=[]
    for i,field in enumerate(FIELDS):
        for label in sorted({v[i] for v in labels.values()}):
            for name,(ids,mapping) in views.items():
                group={k for k in ids if labels[k][i]==label}
                state,best,hits=group_result(group,ids,mapping)
                rows.append(dict(field=field,label=label,tree=name,n=len(group),topology=state,
                                 largest_pure=best, edges=describe(hits),
                                 dual="" if name=="projected" else flags(pair(hits))[2]))
    return rows


def profile(group,labels,i):
    return "; ".join(f"{k} ({v})" for k,v in sorted(Counter(labels[a][i] for a in group).items()))


def matched_rows(views,labels):
    keep,raw = views["raw"]
    _,hist = views["projected"]
    _,trim = views["trim"]
    rows=[]
    for side in sorted(hist.keys() | raw.keys() | trim.keys(),key=lambda s:(-len(s),sorted(s))):
        a,b,c = [v.get(side,[]) for v in (hist,raw,trim)]
        rows.append(dict(size=len(side),major=int(len(side)*10>=len(keep)),
                         old=describe(a),old_status=status(a),raw=describe(b),trim=describe(c),
                         old_to_raw=comparison(a,b),raw_to_trim=comparison(b,c),
                         raw_dual=flags(pair(b))[2],trim_dual=flags(pair(c))[2],
                         cluster_side=profile(side,labels,0), binding_side=profile(side,labels,1),
                         smaller_side=" ".join(sorted(side))))
    return rows


def diagnostics(log,report,n,width):
    def grab(pattern,text=log,required=True):
        m=re.search(pattern,text)
        check(m or not required, "missing log field "+pattern)
        return m[1] if m else ""
    check(f"Alignment has {n} sequences with {width} columns" in log, "tree/alignment mismatch")
    check("SH-aLRT support (%) / ultrafast bootstrap support (%)" in report and "UNROOTED" in report,
          "unknown label order or rooting")
    check("Total wall-clock time" in log and "Total wall-clock time" in report and "ERROR:" not in log,
          "incomplete infer stage")
    check("1000 samples for ultrafast bootstrap" in log and "SH-like aLRT with 1000 replicates" in log,
          "replicate evidence")
    corrs=re.findall(r"Bootstrap correlation coefficient of split occurrence frequencies: ([.0-9]+)",log)
    return dict(model=grab(r"Best-fit model according to BIC: (\S+)",report),
                seed=grab(r"Seed:\s*(\d+)"),gap_over50=grab(r"(\d+) sequences contain more than 50% gaps/ambiguity"),
                gap_pct=grab(r"TOTAL\s+([0-9.]+)%"),composition_fail=grab(r"(\d+) sequences failed composition"),
                near_zero=grab(r"WARNING: (\d+) near-zero internal branches",report,False) or "unreported",
                short_cutoff=grab(r"near-zero internal branches \(<([\d.]+)\)",report,False),
                saturation_warning=int("saturated" in log.lower()),last_correlation=corrs[-1] if corrs else "",
                nonconvergence_warning=int(bool(re.search(r"bootstrap analysis did not converge|failed to converge|not converged",log+report,re.I))))


def write_csv(path,rows):
    with path.open("x",encoding="utf-8",newline="") as file:
        out=csv.DictWriter(file,fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


def analyze(data, output):
    labels,seqs=workbook(data["excel"])
    text=lambda key:data[key].decode("ascii" if key.endswith(("tree","aln")) else "utf-8")
    align={name:alignment(text(name+"_aln"),name=="old") for name in NAMES}
    reps=alignment(text("reps"),aligned=False)
    check(set(align["old"])==seqs.keys() and len(reps)==153 and reps.keys()<=seqs.keys(),"workbook join")
    check({k:seqs[k] for k in reps}==reps and list(align["raw"])==list(reps),"representatives")
    for name in ("old","raw"):
        for k,v in align[name].items():
            check(v.replace("-","")==seqs[k],"residue mismatch")
    kept=map_columns(align["raw"],align["trim"],text("map"))
    views,trees,summary,all_edges={},{},[],[]
    for name in NAMES:
        aln=align[name]
        ids=frozenset(aln)
        width=len(next(iter(aln.values())))
        tree,edges=readtree(text(name+"_tree"),name,ids)
        diag=diagnostics(text(name+"_log"),text(name+"_report"),len(ids),width)
        if name!="old":
            check(diag["seed"]=="20261226", "unexpected seed")
        check(width==dict(old=1332,raw=1366,trim=len(kept))[name],"alignment width")
        trees[name]=tree
        views[name]=(ids,project(edges,ids))
        summary.append(dict(tree=name,leaves=len(ids),width=width,**summarize(edges),**diag))
        for side,(edge,p,length) in edges.items():
            sh,uf=p if p else ("","")
            a,b,both=flags(p)
            all_edges.append(dict(tree=name,edge=edge,small_n=len(side),length=length,sh=sh,uf=uf,
                                  sh80=a,uf95=b,both=both,smaller_side=" ".join(sorted(side))))
        if name=="old":
            smaller=frozenset(reps)
            restricted=project(edges,smaller)
            check(len(restricted)==len(smaller)-3,"bad historical projection")
            views["projected"]=(smaller,restricted)
    groups=group_rows(views,labels)
    matches=matched_rows(views,labels)
    tips=[dict(accession=k,Cluster_primary=v[0],Binding_group_primary=v[1],retained=int(k in reps))
          for k,v in sorted(labels.items())]
    for key,rows in (("support",summary),("edges",all_edges),("matched",matches),("groups",groups),("tip_labels",tips)):
        write_csv(output/(key+".csv"),rows)
    from figures import render
    render(output,trees,labels,groups,summary,all_edges)
    print(json.dumps(summary),flush=True)


def main(root,run):
    check(platform.python_version()=="3.13.18" and all(version(k)==v for k,v in PINS.items()),"version mismatch")
    root=Path(root).absolute()
    check(root.resolve(strict=True)==root and re.fullmatch(r"trim-[a-z0-9]+-\d+",run),"unsafe root or run")
    folder=root/"rbp99-runs"/run
    check(folder.resolve(strict=True)==folder and (folder/"infer.finish").is_file(),"incomplete or unsafe run")
    pins=json.loads((HERE/"sources.json").read_text())
    def sources():
        blobs={}
        for key,(rel,h) in pins.items():
            path=root/rel
            check(path.resolve(strict=True)==path and path.is_relative_to(root) and path.is_file(),"unsafe source")
            blobs[key]=path.read_bytes()
            check(sha(blobs[key])==h,"source digest mismatch "+key)
        return blobs
    check(pins["trim_tree"][0]=="rbp99-runs/"+run+"/tree.treefile","wrong target")
    inputs=sources()
    dest=folder/"comparison"
    dest.mkdir(exist_ok=False)
    analyze(inputs,dest)
    check(inputs==sources(),"input changed")
    record=dict(timestamp=datetime.now(timezone.utc).isoformat(),command=[sys.executable,"-I","-B",*sys.argv],
                inputs=pins,python=platform.python_version(),packages=PINS,
                scripts={n:sha((HERE/n).read_bytes()) for n in ("compare.py","figures.py","test_compare.py","sources.json")},
                outputs={p.name:sha(p.read_bytes()) for p in dest.iterdir() if p.is_file() and not p.name.startswith("._")})
    with (dest/"manifest.json").open("x") as f:
        json.dump(record,f,indent=2,sort_keys=True)
    print("PASS comparison",dest)


if __name__=="__main__":
    sys.path.insert(0,str(HERE))
    main(*sys.argv[1:])
