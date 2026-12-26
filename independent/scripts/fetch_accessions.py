"""Collect public record metadata only. There are no sequence download endpoints here."""
from datetime import datetime, timezone
import hashlib
from http.client import HTTPException
import json
import os
from pathlib import Path
import re
import stat
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DATASETS = "https://api.ncbi.nlm.nih.gov/datasets/v2/virus/accession/"
TERM = ("txid10239[Organism:exp] AND (Staphylococcus[All Fields] OR "
        "staphylococcal[Title] OR Staph[Title]) AND srcdb_{source}[PROP]")
BATCH = 100
ROOT = Path(os.path.abspath(__file__)).parents[1]


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def request_json(endpoint, log, **params):
    url = endpoint + "?" + urlencode(params)
    for attempt in range(4):
        time.sleep(0.5 if not attempt else 3 * attempt)
        row = {"url": url, "start": now()}
        log.append(row)
        try:
            req = Request(url, headers={"Accept": "application/json", "User-Agent": "MetadataRegister/1.0"})
            with urlopen(req, timeout=60) as response:
                raw = response.read()
                row.update(status=response.status, date=response.headers.get("Date"),
                           sha256=hashlib.sha256(raw).hexdigest())
                result = json.loads(raw)
                if "error" in result:
                    raise ValueError(str(result["error"])[:150])
                return result
        except (HTTPError, URLError, TimeoutError, ConnectionError, HTTPException, json.JSONDecodeError) as exc:
            row["error"] = str(exc)[:200]
            if attempt == 3 or isinstance(exc, HTTPError) and exc.code < 500 and exc.code not in (408, 429):
                raise
        finally:
            row["end"] = now()


def summary_fields(doc):
    names = doc.get("subtype", "").split("|")
    values = doc.get("subname", "").split("|")
    aligned = len(names) == len(values)
    pairs = list(zip(names, values)) if aligned else []
    return {
        "accession": doc["accessionversion"], "database": doc["sourcedb"],
        "record_date": doc["createdate"].replace("/", "-"),
        "update_date": doc["updatedate"].replace("/", "-"),
        "organism": doc["organism"], "title": doc.get("title", ""),
        "taxid": doc["taxid"], "length": doc["slen"],
        "qualifiers_aligned": aligned,
        "host": [v for k, v in pairs if k == "host"],
        "lab_host": [v for k, v in pairs if k == "lab_host"],
        "completeness": doc.get("completeness", ""),
    }


def virus_fields(doc):
    nuc = doc.get("nucleotide", {})
    if set(nuc) - {"sequence_hash"}:
        raise ValueError("unexpected nucleotide fields in metadata report")
    return {
        "accession": doc["accession"], "source": doc["source_database"],
        "host": doc.get("host", {}).get("organism_name", ""),
        "lab_host": doc.get("lab_host", ""),
        "is_lab_host": doc.get("is_lab_host", False),
        "virus": doc["virus"]["organism_name"],
        "completeness": doc.get("completeness", "UNKNOWN"),
        "length": doc.get("length"), "hash": nuc.get("sequence_hash", ""),
    }


def collect(get=request_json):
    log, searches, summaries, reports = [], {}, [], []
    seen = {}
    for source in ("GenBank", "RefSeq"):
        query = TERM.format(source=source.lower())
        hit = get(EUTILS + "esearch.fcgi", log, db="nuccore", term=query, retmode="json",
                  retmax=100000, idtype="acc")["esearchresult"]
        ids = hit["idlist"]
        if (hit.get("errorlist") or hit.get("warninglist") or not ids
                or int(hit["count"]) != len(ids) or int(hit["retstart"]) != 0):
            raise ValueError(f"{source} incomplete search or term warning")
        if any(not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*", key) for key in ids):
            raise ValueError("expected versioned accessions")
        searches[source] = {"term": query, "translation": hit["querytranslation"],
                            "count": len(ids), "ids": ids}
        seen.update(dict.fromkeys(ids))
        print(now(), source, len(ids), "search hits", flush=True)

    unique = sorted(seen)
    for first in range(0, len(unique), BATCH):
        part = unique[first:first + BATCH]
        keys = ",".join(part)
        docs = get(EUTILS + "esummary.fcgi", log, db="nuccore", id=keys,
                   retmode="json", version="2.0")["result"]
        group = [summary_fields(docs[uid]) for uid in docs["uids"]]
        if sorted(item["accession"] for item in group) != part:
            raise ValueError(f"ESummary batch at offset {first} differs from ESearch")
        summaries.extend(group)

        page = get(DATASETS + keys + "/dataset_report", log, page_size=200)
        batch = [virus_fields(doc) for doc in page.get("reports", [])]
        ids = [item["accession"] for item in batch]
        if (page.get("next_page_token") or "total_count" not in page or len(ids) != int(page["total_count"])
                or len(set(ids)) != len(ids) or not set(ids).issubset(part)):
            raise ValueError(f"unexpected report coverage at offset {first}")
        reports.extend(batch)
        print(now(), "ESummary", len(summaries), "Virus reports", len(reports), flush=True)

    return {"searches": searches, "summaries": summaries, "reports": reports, "requests": log}


def taxonomy(snapshot, get=request_json):
    log, taxa = [], []
    ids = sorted({row["taxid"] for row in snapshot["summaries"]})
    if not ids or any(type(i) is not int or i <= 0 for i in ids):
        raise ValueError("invalid taxon IDs")
    for first in range(0, len(ids), BATCH):
        part = ids[first:first + BATCH]
        keys = ",".join(map(str, part))
        page = get("https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/" + keys +
                   "/dataset_report", log, page_size=200)
        group = [row["taxonomy"] for row in page["reports"]]
        if page.get("next_page_token") or sorted(row["tax_id"] for row in group) != part:
            raise ValueError(f"taxonomy batch at {first} has missing, repeated or changed IDs")
        for row in group:
            ranks = row["classification"]
            taxa.append({"id": row["tax_id"], "name": row["current_scientific_name"]["name"],
                         **{rank: ranks.get(rank, {}).get("name", "")
                            for rank in ("acellular_root", "domain", "class", "family")}})
        print(now(), "taxa", len(taxa), flush=True)
    return {"taxa": taxa, "requests": log}


def main():
    if (len(sys.argv) != 3 or sys.argv[1] not in ("--fetch", "--taxonomy")
            or not re.fullmatch(r"accessions-[0-9]{2}", sys.argv[2])):
        raise ValueError("expected --fetch or --taxonomy followed by accessions-NN")
    if any(p.is_symlink() for p in (Path(__file__), ROOT / "scripts", ROOT / "results")):
        raise ValueError("linked script or results path")
    if not stat.S_ISDIR((ROOT / "results").lstat().st_mode):
        raise ValueError("expected results directory")
    folder = ROOT / "results" / sys.argv[2]
    target = folder / "metadata.json"
    if sys.argv[1] == "--fetch":
        if folder.exists() or folder.is_symlink():
            raise ValueError(f"occupied target {folder.name}")
        snapshot = collect()
        folder.mkdir(mode=0o700)
    else:
        if not stat.S_ISDIR(folder.lstat().st_mode):
            raise ValueError("linked or missing metadata directory")
        info = target.lstat()
        if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise ValueError("linked or invalid metadata")
        source = json.loads(target.read_bytes())
        target = folder / "taxonomy.json"
        if target.exists() or target.is_symlink():
            raise ValueError(f"occupied target {target.name}")
        snapshot = taxonomy(source)
    with target.open("x", encoding="utf-8") as stream:
        json.dump(snapshot, stream, ensure_ascii=False, sort_keys=True, indent=2)
        stream.write("\n")
    target.chmod(0o400)
    print("PASS retrieval |", target.relative_to(ROOT), "metadata only")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, TypeError, AttributeError, HTTPException) as error:
        print("FAIL retrieval |", error)
        sys.exit(2)
