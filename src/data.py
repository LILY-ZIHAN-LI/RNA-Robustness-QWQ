"""Input data handling: FASTA parsing, normalization, QC, retrieval and synthetic fixtures.

Design rules (see docs/methods.md):
* raw files in data/raw/ are never modified after retrieval;
* normalization (uppercase, T->U) is explicit and logged per record;
* any unexpected or ambiguous symbol rejects the record (it is never "repaired");
* empty files, empty records and duplicate IDs / duplicate sequences are rejected.
"""
from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import io
import json
import os
import time
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Iterable

import numpy as np

RNA_ALPHABET = frozenset("ACGU")
IUPAC_AMBIGUOUS = frozenset("NRYKMSWBDHV")
GAP_CHARS = frozenset("-.~")


class FastaError(ValueError):
    """Raised for structurally invalid FASTA input (empty file, duplicate IDs, ...)."""


class SequenceError(ValueError):
    """Raised for a sequence that fails normalization."""


@dataclass
class FastaRecord:
    id: str
    description: str
    sequence: str  # exactly as in file (whitespace inside lines removed)


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def sha256_file(path: str | os.PathLike) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_fasta_text(text: str) -> list[FastaRecord]:
    """Parse FASTA text strictly. Raises FastaError on empty input, data before a header,
    empty IDs, empty sequences or duplicate IDs."""
    if not text or not text.strip():
        raise FastaError("empty FASTA input")
    records: list[FastaRecord] = []
    cur_id = cur_desc = None
    chunks: list[str] = []
    for lineno, line in enumerate(text.splitlines(), start=1):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur_id is not None:
                records.append(FastaRecord(cur_id, cur_desc, "".join(chunks)))
            header = line[1:].strip()
            if not header:
                raise FastaError(f"line {lineno}: empty FASTA header")
            parts = header.split(None, 1)
            cur_id, cur_desc = parts[0], (parts[1] if len(parts) > 1 else "")
            chunks = []
        else:
            if cur_id is None:
                raise FastaError(f"line {lineno}: sequence data before first header")
            chunks.append("".join(line.split()))
    if cur_id is not None:
        records.append(FastaRecord(cur_id, cur_desc, "".join(chunks)))
    if not records:
        raise FastaError("no FASTA records found")
    seen: set[str] = set()
    for r in records:
        if not r.sequence:
            raise FastaError(f"record {r.id!r} has an empty sequence")
        if r.id in seen:
            raise FastaError(f"duplicate FASTA ID {r.id!r}")
        seen.add(r.id)
    return records


def parse_fasta(path: str | os.PathLike) -> list[FastaRecord]:
    with open(path, "r", encoding="utf-8") as fh:
        return parse_fasta_text(fh.read())


def normalize_sequence(seq: str) -> tuple[str, dict]:
    """Uppercase and convert T->U. Reject anything outside ACGU.

    Returns (normalized_sequence, log) where log records what was changed.
    Raises SequenceError with a machine-readable reason prefix on failure."""
    if seq is None or len(seq) == 0:
        raise SequenceError("empty: sequence is empty")
    upper = seq.upper()
    n_lower = sum(1 for a, b in zip(seq, upper) if a != b)
    bad = set(upper) - RNA_ALPHABET - {"T"}
    if bad:
        amb = sorted(bad & IUPAC_AMBIGUOUS)
        gaps = sorted(bad & GAP_CHARS)
        other = sorted(bad - IUPAC_AMBIGUOUS - GAP_CHARS)
        if amb:
            raise SequenceError(f"ambiguous_symbol: {''.join(amb)}")
        if gaps:
            raise SequenceError(f"gap_symbol: {''.join(gaps)}")
        raise SequenceError(f"invalid_alphabet: {''.join(other)}")
    n_t = upper.count("T")
    norm = upper.replace("T", "U")
    return norm, {"lowercase_converted": n_lower, "t_to_u_converted": n_t}


def gc_fraction(seq: str) -> float:
    return (seq.count("G") + seq.count("C")) / len(seq)


def write_fasta(path: str | os.PathLike, records: Iterable[tuple[str, str, str]], width: int = 80) -> None:
    """Write (id, description, seq) tuples atomically."""
    buf = io.StringIO()
    for rid, desc, seq in records:
        buf.write(f">{rid}{(' ' + desc) if desc else ''}\n")
        for i in range(0, len(seq), width):
            buf.write(seq[i:i + width] + "\n")
    atomic_write_text(path, buf.getvalue())


def atomic_write_text(path: str | os.PathLike, text: str) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".tmp{os.getpid()}")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def write_csv_atomic(path: str | os.PathLike, rows: list[dict], fieldnames: list[str]) -> None:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fieldnames, extrasaction="raise", lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow(r)
    atomic_write_text(path, buf.getvalue())


def read_csv(path: str | os.PathLike) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# ---------------------------------------------------------------------------
# Synthetic fixtures
# ---------------------------------------------------------------------------

def generate_synthetic_panel(lengths: list[int], replicates: int, seed: int,
                             id_prefix: str = "SYN", gc_prob: float = 0.5) -> list[dict]:
    """i.i.d. random RNA sequences with P(G)=P(C)=gc_prob/2, P(A)=P(U)=(1-gc_prob)/2.

    Generated from a fixed seed, in a fixed order (lengths ascending, replicate index),
    independent of any folding outcome."""
    rng = np.random.default_rng(seed)
    p = [(1 - gc_prob) / 2, gc_prob / 2, gc_prob / 2, (1 - gc_prob) / 2]  # A C G U
    out = []
    for L in sorted(lengths):
        for r in range(1, replicates + 1):
            idx = rng.choice(4, size=L, p=p)
            seq = "".join("ACGU"[i] for i in idx)
            out.append({"id": f"{id_prefix}_L{L:03d}_R{r}", "sequence": seq, "length": L,
                        "replicate": r, "seed": seed})
    return out


def write_synthetic(cfg: dict, raw_dir: Path) -> tuple[Path, Path]:
    s = cfg["synthetic"]
    panel = generate_synthetic_panel(s["lengths"], s["replicates"], s["seed"], s.get("id_prefix", "SYN"),
                                     s.get("gc_prob", 0.5))
    name = s.get("name", "synthetic_panel")
    fasta = raw_dir / f"{name}.fasta"
    meta = raw_dir / f"{name}_metadata.csv"
    if fasta.exists() and meta.exists():
        # raw inputs are immutable: verify the deterministic regeneration matches, never rewrite
        existing = {r.id: r.sequence for r in parse_fasta(fasta)}
        if existing != {p["id"]: p["sequence"] for p in panel}:
            raise FastaError(f"{fasta} differs from deterministic regeneration (seed {s['seed']}); refusing to overwrite")
        return fasta, meta
    today = _dt.date.today().isoformat()
    write_fasta(fasta, [(p["id"], f"synthetic iid seed={p['seed']}", p["sequence"]) for p in panel])
    rows = [{
        "reference_id": p["id"], "source_group": "synthetic", "source_database": "synthetic (this project)",
        "source_identifier": f"numpy.default_rng({p['seed']}) order {i}", "source_url": "",
        "rna_class": "synthetic iid random RNA", "organism": "", "tax_id": "",
        "original_topology": "none (synthetic)", "retrieval_date": today,
        "notes": f"uniform iid, gc_prob={s.get('gc_prob', 0.5)}",
    } for i, p in enumerate(panel)]
    write_csv_atomic(meta, rows, METADATA_FIELDS)
    return fasta, meta


METADATA_FIELDS = ["reference_id", "source_group", "source_database", "source_identifier", "source_url",
                   "rna_class", "organism", "tax_id", "original_topology", "retrieval_date", "notes"]

# ---------------------------------------------------------------------------
# Rfam retrieval (biological, non-infectious references)
# ---------------------------------------------------------------------------

CELLULAR_ORGANISMS_TAXID = "131567"
VIRUSES_TAXID = "10239"


def _http_get(url: str, retries: int = 3, timeout: int = 60) -> str:
    import requests
    last = None
    for attempt in range(retries):
        try:
            r = requests.get(url, timeout=timeout, headers={"User-Agent": "rna-robustness-course-project/1.0"})
            if 400 <= r.status_code < 500:
                raise RuntimeError(f"HTTP {r.status_code} (client error, not retried)")
            r.raise_for_status()
            return r.text
        except RuntimeError as e:
            raise RuntimeError(f"GET failed for {url}: {e}") from None
        except Exception as e:  # noqa: BLE001 - logged and re-raised
            last = e
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"GET failed for {url}: {last}")


def parse_stockholm_sequences(text: str) -> list[tuple[str, str]]:
    """Return [(name, aligned_seq)] in file order (handles interleaved blocks)."""
    order: list[str] = []
    seqs: dict[str, list[str]] = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith("#") or line.startswith("//"):
            continue
        parts = line.split()
        if len(parts) != 2:
            continue
        name, s = parts
        if name not in seqs:
            order.append(name)
            seqs[name] = []
        seqs[name].append(s)
    return [(n, "".join(seqs[n])) for n in order]


ENA_FIELDS = "accession,sequence_version,tax_id,scientific_name,tax_lineage,mol_type"


def ena_taxonomy_batch(accessions: list[str], cache: dict) -> dict:
    """Look up ENA sequence records (taxonomy lineage) in batches; results cached in `cache`."""
    todo = sorted({a.split(".")[0] for a in accessions} - set(cache))
    for i in range(0, len(todo), 150):
        chunk = todo[i:i + 150]
        url = ("https://www.ebi.ac.uk/ena/portal/api/search?result=sequence&includeAccessions="
               + ",".join(chunk) + f"&fields={ENA_FIELDS}&format=tsv")
        try:
            texts = [_http_get(url, retries=1)]
        except RuntimeError:  # e.g. HTTP 400 for some accession types: fall back to one-by-one
            texts = []
            for a in chunk:
                u1 = ("https://www.ebi.ac.uk/ena/portal/api/search?result=sequence&query=accession=%22"
                      f"{a}%22&fields={ENA_FIELDS}&format=tsv")
                try:
                    texts.append(_http_get(u1, retries=2))
                except RuntimeError:
                    cache[a] = {}
        for txt in texts:
            lines = [l for l in txt.splitlines() if l.strip()]
            hdr = lines[0].split("\t") if lines else []
            for l in lines[1:]:
                d = dict(zip(hdr, l.split("\t")))
                cache[d["accession"]] = d
        for a in chunk:
            cache.setdefault(a, {})  # not found in ENA
    return {a: cache.get(a.split(".")[0], {}) for a in accessions}


def fetch_rfam_panel(cfg: dict, raw_dir: Path, log=print) -> tuple[Path, Path, Path]:
    """Deterministic selection (rule v2): for each predeclared family (config order), scan the
    Rfam SEED alignment in file order and take the first sequence that
      (i)   has ungapped length in [min_len, max_len],
      (ii)  normalizes to pure ACGU (no ambiguity codes),
      (iii) is not identical to an already selected sequence,
      (iv)  has an ENA record whose taxonomy lineage contains cellular organisms (131567),
            does not contain Viruses (10239), and contains a taxid from the predeclared
            non-pathogenic organism allow-list.
    Every candidate examined is logged with its decision. Selection never uses folding results."""
    rf = cfg["rfam"]
    allow = {str(k): v for k, v in rf.get("organism_allowlist", {}).items()}
    panel = rf.get("panel_name", "rfam_panel")
    seed_dir = raw_dir / "rfam_seed"
    seed_dir.mkdir(parents=True, exist_ok=True)
    cache_path = raw_dir / "ena_taxonomy_cache.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    today = _dt.date.today().isoformat()
    rows, fasta_recs, scan_log = [], [], []
    used_seqs: set[str] = set()
    for fam in rf["families"]:
        acc = fam["accession"]
        seed_path = seed_dir / f"{acc}.seed.sto"
        if not seed_path.exists():
            url = rf["seed_url_template"].format(acc=acc)
            log(f"[fetch] {acc} seed <- {url}")
            atomic_write_text(seed_path, _http_get(url))
        cands = []
        for name, aln in parse_stockholm_sequences(seed_path.read_text(encoding="utf-8")):
            ungapped = "".join(c for c in aln if c not in GAP_CHARS)
            entry = {"family": acc, "seed_name": name, "ungapped_length": len(ungapped), "organism": "", "tax_id": ""}
            if not (rf["min_len"] <= len(ungapped) <= rf["max_len"]):
                scan_log.append({**entry, "decision": "reject", "reason": "length_out_of_range"})
                continue
            try:
                norm, _ = normalize_sequence(ungapped)
            except SequenceError as e:
                scan_log.append({**entry, "decision": "reject", "reason": str(e)})
                continue
            cands.append((name, ungapped, norm, entry))
        chosen = None
        for start in range(0, len(cands), 150):
            batch = cands[start:start + 150]
            tax = ena_taxonomy_batch([c[0].split("/")[0] for c in batch], cache)
            atomic_write_text(cache_path, json.dumps(cache, indent=1, sort_keys=True))
            for name, ungapped, norm, entry in batch:
                t = tax[name.split("/")[0]]
                entry = {**entry, "organism": t.get("scientific_name", ""), "tax_id": t.get("tax_id", "")}
                lineage = t.get("tax_lineage", "").split(";")
                if norm in used_seqs:
                    reason = "duplicate_sequence"
                elif not t:
                    reason = "no_ena_record"
                elif VIRUSES_TAXID in lineage or CELLULAR_ORGANISMS_TAXID not in lineage:
                    reason = "non_cellular_or_viral_taxonomy"
                elif allow and not (set(lineage) & set(allow)):
                    reason = "organism_not_on_allowlist"
                else:
                    reason = ""
                if reason:
                    scan_log.append({**entry, "decision": "reject", "reason": reason})
                    continue
                chosen = (name, ungapped, norm, t)
                scan_log.append({**entry, "decision": "select", "reason": "first_eligible"})
                break
            if chosen:
                break
        if chosen is None:
            log(f"[fetch] {acc}: NO eligible seed sequence - family dropped (recorded)")
            scan_log.append({"family": acc, "seed_name": "", "ungapped_length": "", "organism": "", "tax_id": "",
                             "decision": "family_dropped", "reason": "no_eligible_sequence"})
            continue
        name, ungapped, norm, t = chosen
        used_seqs.add(norm)
        rid = f"RF_{acc}_{fam['short']}"
        fasta_recs.append((rid, f"{name} Rfam:{acc}", ungapped))  # raw ungapped (as in Rfam)
        matched = sorted(set(t["tax_lineage"].split(";")) & set(allow))
        rows.append({
            "reference_id": rid, "source_group": "biological", "source_database": f"Rfam {rf['release']} SEED",
            "source_identifier": f"{acc}:{name} (ENA {t.get('accession')}.{t.get('sequence_version')})",
            "source_url": rf["seed_url_template"].format(acc=acc),
            "rna_class": fam["rna_class"], "organism": t.get("scientific_name", ""),
            "tax_id": t.get("tax_id", ""), "original_topology": "linear",
            "retrieval_date": today,
            "notes": (f"selection rule v{rf.get('selection_rule_version', 1)}; allow-list taxid {','.join(matched)}; "
                      f"seed file sha256={sha256_file(seed_path)[:16]}"),
        })
        log(f"[fetch] {acc}: selected {name} L={len(ungapped)} {t.get('scientific_name')}")
    fasta = raw_dir / f"{panel}.fasta"
    meta = raw_dir / f"{panel}_metadata.csv"
    scan = raw_dir / ("rfam_selection_scan.csv" if panel == "rfam_panel" else f"{panel}_selection_scan.csv")
    write_fasta(fasta, fasta_recs)
    write_csv_atomic(meta, rows, METADATA_FIELDS)
    write_csv_atomic(scan, scan_log, ["family", "seed_name", "ungapped_length", "organism", "tax_id", "decision", "reason"])
    return fasta, meta, scan


# ---------------------------------------------------------------------------
# Manifest / QC
# ---------------------------------------------------------------------------

MANIFEST_FIELDS = ["reference_id", "source_group", "source_database", "source_identifier", "source_url",
                   "rna_class", "organism", "tax_id", "length", "gc_fraction", "sequence_sha256",
                   "raw_sha256", "original_topology", "modeled_topologies", "retrieval_date",
                   "lowercase_converted", "t_to_u_converted", "raw_file"]
EXCLUSION_FIELDS = ["input_file", "reference_id", "reason", "detail"]


def build_manifest(inputs: list[dict], length_range: tuple[int, int] | None, processed_dir: Path,
                   qc_dir: Path, manifest_name: str = "manifest") -> tuple[list[dict], list[dict]]:
    """inputs: [{fasta, metadata, source_group, modeled_topologies}].

    Writes processed/<name>.csv, processed/<name>_normalized.fasta and qc/exclusions_<name>.csv.
    Raises FastaError on structurally invalid files (stop-on-invalid policy)."""
    manifest, exclusions = [], []
    seen_ids: dict[str, str] = {}
    seen_seq: dict[str, str] = {}
    for inp in inputs:
        recs = parse_fasta(inp["fasta"])
        meta = {r["reference_id"]: r for r in read_csv(inp["metadata"])} if inp.get("metadata") else {}
        for rec in recs:
            def exclude(reason, detail=""):
                exclusions.append({"input_file": str(inp["fasta"]), "reference_id": rec.id,
                                   "reason": reason, "detail": detail})
            if rec.id in seen_ids:
                raise FastaError(f"duplicate reference ID {rec.id!r} across inputs")
            seen_ids[rec.id] = str(inp["fasta"])
            try:
                norm, nlog = normalize_sequence(rec.sequence)
            except SequenceError as e:
                reason, _, detail = str(e).partition(":")
                exclude(reason, detail.strip())
                continue
            if length_range and not (length_range[0] <= len(norm) <= length_range[1]):
                exclude("length_out_of_range", str(len(norm)))
                continue
            h = sha256_text(norm)
            if h in seen_seq:
                exclude("duplicate_sequence", f"identical to {seen_seq[h]}")
                continue
            seen_seq[h] = rec.id
            m = meta.get(rec.id)
            if m is None:
                exclude("missing_metadata")
                continue
            if m["source_group"] != inp["source_group"]:
                raise FastaError(f"{rec.id}: source_group mismatch {m['source_group']} vs {inp['source_group']}")
            manifest.append({
                **{k: m[k] for k in METADATA_FIELDS if k in MANIFEST_FIELDS},
                "length": len(norm), "gc_fraction": round(gc_fraction(norm), 6),
                "sequence_sha256": h, "raw_sha256": sha256_text(rec.sequence),
                "modeled_topologies": ";".join(inp["modeled_topologies"]),
                "lowercase_converted": nlog["lowercase_converted"],
                "t_to_u_converted": nlog["t_to_u_converted"], "raw_file": str(inp["fasta"]),
                "_sequence": norm,
            })
    manifest.sort(key=lambda r: (r["source_group"], r["reference_id"]))
    if not manifest:
        raise FastaError("no valid sequences after QC")
    processed_dir.mkdir(parents=True, exist_ok=True)
    write_csv_atomic(processed_dir / f"{manifest_name}.csv",
                     [{k: r[k] for k in MANIFEST_FIELDS} for r in manifest], MANIFEST_FIELDS)
    write_fasta(processed_dir / f"{manifest_name}_normalized.fasta",
                [(r["reference_id"], r["source_group"], r["_sequence"]) for r in manifest])
    write_csv_atomic(qc_dir / f"exclusions_{manifest_name}.csv", exclusions, EXCLUSION_FIELDS)
    return manifest, exclusions


def load_manifest(processed_dir: Path, manifest_name: str) -> list[dict]:
    """Load the validated manifest and re-verify every sequence hash."""
    rows = read_csv(processed_dir / f"{manifest_name}.csv")
    seqs = {r.id: r.sequence for r in parse_fasta(processed_dir / f"{manifest_name}_normalized.fasta")}
    for r in rows:
        s = seqs[r["reference_id"]]
        if sha256_text(s) != r["sequence_sha256"]:
            raise FastaError(f"sequence hash mismatch for {r['reference_id']}")
        r["_sequence"] = s
        r["length"] = int(r["length"])
    return rows


# ---------------------------------------------------------------------------
# Dinucleotide-preserving shuffles (Stage F null model)
# ---------------------------------------------------------------------------

def dinucleotide_counts(seq: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for a, b in zip(seq, seq[1:]):
        out[a + b] = out.get(a + b, 0) + 1
    return out


def dinucleotide_shuffle(seq: str, rng: np.random.Generator) -> str:
    """Uniformly random sequence with exactly the same dinucleotide counts (and therefore the
    same first and last symbol and mononucleotide counts), via the Altschul-Erickson / Kandel
    et al. Eulerian-walk method:
      1. treat each adjacent pair as a directed edge in a multigraph over the alphabet;
      2. for every vertex except the last symbol, choose a random 'last exit' edge; accept the
         choice only if these edges form a tree rooted at the last symbol (else redraw);
      3. randomly permute the remaining exits of every vertex, append the last exit;
      4. walk from the first symbol consuming exits in order."""
    if len(seq) < 3:
        return seq
    first, last = seq[0], seq[-1]
    edges: dict[str, list[str]] = {}
    for a, b in zip(seq, seq[1:]):
        edges.setdefault(a, []).append(b)
    verts = sorted(edges)
    while True:
        last_exit = {}
        for v in verts:
            if v != last:
                last_exit[v] = edges[v][int(rng.integers(len(edges[v])))]
        ok = True
        for v in last_exit:                 # every vertex must reach `last` via last exits
            seen, u = set(), v
            while u != last:
                if u in seen or u not in last_exit:
                    ok = False
                    break
                seen.add(u)
                u = last_exit[u]
            if not ok:
                break
        if ok:
            break
    order: dict[str, list[str]] = {}
    for v in verts:
        rest = list(edges[v])
        if v in last_exit:
            rest.remove(last_exit[v])
        rest = [rest[i] for i in rng.permutation(len(rest))]
        if v in last_exit:
            rest.append(last_exit[v])
        order[v] = rest
    out, u, ptr = [first], first, {v: 0 for v in verts}
    for _ in range(len(seq) - 1):
        nxt = order[u][ptr[u]]
        ptr[u] += 1
        out.append(nxt)
        u = nxt
    res = "".join(out)
    assert dinucleotide_counts(res) == dinucleotide_counts(seq)
    return res


def write_shuffled(cfg: dict, raw_dir: Path, bio_fasta: Path, exclude_ids=None) -> tuple[Path, Path]:
    """K dinucleotide shuffles per biological reference (deterministic; immutable once written)."""
    sh = cfg["shuffle"]
    fasta = raw_dir / f"{sh['name']}.fasta"
    meta = raw_dir / f"{sh['name']}_metadata.csv"
    recs, rows = [], []
    today = _dt.date.today().isoformat()
    exclude = set(exclude_ids or ())  # e.g. references that already have shuffles from an earlier stage
    for idx, r in enumerate(parse_fasta(bio_fasta)):  # idx = position in the source FASTA (stable seed)
        if r.id in exclude:
            continue
        src, _ = normalize_sequence(r.sequence)
        rng = np.random.default_rng([sh["seed"], idx])
        seen = {src}
        for k in range(1, sh["k"] + 1):
            redraws = 0
            while True:
                s = dinucleotide_shuffle(src, rng)
                if s not in seen:
                    break
                redraws += 1
                if redraws > sh["max_attempts"]:
                    raise SequenceError(f"could not draw a distinct shuffle for {r.id}")
            seen.add(s)
            sid = f"SHUF_{r.id[3:]}_k{k:02d}"
            recs.append((sid, f"dinucleotide shuffle of {r.id} seed=({sh['seed']},{idx}) k={k}", s))
            rows.append({"reference_id": sid, "source_group": "shuffled_control",
                         "source_database": "derived (this project)",
                         "source_identifier": f"dinucleotide_shuffle({r.id}); rng=({sh['seed']},{idx}); k={k}",
                         "source_url": "", "rna_class": f"shuffled control of {r.id}", "organism": "", "tax_id": "",
                         "original_topology": "none (shuffled)", "retrieval_date": today,
                         "notes": f"parent={r.id}; redraws={redraws}"})
    if fasta.exists() and meta.exists():
        existing = {x.id: x.sequence for x in parse_fasta(fasta)}
        if existing != {a: c for a, _, c in recs}:
            raise FastaError(f"{fasta} differs from deterministic regeneration; refusing to overwrite")
        return fasta, meta
    write_fasta(fasta, recs)
    write_csv_atomic(meta, rows, METADATA_FIELDS)
    return fasta, meta
