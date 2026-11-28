import pytest

from src import data as D


def test_normalize_uppercase_and_t_to_u():
    seq, log = D.normalize_sequence("acgtT")
    assert seq == "ACGUU"
    assert log == {"lowercase_converted": 4, "t_to_u_converted": 2}


@pytest.mark.parametrize("bad,reason", [("ACGX", "invalid_alphabet"), ("ACGN", "ambiguous_symbol"),
                                        ("ACRG", "ambiguous_symbol"), ("AC-G", "gap_symbol"), ("AC*G", "invalid_alphabet")])
def test_reject_bad_alphabet(bad, reason):
    with pytest.raises(D.SequenceError, match=reason):
        D.normalize_sequence(bad)


def test_reject_empty_sequence():
    with pytest.raises(D.SequenceError):
        D.normalize_sequence("")


def test_empty_fasta_rejected():
    with pytest.raises(D.FastaError, match="empty"):
        D.parse_fasta_text("   \n\n")


def test_duplicate_ids_rejected():
    with pytest.raises(D.FastaError, match="duplicate"):
        D.parse_fasta_text(">a\nACGU\n>a\nGGGG\n")


def test_empty_record_rejected():
    with pytest.raises(D.FastaError, match="empty sequence"):
        D.parse_fasta_text(">a\n>b\nACGU\n")


def test_data_before_header_rejected():
    with pytest.raises(D.FastaError):
        D.parse_fasta_text("ACGU\n>a\nACGU\n")


def test_multiline_fasta_parsed_without_alteration():
    recs = D.parse_fasta_text(">x desc here\nacg\nUUt\n>y\nGG\n")
    assert [(r.id, r.description, r.sequence) for r in recs] == [("x", "desc here", "acgUUt"), ("y", "", "GG")]


def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return p


def test_manifest_excludes_and_keeps_raw(tmp_path):
    fa = _write(tmp_path, "in.fasta", ">a\nacgtacgt\n>b\nACGN\n>c\nACGUACGU\n>d\nGGGCCCAA\n")
    rows = [{k: "" for k in D.METADATA_FIELDS} | {"reference_id": r, "source_group": "synthetic"} for r in "abcd"]
    meta = tmp_path / "m.csv"
    D.write_csv_atomic(meta, rows, D.METADATA_FIELDS)
    raw_before = fa.read_bytes()
    man, exc = D.build_manifest([{"fasta": fa, "metadata": meta, "source_group": "synthetic",
                                  "modeled_topologies": ["linear"]}], None, tmp_path / "proc", tmp_path / "qc", "t")
    assert fa.read_bytes() == raw_before  # raw input untouched
    assert [m["reference_id"] for m in man] == ["a", "d"]
    reasons = {e["reference_id"]: e["reason"] for e in exc}
    assert reasons == {"b": "ambiguous_symbol", "c": "duplicate_sequence"}
    assert man[0]["t_to_u_converted"] == 2 and man[0]["lowercase_converted"] == 8
    loaded = D.load_manifest(tmp_path / "proc", "t")
    assert loaded[0]["_sequence"] == "ACGUACGU"


def test_manifest_duplicate_ids_across_files(tmp_path):
    f1 = _write(tmp_path, "1.fasta", ">a\nACGU\n")
    f2 = _write(tmp_path, "2.fasta", ">a\nGGGG\n")
    meta = tmp_path / "m.csv"
    D.write_csv_atomic(meta, [{k: "" for k in D.METADATA_FIELDS} | {"reference_id": "a", "source_group": "s"}], D.METADATA_FIELDS)
    inp = lambda f: {"fasta": f, "metadata": meta, "source_group": "s", "modeled_topologies": ["linear"]}
    with pytest.raises(D.FastaError, match="duplicate"):
        D.build_manifest([inp(f1), inp(f2)], None, tmp_path / "p", tmp_path / "q", "t")


def test_synthetic_panel_deterministic():
    a = D.generate_synthetic_panel([30, 20], 2, seed=11)
    b = D.generate_synthetic_panel([20, 30], 2, seed=11)
    assert a == b
    assert [x["id"] for x in a] == ["SYN_L020_R1", "SYN_L020_R2", "SYN_L030_R1", "SYN_L030_R2"]
    assert all(set(x["sequence"]) <= set("ACGU") and len(x["sequence"]) == x["length"] for x in a)
    assert D.generate_synthetic_panel([20], 1, seed=12)[0]["sequence"] != a[0]["sequence"]


def test_stockholm_interleaved():
    sto = "# STOCKHOLM 1.0\n#=GF ID x\nA/1-4 AC-G\nB/1-3 A--G\n\nA/1-4 U.\nB/1-3 C-\n//\n"
    assert D.parse_stockholm_sequences(sto) == [("A/1-4", "AC-GU."), ("B/1-3", "A--GC-")]


def test_synthetic_raw_files_immutable(tmp_path):
    cfg = {"synthetic": {"name": "s", "lengths": [20], "replicates": 2, "seed": 3}}
    f, m = D.write_synthetic(cfg, tmp_path)
    before = (f.read_bytes(), m.read_bytes())
    D.write_synthetic(cfg, tmp_path)                       # same seed: verified, not rewritten
    assert (f.read_bytes(), m.read_bytes()) == before
    cfg["synthetic"]["seed"] = 4
    with pytest.raises(D.FastaError):
        D.write_synthetic(cfg, tmp_path)                   # different content: refuse to overwrite


@pytest.mark.parametrize("seed", range(5))
def test_dinucleotide_shuffle_preserves_counts(seed):
    import numpy as np
    rng = np.random.default_rng(seed)
    src = "".join(rng.choice(list("ACGU"), size=120))
    s = D.dinucleotide_shuffle(src, np.random.default_rng(seed + 100))
    assert len(s) == len(src) and s[0] == src[0] and s[-1] == src[-1]
    assert D.dinucleotide_counts(s) == D.dinucleotide_counts(src)
    assert sorted(s) == sorted(src)


def test_dinucleotide_shuffle_deterministic_and_varied():
    import numpy as np
    src = "GGGCGCAAUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"
    a = D.dinucleotide_shuffle(src, np.random.default_rng(1))
    b = D.dinucleotide_shuffle(src, np.random.default_rng(1))
    assert a == b
    outs = {D.dinucleotide_shuffle(src, np.random.default_rng(k)) for k in range(30)}
    assert len(outs) > 25  # many distinct shuffles


def test_dinucleotide_shuffle_uniform_on_tiny_case():
    # "AACAA"... small sequence: all valid Eulerian words must appear with similar frequency
    import numpy as np
    from collections import Counter
    src = "ACAGAUA"
    rng = np.random.default_rng(0)
    c = Counter(D.dinucleotide_shuffle(src, rng) for _ in range(6000))
    assert all(D.dinucleotide_counts(w) == D.dinucleotide_counts(src) for w in c)
    freqs = np.array(list(c.values())) / 6000
    assert len(c) >= 2 and freqs.max() / freqs.min() < 1.3
