"""Offline tests: synthetic genome, fake Ensembl / UCSC responses, fake isPcr.

Checks
  * primers match the genome at the reported coordinates on both strands;
  * every pair meets the Primer Express rules (Tm 58-60, GC 30-80 %, <= 2 G/C
    in the last five bases, no run of 4, amplicon 50-150 bp);
  * the amplicon covers the target: inside a long exon, across a short one;
  * common SNPs are avoided, or tolerated only outside the 3'-terminal bases
    and reported; the MAF cut-off and --strict behave;
  * repeats are avoided, or tolerated only in the 5' part and reported;
  * segmental duplications are flagged;
  * an in-silico PCR off-target product demotes a pair;
  * custom regions parse and design like a one-exon gene;
  * rare dbSNP variants under the primers are listed, never flagged.

Run:  python tests/test_offline.py   (or python -m pytest tests/)
"""
import json
import random
import stat
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import qpcrprimer_batch as qpb  # noqa: E402

rc = qpb.rc
random.seed(7)
CHROM = "".join(random.choice("ACGT") for _ in range(60000))
CHROM = CHROM[:9000] + CHROM[9000:9400].lower() + CHROM[9400:]  # a soft-masked repeat

GENES = {
    # exon 2 is 31 bp: too short for a 50-bp amplicon, so the pair must span it
    "PLUSGENE": dict(strand=1, exons=[(5000, 5300), (8000, 8030), (12000, 13400), (20000, 20600)],
                     tl=(5150, 20250)),
    "MINUSGENE": dict(strand=-1, exons=[(30000, 30500), (33000, 33090), (36000, 37200), (40000, 40250)],
                      tl=(30300, 40100)),
}


class FakeEnsembl:
    def __init__(self, *a, **k):
        pass

    def gene(self, sym):
        if sym not in GENES:
            raise LookupError(f"No valid lookup found for symbol {sym}")
        g = GENES[sym]
        return {"id": f"ENSG_{sym}", "display_name": sym, "Transcript": [{
            "id": f"ENST_{sym}", "version": 1, "strand": g["strand"], "seq_region_name": "1",
            "is_canonical": 1, "MANE": [{"type": "MANE_Select", "refseq_match": f"NM_{sym}.1"}],
            "Exon": [{"id": f"ENSE{i}", "start": s, "end": e} for i, (s, e) in enumerate(g["exons"])],
            "Translation": {"start": g["tl"][0], "end": g["tl"][1], "length": 999}}]}

    def sequence(self, chrom, start, end, strand):
        s = CHROM[start - 1:end]
        return s if strand == 1 else rc(s)

    def sequences(self, regions):
        self.posts = getattr(self, "posts", 0) + 1
        out = {}
        for q in regions:
            chrom, rest = q.split(":", 1)
            span, strand = rest.rsplit(":", 1)
            a, b = (int(x) for x in span.split(".."))
            out[q] = self.sequence(chrom, a, b, int(strand))
        return out


class FakeUCSC:
    def __init__(self, snps=(), repeats=(), segdups=(), variants=()):
        self._s, self._r, self._d, self._v = list(snps), list(repeats), list(segdups), list(variants)

    def all_variants(self, chrom, start, end):
        return [v for v in self._v if v["end"] >= start and v["start"] <= end]

    def snps(self, chrom, start, end, min_maf):
        return [s for s in self._s if s["end"] >= start and s["start"] <= end and (s["maf"] or 1) >= min_maf]

    def repeats(self, chrom, start, end):
        return self._r

    def segdups(self, chrom, start, end):
        return self._d

    def mane(self, chrom):
        """The UCSC MANE track as the API serves it: 0-based half-open."""
        if chrom != "chr1":
            return []
        rows = []
        for sym, g in GENES.items():
            ex = sorted(g["exons"])
            st = ex[0][0] - 1
            rows.append({
                "chrom": "chr1", "chromStart": st, "chromEnd": ex[-1][1],
                "name": f"ENST_{sym}.1", "geneName": f"ENSG_{sym}", "geneName2": sym,
                "ncbiId": f"NM_{sym}.1", "maneStat": "MANE Select",
                "strand": "+" if g["strand"] == 1 else "-",
                "thickStart": g["tl"][0] - 1, "thickEnd": g["tl"][1],
                "blockSizes": ",".join(str(e - s + 1) for s, e in ex) + ",",
                "chromStarts": ",".join(str(s - 1 - st) for s, _ in ex) + ",",
            })
        return rows


def snp(pos, maf=0.2, rs=None):
    return {"rs": rs or f"rs{pos}", "start": pos, "end": pos, "maf": maf, "class": "snv"}


def quiet(*_):
    pass


def run(sym, p=None, ucsc=None):
    p = p or qpb.Params()
    m = qpb.build_model(FakeEnsembl(), sym, None, p.flank_for(True) + 20)
    qpb.annotate(m, ucsc if ucsc is not None else FakeUCSC(), p, log=quiet)
    return m, qpb.design_gene(m, p, "GRCh38")


def run_region(name, chrom, a, b, p=None, ucsc=None):
    p = p or qpb.Params()
    m = qpb.region_model(name, chrom, a, b, p.flank_for(True) + 20)
    m.seq = FakeEnsembl().sequence(chrom, m.region_start, m.region_end, 1)
    qpb.annotate(m, ucsc if ucsc is not None else FakeUCSC(), p, log=quiet)
    return m, qpb.design_gene(m, p, "GRCh38")


def amp(g, label):
    return next(a for a in g["amplicons"] if a["label"] == label)


def genomic(a, b):
    return CHROM[a - 1:b].upper()


def exon_of(g, a):
    return next(e for e in g["exons"] if e["n"] == a["exons"][0])


def check_pair(m, g, a, b, p):
    seq = genomic(b["start"], b["end"])
    if m.strand == -1:
        seq = rc(seq)
    assert len(seq) == b["product"]
    assert seq.startswith(b["f_seq"]) and seq.endswith(rc(b["r_seq"])), (g["gene"], a["label"])
    assert b["amplicon"].upper() == seq
    pmin, pmax = p.product_range(a["relaxed"])
    assert pmin <= b["product"] <= pmax, (a["label"], b["product"])
    # coverage of the target
    cov = min(b["end"], a["target_end"]) - max(b["start"], a["target_start"]) + 1
    assert cov == b["target_cov"] >= a["min_cov"], (a["label"], cov, a["min_cov"])
    # placement as declared
    e = exon_of(g, a)
    inside = b["start"] >= e["start"] and b["end"] <= e["end"]
    assert b["placement"] == ("exonic" if inside else "spanning")
    fl = p.flank_for(a["relaxed"])
    assert b["start"] >= e["start"] - fl and b["end"] <= e["end"] + fl
    if a["relaxed"]:
        return
    # the Primer Express rules
    for s, tm, gc in ((b["f_seq"], b["f_tm"], b["f_gc"]), (b["r_seq"], b["r_tm"], b["r_gc"])):
        assert p.tm_min - p.tm_tol <= tm <= p.tm_max + p.tm_tol, (s, tm)
        assert p.gc_min <= gc <= p.gc_max, (s, gc)
        assert qpb.end_gc(s) <= p.max_end_gc, s
        assert qpb.max_run(s) <= p.max_poly_x and qpb.max_run(s, "G") <= p.max_poly_g, s
        assert p.size_min <= len(s) <= p.size_max
    assert b["d_tm"] <= p.max_tm_diff + 1e-9
    # the penalty is Primer Express's
    assert b["penalty"] == p.penalty(b["product"], b["f_len"], b["r_len"]), b
    import primer3
    assert b["f_tm"] == round(primer3.calc_tm(b["f_seq"], **p.tm_args()), 1)


def check_gene(sym, p=None, ucsc=None):
    p = p or qpb.Params()
    m, g = run(sym, p, ucsc)
    assert g["refseq"] == f"NM_{sym}.1" and g["selection"] == "MANE Select" and g["kind"] == "gene"
    assert not g["failures"], g["failures"]
    coding = [e["n"] for e in g["exons"] if e["coding"]]
    assert [a["exons"][0] for a in g["amplicons"]] == coding, "one target per coding exon"
    for a in g["amplicons"]:
        assert a["name"] == f'{sym}_qE{a["label"]}'
        for b in a["candidates"]:
            check_pair(m, g, a, b, p)
    return m, g


# ---------------------------------------------------------------- rules
def test_defaults_are_the_primer_express_rules():
    p = qpb.Params()
    assert (p.tm_min, p.tm_opt, p.tm_max) == (58.0, 59.0, 60.0)
    assert (p.gc_min, p.gc_max) == (30.0, 80.0)
    assert (p.product_min, p.product_max) == (50, 150)
    assert p.size_opt == 20 and p.max_end_gc == 2 and p.max_poly_g == 3 and p.max_tm_diff == 2.0
    assert p.max_poly_x == 6       # Primer Express accepts TTTTTT
    g = p.primer3_global()
    assert g["PRIMER_MAX_END_GC"] == 2 and g["PRIMER_GC_CLAMP"] == 0
    # Tm: Breslauer + Schildkraut, 50 mM Na+, 4.8 nM oligo, no Mg2+
    assert (g["PRIMER_TM_FORMULA"], g["PRIMER_SALT_CORRECTIONS"]) == (0, 0)
    assert (g["PRIMER_SALT_MONOVALENT"], g["PRIMER_SALT_DIVALENT"], g["PRIMER_DNTP_CONC"],
            g["PRIMER_DNA_CONC"]) == (50.0, 0.0, 0.0, 4.8)
    assert (g["PRIMER_MIN_TM"], g["PRIMER_MAX_TM"]) == (58.0 - p.tm_tol, 60.0 + p.tm_tol)


def test_penalty_is_primer_express():
    """5 x (amplicon - 50) + |F length - 20| + |R length - 20|: the formula fits
    all 200 sets of a Primer Express export exactly (docs/primer-express.md)."""
    p = qpb.Params()
    assert p.penalty(55, 17, 18) == 30 and p.penalty(55, 16, 18) == 31
    assert p.penalty(67, 19, 26) == 92 and p.penalty(76, 22, 21) == 133
    assert p.penalty(50, 20, 20) == 0


def test_primer_express_tm():
    """Primer Express Tm = Breslauer 1986 with the Schildkraut salt term at
    50 mM Na+ and 4.8 nM oligo - the formula UCSC In-Silico PCR uses at 50 nM,
    so UCSC reads a few degrees higher for the same oligo."""
    import primer3
    p = qpb.Params()
    assert round(primer3.calc_tm("CCACACCTGACCTGTAGCTG", **p.tm_args()), 1) == 55.3
    for s in ("CCACACCTGACCTGTAGCTG", "GCAAAGGCAACAGAGACACG", "TGAAGCTCTTCGGCATGGAT"):
        assert 3 < qpb.tm_ucsc(s) - primer3.calc_tm(s, **p.tm_args()) < 5, s


def test_helpers():
    assert qpb.end_gc("AAAAAAAATTTGC") == 2 and qpb.end_gc("AAAAGCGCG") == 5
    assert qpb.max_run("ACGGGGT") == 4 and qpb.max_run("ACGT") == 1
    assert qpb.max_run("ACCCCCAGGT", "G") == 2 and qpb.max_run("ACCCCCAGGT") == 5


def test_plus_strand():
    _, g = check_gene("PLUSGENE")
    assert all(a["tier"] == "clean" for a in g["amplicons"])
    # only the penalty may flag one: a 31-bp exon can need a longer amplicon
    assert all(a["status"] == "OK" for a in g["amplicons"] if a["label"] != "2")
    assert all(w.startswith("Primer Express penalty") for w in amp(g, "2")["warnings"])
    # long exons: the amplicon stays inside the exon
    for lab in ("1", "3", "4"):
        assert amp(g, lab)["placement"] == "exonic", lab
    # 31-bp exon: the pair spans it and covers all of it
    a = amp(g, "2")
    b = a["pairs"][0]
    assert a["placement"] == "spanning" and a["min_cov"] == 31 and b["target_cov"] == 31
    assert b["start"] <= 8000 and b["end"] >= 8030
    assert any("flanking" in n for n in a["notes"])


def test_minus_strand():
    _, g = check_gene("MINUSGENE")
    assert g["exons"][0]["start"] == 40000
    assert [a["label"] for a in g["amplicons"]] == ["1", "2", "3", "4"]
    assert all(a["status"] == "OK" for a in g["amplicons"])


def test_full_exon_target():
    _, g = check_gene("PLUSGENE", qpb.Params(target="full"))
    a = amp(g, "1")
    assert (a["target_start"], a["target_end"]) == (5000, 5300)


def test_lowest_penalty_wins_wherever_it_sits():
    """No pair inside the exon may beat the chosen one; a pair in the intron
    may be chosen only if it is strictly better."""
    for sym in GENES:
        m, g = run(sym)
        for a in g["amplicons"]:
            best = a["pairs"][0]
            assert all(best["penalty"] <= b["penalty"] for b in a["candidates"])
            if best["placement"] == "spanning":
                assert not any(b["placement"] == "exonic" and b["penalty"] == best["penalty"] for b in a["candidates"])


def test_coding_target_is_covered_even_with_a_long_utr():
    """Exon 4 of PLUSGENE is 601 bp, of which only 251 are coding: the
    amplicon must cover coding bases, not sit in the 3' UTR."""
    _, g = check_gene("PLUSGENE")
    a = amp(g, "4")
    assert (a["target_start"], a["target_end"]) == (20000, 20250)
    for b in a["candidates"]:
        assert b["target_cov"] >= 40 and b["start"] <= 20250 - 39


def test_product_bands():
    p = qpb.Params()
    assert p.product_bands() == [[50, 60], [61, 75], [76, 100], [101, 150]]
    assert p.product_bands(True) == [[50, 60], [61, 75], [76, 100], [101, 150], [151, 200]]
    assert p.product_bands(cap=70) == [[50, 60], [61, 70]]
    assert p.product_bands(cap=50) == [[50, 50]]


def test_impossible_settings_rejected():
    for kw in (dict(product_min=200, product_max=150), dict(product_min=30),
               dict(min_overlap=0), dict(min_overlap=80), dict(target="intron"),
               dict(tm_min=61)):
        try:
            qpb.Params(**kw)
        except ValueError:
            continue
        raise AssertionError(kw)


def test_distinct_pairs():
    mk = lambda f, r, pen: {"f_end3": f, "r_end3": r, "penalty": pen}
    pairs = [mk(100, 200, 0), mk(101, 230, 1), mk(140, 201, 2), mk(140, 240, 3), mk(120, 260, 4)]
    assert [b["penalty"] for b in qpb.distinct_pairs(pairs)] == [0, 3, 4]


def test_a_rejected_partner_does_not_hide_a_good_primer():
    """Primer3 may reuse a primer across the pairs it returns, so that when a
    primer's first partner fails the dimer check, its other pairings remain."""
    g = qpb.Params().primer3_global()
    assert g["PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE"] == -1 == g["PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE"]


def test_alternatives_are_distinct_pairs():
    _, g = run("PLUSGENE")
    a = amp(g, "3")
    pairs = {(b["f_seq"], b["r_seq"]) for b in a["pairs"]}
    assert len(a["pairs"]) == 3 and len(pairs) == 3
    assert [b["rank"] for b in a["pairs"]] == [1, 2, 3]
    pens = [b["penalty"] for b in a["candidates"]]
    assert pens == sorted(pens), "candidates come in Primer3 penalty order"


# ---------------------------------------------------------------- SNPs
def test_snp_under_best_primer_is_avoided():
    for sym in GENES:
        m0, g0 = run(sym)
        a0 = amp(g0, "3")
        b0 = a0["pairs"][0]
        f_3 = m0.to_genomic(m0.to_local(b0["start"] if m0.strand == 1 else b0["end"]) + b0["f_len"] - 1)
        r_mid = (b0["end"] - b0["r_len"] // 2) if m0.strand == 1 else (b0["start"] + b0["r_len"] // 2)
        uc = FakeUCSC(snps=[snp(f_3), snp(r_mid)])
        _, g = check_gene(sym, ucsc=uc)
        a = amp(g, "3")
        b = a["pairs"][0]
        assert a["tier"] == "clean" and not b["f_snps"] and not b["r_snps"]
        assert (b["f_seq"], b["r_seq"]) != (b0["f_seq"], b0["r_seq"])
        # the only possible flag: a longer amplicon, now over the penalty cut-off
        assert all(w.startswith("Primer Express penalty") for w in a["warnings"]), a["warnings"]


def dense_snps():
    # a SNP every 12 bp around the 31-bp exon 2: no primer can be SNP-free
    return FakeUCSC(snps=[snp(x, 0.05) for x in range(7880, 8160, 12)])


def test_dense_snps_fall_back_to_5prime_only():
    _, g = check_gene("PLUSGENE", ucsc=dense_snps())
    a = amp(g, "2")
    assert a["tier"] == "snp-5p" and a["status"] == "CHECK"
    for b in a["candidates"]:
        assert b["f_snps"] and all(s["pos3"] > 5 for s in b["f_snps"] + b["r_snps"])
    assert any("SNP rs" in w and "heterozygous deletion" in w for w in a["warnings"])
    assert amp(g, "1")["status"] == "OK"


def test_strict_mode_refuses_snps():
    _, g = run("PLUSGENE", qpb.Params(fallback=False), dense_snps())
    assert [f["label"] for f in g["failures"]] == ["2"]


def test_maf_threshold():
    rare = FakeUCSC(snps=[snp(x, 0.02) for x in range(7880, 8160, 12)])
    _, g = run("PLUSGENE", qpb.Params(snp_maf=0.05), rare)
    assert amp(g, "2")["tier"] == "clean"


def test_snps_between_primers_are_noted_not_flagged():
    m0, g0 = run("PLUSGENE")
    b0 = amp(g0, "3")["pairs"][0]
    mid = (b0["start"] + b0["end"]) // 2
    _, g = run("PLUSGENE", ucsc=FakeUCSC(snps=[snp(mid, rs="rs999")]))
    a = amp(g, "3")
    assert a["status"] == "OK" and a["pairs"][0]["f_seq"] == b0["f_seq"]
    assert a["pairs"][0]["amp_snps"] == [{"rs": "rs999", "maf": 0.2}]
    assert any("rs999" in n for n in a["notes"])


# ---------------------------------------------------------------- perfect matches
def write_2bit(path, seqs):
    """A UCSC .2bit (version 0, little-endian) with N and soft-mask blocks."""
    import re
    import struct
    code = {"T": 0, "C": 1, "A": 2, "G": 3}
    names = list(seqs)
    header = struct.pack("<IIII", 0x1A412743, 0, len(names), 0)
    index_len = sum(1 + len(n) + 4 for n in names)
    blobs, off = [], len(header) + index_len
    index = b""
    for n in names:
        sq = seqs[n]
        nb = [(m.start(), m.end() - m.start()) for m in re.finditer(r"[Nn]+", sq)]
        mb = [(m.start(), m.end() - m.start()) for m in re.finditer(r"[a-z]+", sq)]
        body = struct.pack("<II", len(sq), len(nb)) + b"".join(struct.pack("<I", x) for x, _ in nb) \
            + b"".join(struct.pack("<I", y) for _, y in nb) + struct.pack("<I", len(mb)) \
            + b"".join(struct.pack("<I", x) for x, _ in mb) + b"".join(struct.pack("<I", y) for _, y in mb) \
            + struct.pack("<I", 0)
        up = sq.upper().replace("N", "T") + "T" * (-len(sq) % 4)
        body += bytes((code[up[i]] << 6) | (code[up[i + 1]] << 4) | (code[up[i + 2]] << 2) | code[up[i + 3]]
                      for i in range(0, len(up), 4))
        index += bytes([len(n)]) + n.encode() + struct.pack("<I", off)
        blobs.append(body)
        off += len(body)
    Path(path).write_bytes(header + index + b"".join(blobs))


def test_read_2bit():
    with tempfile.TemporaryDirectory() as td:
        seqs = {"chr1": CHROM, "chrS": "ACGTNNNNacgtA", "chr1_KI0001v1_alt": "ACGT"}
        write_2bit(Path(td) / "g.2bit", seqs)
        got = dict(qpb.read_2bit(str(Path(td) / "g.2bit"), skip=lambda n: not qpb.main_assembly_contig(n)))
        assert got == {"chr1": CHROM.upper(), "chrS": "ACGTNNNNACGTA"}


def hits_genome(td, b):
    """chr2: an exact copy of F (another site, no product); chr3: F then its
    reverse complement 300 bp later (F alone makes a product); an alt contig
    copy of F, ignored."""
    spacer = "".join(random.Random(3).choice("ACGT") for _ in range(300))
    pad = "".join(random.Random(4).choice("ACGT") for _ in range(500))
    seqs = {"chr1": CHROM, "chr2": pad + b["f_seq"] + pad,
            "chr3": pad + b["f_seq"] + spacer + rc(b["f_seq"]) + pad,
            "chr2_KI0001v1_alt": pad + b["f_seq"] + pad}
    write_2bit(Path(td) / "g.2bit", seqs)
    return str(Path(td) / "g.2bit")


def test_primer_hits_on_both_strands():
    p = qpb.Params()
    for sym in GENES:
        _, g = run(sym, p)
        with tempfile.TemporaryDirectory() as td:
            write_2bit(Path(td) / "g.2bit", {"chr1": CHROM})
            assert qpb.run_primer_hits([g], str(Path(td) / "g.2bit"), p, log=quiet)
        for a in g["amplicons"]:
            for b in a["candidates"]:
                h = b["hits"]
                assert h["f_on_target"] and h["r_on_target"], (sym, a["label"])   # its own site, found
                assert h["f_n"] == h["r_n"] == 0 and not h["f_products"] and not h["r_products"]


def test_other_perfect_site_is_information_single_primer_product_is_flagged():
    p = qpb.Params()
    _, g = run("PLUSGENE", p)
    a = amp(g, "3")
    first = a["candidates"][0]
    with tempfile.TemporaryDirectory() as td:
        assert qpb.run_primer_hits([g], hits_genome(td, first), p, log=quiet)
    h = first["hits"]
    assert h["f_n"] == 3, h                                   # chr2, and chr3 twice; the alt copy ignored
    assert any(x.startswith("chr2:501-") and x.endswith("(+)") for x in h["f_sites"])
    assert any(x.endswith("(-)") for x in h["f_sites"])
    n = len(first["f_seq"])
    assert h["f_products"] == [f"chr3:501-{500 + 2 * n + 300} ({2 * n + 300} bp)"]
    qpb.finalize_gene(g, p)
    a = amp(g, "3")
    assert (a["pairs"][0]["f_seq"], a["pairs"][0]["r_seq"]) != (first["f_seq"], first["r_seq"]), \
        "a pair whose primer amplifies on its own is ranked down"
    demoted = next(b for b in a["pairs"] if b["f_seq"] == first["f_seq"] and b["r_seq"] == first["r_seq"]) \
        if any(b["f_seq"] == first["f_seq"] for b in a["pairs"]) else None
    assert demoted is None or demoted["rank"] > 1
    assert "primer alone" not in " ".join(a["warnings"])      # the new best pair is clean
    # with only the chr2 copy, the same pair stays best and OK, with a note
    _, g = run("PLUSGENE", p)
    first = amp(g, "3")["candidates"][0]
    with tempfile.TemporaryDirectory() as td:
        pad = "".join(random.Random(4).choice("ACGT") for _ in range(500))
        write_2bit(Path(td) / "g.2bit", {"chr1": CHROM, "chr2": pad + first["f_seq"] + pad})
        qpb.run_primer_hits([g], str(Path(td) / "g.2bit"), p, log=quiet)
    qpb.finalize_gene(g, p)
    a = amp(g, "3")
    assert a["pairs"][0]["f_seq"] == first["f_seq"] and a["status"] == amp(run("PLUSGENE", p)[1], "3")["status"]
    assert any("matches perfectly at 1 other site" in x and "chr2:501-" in x for x in a["notes"])
    assert qpb.hits_text(a["pairs"][0]["hits"], "f").startswith("1: chr2:501-")
    assert qpb.hits_text(a["pairs"][0]["hits"], "r") == "none" and qpb.products_text(a["pairs"][0]["hits"]) == "none"
    assert qpb.hits_text(None, "f") == qpb.products_text(None) == "not checked"


def test_single_primer_products_geometry():
    sites = [("chr1", 100, 119, "+"), ("chr1", 400, 419, "-"), ("chr1", 9000, 9019, "-"),
             ("chr1", 50, 69, "-"), ("chr2", 10, 29, "+")]
    assert qpb.single_primer_products(sites, 4000) == [("chr1", 100, 419)]


def test_primer_hit_scan_failure_is_not_fatal():
    _, g = run("PLUSGENE")
    assert qpb.run_primer_hits([g], "/nonexistent.2bit", qpb.Params(), log=quiet) is False
    assert all("hits" not in b for a in g["amplicons"] for b in a["candidates"])


# ---------------------------------------------------------------- rare variants
def rare(pos, maf=1e-5, rs=None, end=None):
    return {"rs": rs or f"rs{pos}", "chrom": "chr1", "start": pos, "end": end or pos, "maf": maf}


def test_primer_spans_follow_the_strand():
    for sym in GENES:
        m, g = run(sym)
        for a in g["amplicons"]:
            b = a["pairs"][0]
            sp = qpb.primer_spans(g["strand"], b)
            f_lo, f_hi, f3 = sp["f"]
            r_lo, r_hi, r3 = sp["r"]
            f, r = genomic(f_lo, f_hi), genomic(r_lo, r_hi)
            assert (f if m.strand == 1 else rc(f)) == b["f_seq"], sym
            assert (rc(r) if m.strand == 1 else r) == b["r_seq"], sym
            # the 3' base of each primer, read on the genome
            assert genomic(f3, f3) == (b["f_seq"][-1] if m.strand == 1 else rc(b["f_seq"][-1]))
            assert genomic(r3, r3) == (rc(b["r_seq"][-1]) if m.strand == 1 else b["r_seq"][-1])


def test_rare_variants_are_listed_not_flagged():
    for sym in GENES:
        _, g0 = run(sym)
        b0 = amp(g0, "3")["pairs"][0]
        sp = qpb.primer_spans(g0["strand"], b0)
        f3, r3 = sp["f"][2], sp["r"][2]
        step = -1 if g0["strand"] == 1 else 1          # away from the F 3' end, into the primer
        vs = [rare(f3, 8.6e-6, "rsF1"),                 # terminal base of F
              rare(f3 + 7 * step, None, "rsF8"),        # 8 nt from the 3' end, no large-cohort frequency
              rare(r3 - 3 * step, 2.6e-4, "rsR4"),      # 4 nt from the R 3' end
              rare((b0["start"] + b0["end"]) // 2, 1e-4, "rsMID")]   # between the primers: not listed
        _, g = run(sym)
        assert qpb.annotate_rare([g], qpb.api_fetcher(FakeUCSC(variants=vs), quiet), quiet)
        qpb.finalize_gene(g, qpb.Params())
        a = amp(g, "3")
        b = a["pairs"][0]
        assert (b["f_seq"], b["r_seq"]) == (b0["f_seq"], b0["r_seq"]), "rare variants never move the design"
        assert a["status"] == amp(g0, "3")["status"] and a["warnings"] == amp(g0, "3")["warnings"]
        assert b["f_rare"] == [{"rs": "rsF1", "maf": 8.6e-6, "pos3": 1}, {"rs": "rsF8", "maf": None, "pos3": 8}], sym
        assert b["r_rare"] == [{"rs": "rsR4", "maf": 2.6e-4, "pos3": 4}], sym
        assert g["annotated"]["rare_snps"] is True
        assert qpb.rare_text(b["f_rare"]) == "rsF1 (1 nt from 3', max 0.00086 %); rsF8 (8 nt from 3', no frequency in large cohorts)"
        assert qpb.rare_text([]) == "" and qpb.rare_text(None) == "not checked"


def test_common_snp_is_not_listed_again_as_rare():
    _, g = check_gene("PLUSGENE", ucsc=dense_snps())
    a = amp(g, "2")
    b = a["candidates"][0]
    s = b["f_snps"][0]
    sp = qpb.primer_spans(1, b)
    pos = sp["f"][2] - (s["pos3"] - 1)
    qpb.annotate_rare([g], lambda ws: {w: [rare(pos, 0.05, s["rs"])] for w in ws}, quiet)
    assert all(v["rs"] != s["rs"] for v in b["f_rare"])


def test_an_indel_counts_from_its_base_nearest_the_3prime_end():
    assert qpb.variants_under((100, 119, 119), [rare(110, end=125, rs="rsDEL")], set()) == \
        [{"rs": "rsDEL", "maf": 1e-5, "pos3": 1}]
    assert qpb.variants_under((100, 119, 100), [rare(95, end=104, rs="rsDEL")], set())[0]["pos3"] == 1
    assert qpb.variants_under((100, 119, 100), [rare(130)], set()) == []


def test_rare_frequency_comes_from_large_cohorts_only():
    idx = qpb.DBSNP155_SOURCES.index
    freqs = ["-inf"] * len(qpb.DBSNP155_SOURCES)
    freqs[idx("SGDP_PRJ")] = "0.5"                     # one allele seen once
    freqs[idx("GENOME_DK")] = "0.05"
    freqs[idx("TOPMED")] = "0.011043"
    freqs[idx("GnomAD_exomes")] = "0.01278"
    row = {"name": "rsX", "chrom": "chr1", "chromStart": 9, "chromEnd": 10, "minorAlleleFreq": ",".join(freqs) + ","}
    assert qpb.variant_record(row)["maf"] == 0.0128     # gnomAD exomes, not SGDP's 50 %
    small = ["-inf"] * len(qpb.DBSNP155_SOURCES)
    small[idx("SGDP_PRJ")] = "0.5"
    assert qpb.variant_record(dict(row, minorAlleleFreq=",".join(small)))["maf"] is None
    assert qpb.freq_text(None) == "no frequency in large cohorts"
    # the API gives a list: same order, same result
    assert qpb.large_cohort_maf([float(x) for x in freqs]) == 0.01278
    assert qpb.large_cohort_maf("") is None and qpb.large_cohort_maf(None) is None
    assert len(qpb.DBSNP155_SOURCES) == 31 and set(qpb.RARE_FREQ_SOURCES) <= set(qpb.DBSNP155_SOURCES)


def test_assign_to_windows():
    vs = [rare(10), rare(50, end=70, rs="rsLONG"), rare(200), dict(rare(60), chrom="chr2")]
    out = qpb.assign_to_windows(vs, [("chr1", 65, 80), ("chr1", 1, 5), ("chr3", 1, 9)])
    assert [v["rs"] for v in out[("chr1", 65, 80)]] == ["rsLONG"]
    assert out[("chr1", 1, 5)] == [] and out[("chr3", 1, 9)] == []
    assert qpb.merge_windows([("chr1", 10, 20), ("chr1", 15, 30), ("chr1", 40, 50), ("chr2", 1, 2)]) == \
        [("chr1", 10, 30), ("chr1", 40, 50), ("chr2", 1, 2)]


def write_bigbed(path, rows, per_block=3, per_leaf=2, compress=True):
    """A real bigBed (version 4, no zoom levels): chromosome B+ tree, a
    two-level R-tree (root -> leaves -> data blocks), zlib blocks. rows:
    (chrom, start0, end0, "rest\tof\tfields"), sorted."""
    import struct
    import zlib
    chroms = sorted({r[0] for r in rows})
    cid = {c: i for i, c in enumerate(chroms)}
    rows = sorted(rows, key=lambda r: (cid[r[0]], r[1], r[2]))
    ksize = max(len(c) for c in chroms)
    tree = struct.pack("<IIIIQQ", 0x78CA8C91, len(chroms), ksize, 8, len(chroms), 0) \
        + struct.pack("<BBH", 1, 0, len(chroms)) \
        + b"".join(c.encode().ljust(ksize, b"\0") + struct.pack("<II", cid[c], 10 ** 6) for c in chroms)
    chrom_tree, data_off = 64, 64 + len(tree)
    data, blocks = b"", []
    for k in range(0, len(rows), per_block):
        chunk = rows[k:k + per_block]
        raw = b"".join(struct.pack("<III", cid[c], st, en) + rest.encode() + b"\0" for c, st, en, rest in chunk)
        blob = zlib.compress(raw) if compress else raw
        blocks.append((cid[chunk[0][0]], chunk[0][1], cid[chunk[-1][0]], max(r[2] for r in chunk),
                       data_off + len(data), len(blob)))
        data += blob
    index_off = data_off + len(data)
    leaves = [blocks[k:k + per_leaf] for k in range(0, len(blocks), per_leaf)]
    rblock = max(per_leaf, len(leaves))
    root_size = 4 + 24 * len(leaves)
    leaf_off, leaf_nodes, o = [], [], index_off + 48 + root_size
    for lf in leaves:
        node = struct.pack("<BBH", 1, 0, len(lf)) + b"".join(struct.pack("<IIIIQQ", *x) for x in lf)
        leaf_off.append(o)
        leaf_nodes.append(node)
        o += len(node)
    root = struct.pack("<BBH", 0, 0, len(leaves)) + b"".join(
        struct.pack("<IIIIQ", lf[0][0], lf[0][1], lf[-1][2], max(x[3] for x in lf), off)
        for lf, off in zip(leaves, leaf_off))
    rhead = struct.pack("<IIQIIIIQII", 0x2468ACE0, rblock, len(blocks), blocks[0][0], blocks[0][1],
                        blocks[-1][2], blocks[-1][3], index_off, 1, 0)
    hdr = struct.pack("<IHHQQQHHQQIQ", 0x8789F2EB, 4, 0, chrom_tree, data_off, index_off, 17, 3, 0, 0,
                      65536 if compress else 0, 0)
    Path(path).write_bytes(hdr + tree + data + rhead + root + b"".join(leaf_nodes))


def dbsnp_rows():
    """bigDbSnp rows: rs<pos> SNVs every 7 bp on chr1 and chr2, an insertion, a long deletion."""
    tail = "\t0\t1\t{maf},\tA,\tG,\t0\tsnv\t\t1\t2"
    rows = [(c, x, x + 1, f"rs{c[-1]}_{x + 1}\tA\t1\tG," + tail.format(maf=1e-5 * (1 + x % 5)))
            for c in ("chr1", "chr2") for x in range(1000, 1400, 7)]
    rows.append(("chr1", 1200, 1200, "rsINS\t\t1\tA,\t0\t1\t3e-06,\t-,\tA,\t0\tins\t\t1\t2"))
    rows.append(("chr1", 1290, 1330, "rsDEL40\tA\t1\t-,\t0\t0\t\t\t\t0\tdel\t\t1\t2"))
    return rows


def expected(rows, windows):
    out = set()
    for c, s0, e0, rest in rows:
        v = qpb.variant_record({"chrom": c, "chromStart": s0, "chromEnd": e0,
                                **dict(zip(qpb.BIGDBSNP_COLS[3:], rest.split("\t")))})
        if any(c == wc and v["start"] <= we and v["end"] >= ws for wc, ws, we in windows):
            out.add((v["rs"], v["start"], v["maf"]))
    return out


def test_bigbed_reader_local():
    rows = dbsnp_rows()
    windows = [("chr1", 1050, 1060), ("chr1", 1199, 1215), ("chr1", 1320, 1322), ("chr2", 1390, 1500),
               ("chr9", 1, 100)]
    for compress in (True, False):
        with tempfile.TemporaryDirectory() as td:
            write_bigbed(Path(td) / "d.bb", rows, compress=compress)
            got = qpb.bigbed_variants(str(Path(td) / "d.bb"), windows, log=quiet)
        vs = {(v["rs"], v["start"], v["maf"]) for v in qpb.assign_to_windows(got, windows)[("chr1", 1199, 1215)]}
        assert {x[0] for x in vs} == {"rsINS", "rs1_1204", "rs1_1211"}
        allv = {(v["rs"], v["start"], v["maf"]) for w in windows for v in qpb.assign_to_windows(got, windows)[w]}
        assert allv == expected(rows, windows), compress
        assert "rsDEL40" in {x[0] for x in allv}          # a deletion reaching into a window from before it
    assert qpb.bigbed_variants("/nonexistent.bb", windows, log=quiet) is None


def range_server(path, fail_every=0):
    """HTTP server with byte ranges; every fail_every-th request is dropped."""
    import http.server
    import threading
    data = Path(path).read_bytes()
    count = {"n": 0}

    class H(http.server.BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, *a):
            pass

        def do_GET(self):
            count["n"] += 1
            if fail_every and count["n"] % fail_every == 0:
                self.send_response(503)
                self.send_header("Content-Length", "0")
                self.end_headers()
                return
            a, b = self.headers["Range"].split("=")[1].split("-")
            body = data[int(a):int(b) + 1]
            self.send_response(206)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, count


def test_bigbed_reader_over_http_with_retries():
    rows = dbsnp_rows()
    windows = [("chr1", 1000 + 20 * k, 1005 + 20 * k) for k in range(18)] + [("chr2", 1100, 1180)]
    with tempfile.TemporaryDirectory() as td:
        write_bigbed(Path(td) / "d.bb", rows)
        srv, count = range_server(Path(td) / "d.bb", fail_every=3)
        try:
            url = f"http://127.0.0.1:{srv.server_address[1]}/d.bb"
            reader = qpb.RangeReader(url, pause=0.01, log=quiet)
            got = qpb.bigbed_variants(url, windows, log=quiet, reader=reader)
            # header, chrom tree (2), R-tree root, leaves, blocks: nearby reads merged into few requests
            assert reader.requests <= 8, reader.requests
            allv = {(v["rs"], v["start"], v["maf"]) for w in windows for v in qpb.assign_to_windows(got, windows)[w]}
            assert allv == expected(rows, windows)
            # every request failing: reported, not fatal
            srv2, _ = range_server(Path(td) / "d.bb", fail_every=1)
            url2 = f"http://127.0.0.1:{srv2.server_address[1]}/d.bb"
            assert qpb.bigbed_variants(url2, windows, log=quiet,
                                       reader=qpb.RangeReader(url2, tries=2, pause=0.01, log=quiet)) is None
            srv2.shutdown()
        finally:
            srv.shutdown()


def test_bigbed_path_end_to_end_and_failure():
    _, g = run("PLUSGENE")
    b = amp(g, "3")["candidates"][0]
    f3 = qpb.primer_spans(1, b)["f"][2]
    rest = "rsBB\tA\t1\tG,\t0\t1\t0.0002,\tA,\tG,\t0\tsnv\t\t1\t2"
    with tempfile.TemporaryDirectory() as td:
        write_bigbed(Path(td) / "d.bb", [("chr1", f3 - 2, f3 - 1, rest), ("chr1", 50, 51, rest.replace("rsBB", "rsFAR"))])
        assert qpb.annotate_rare([g], qpb.bigbed_fetcher(str(Path(td) / "d.bb"), log=quiet), quiet)
    assert b["f_rare"] == [{"rs": "rsBB", "maf": 0.0002, "pos3": 2}]
    _, g = run("PLUSGENE")
    assert not qpb.annotate_rare([g], qpb.bigbed_fetcher("/nonexistent.bb", log=quiet), quiet)
    qpb.finalize_gene(g, qpb.Params())
    a = amp(g, "3")
    assert g["annotated"]["rare_snps"] is False and "f_rare" not in a["pairs"][0]
    assert a["status"] == "OK" and any("not listed" in n for n in a["notes"])


# ---------------------------------------------------------------- repeats
def test_repeat_under_best_primer_is_avoided():
    _, g0 = run("PLUSGENE")
    b0 = amp(g0, "3")["pairs"][0]
    rep = {"start": b0["start"] - 5, "end": b0["start"] + 30, "name": "AluSx", "class": "SINE"}
    _, g = check_gene("PLUSGENE", ucsc=FakeUCSC(repeats=[rep]))
    a = amp(g, "3")
    assert a["tier"] == "clean" and a["pairs"][0]["f_repeat"] == 0 and a["pairs"][0]["r_repeat"] == 0


def test_repeat_only_5prime_allowed_as_fallback():
    # Repeats on both sides of exon 2 leave 40 unique bases around it: less
    # than the shortest amplicon, so a primer must put its 5' part in a repeat.
    reps = [{"start": 7860, "end": 7995, "name": "L1MC", "class": "LINE"},
            {"start": 8036, "end": 8170, "name": "MIRb", "class": "SINE"}]
    _, g = check_gene("PLUSGENE", ucsc=FakeUCSC(repeats=reps))
    a = amp(g, "2")
    assert a["tier"] == "repeat-5p" and a["status"] == "CHECK"
    for b in a["candidates"]:
        f_end = b["start"] + b["f_len"] - 1
        r_3 = b["end"] - b["r_len"] + 1
        assert b["f_repeat"] + b["r_repeat"] > 0 and f_end > 7995 and r_3 < 8036
    assert any("L1MC" in w for w in a["warnings"])


# ---------------------------------------------------------------- homology
def test_segdup_flag():
    sd = {"start": 19000, "end": 21000, "other": "chr9:1000-3000", "identity": 98.7}
    _, g = run("PLUSGENE", ucsc=FakeUCSC(segdups=[sd]))
    a = amp(g, "4")
    assert a["status"] == "CHECK" and any("98.7%" in w for w in a["warnings"])
    assert amp(g, "1")["status"] == "OK"


def fake_ispcr(td, lines):
    mp = Path(td) / "map.json"
    mp.write_text(json.dumps(lines))
    fake = Path(td) / "isPcr"
    fake.write_text(f"""#!{sys.executable}
import json, sys
m = json.load(open({str(mp)!r}))
q, out = sys.argv[2], sys.argv[3]
with open(out, "w") as fh:
    for line in open(q):
        for l in m.get(line.split()[0], []):
            fh.write(l + "\\n")
""")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    return str(fake)


def test_ispcr_off_target_demotes_pair():
    p = qpb.Params()
    _, g = run("PLUSGENE", p)
    a = amp(g, "3")
    first = a["candidates"][0]
    lines = {}
    for ai, x in enumerate(g["amplicons"]):
        for pi, b in enumerate(x["candidates"]):
            pid = f"q0_{ai}_{pi}"
            lines[pid] = [f"chr1\t{b['start'] - 1}\t{b['end']}\t{pid}\t1000\t+"]
            if b is first:
                lines[pid] += [f"chr9\t5000\t5090\t{pid}\t950\t+", f"chr1_KI270706v1_alt\t1\t90\t{pid}\t900\t+"]
    with tempfile.TemporaryDirectory() as td:
        assert qpb.run_ispcr([g], fake_ispcr(td, lines), "genome.2bit", p, log=quiet)
    qpb.finalize_gene(g, p)
    a = amp(g, "3")
    assert (a["pairs"][0]["f_seq"], a["pairs"][0]["r_seq"]) != (first["f_seq"], first["r_seq"])
    assert a["pairs"][0]["ispcr"] == {"checked": True, "on_target": True, "off_target": []}
    demoted = next(b for b in a["candidates"] if b is first)
    assert demoted["ispcr"]["off_target"] == ["chr9:5001-5090 (90 bp)"]  # alt contig ignored
    assert a["status"] == "OK"
    assert qpb.ispcr_text(a["pairs"][0]["ispcr"]) == "specific (1 product)"


def test_ispcr_without_any_specific_pair_is_flagged():
    p = qpb.Params()
    _, g = run("PLUSGENE", p)
    lines = {}
    for ai, x in enumerate(g["amplicons"]):
        for pi, b in enumerate(x["candidates"]):
            pid = f"q0_{ai}_{pi}"
            lines[pid] = [f"chr1\t{b['start'] - 1}\t{b['end']}\t{pid}\t1000\t+"]
            if x["label"] == "1":
                lines[pid].append(f"chr4\t100\t220\t{pid}\t990\t-")
    with tempfile.TemporaryDirectory() as td:
        qpb.run_ispcr([g], fake_ispcr(td, lines), "genome.2bit", p, log=quiet)
    qpb.finalize_gene(g, p)
    a = amp(g, "1")
    assert a["status"] == "CHECK" and any("off-target" in w for w in a["warnings"])
    assert qpb.ispcr_text(a["pairs"][0]["ispcr"]).startswith("2 products")


def test_ispcr_failure_is_reported_not_fatal():
    p = qpb.Params()
    _, g = run("PLUSGENE", p)
    assert qpb.run_ispcr([g], "/nonexistent/isPcr", "x.2bit", p, log=quiet) is False


# ---------------------------------------------------------------- regions
def test_parse_region():
    assert qpb.parse_region("chr7:117,559,590-117,559,800") == ("7", 117559590, 117559800)
    assert qpb.parse_region("X:200-100") == ("X", 100, 200)
    assert qpb.parse_region("chrM:10-20") == ("MT", 10, 20)
    for bad in ("chr7:abc", "7-100", "chr99:1-2", "chr1:1-60000"):
        try:
            qpb.parse_region(bad)
        except ValueError:
            continue
        raise AssertionError(bad)


def test_read_region_list():
    with tempfile.TemporaryDirectory() as td:
        f = Path(td) / "r.txt"
        f.write_text("# comment\nDEL_1 chr1:5000-5300\nchr1:8000-8030  tiny\nchr1:12000-12400\n\n")
        assert qpb.read_region_list(str(f)) == [("DEL_1", "1", 5000, 5300), ("tiny", "1", 8000, 8030),
                                                 ("chr1_12000_12400", "1", 12000, 12400)]
        f.write_text("A chr1:1-100\na chr1:200-300\n")
        try:
            qpb.read_region_list(str(f))
        except ValueError as ex:
            assert "twice" in str(ex)
        else:
            raise AssertionError("duplicate names must be refused")


def test_region_design():
    p = qpb.Params()
    m, g = run_region("MYREGION", "1", 12100, 12400, p)
    assert g["kind"] == "region" and g["selection"] == "custom region" and not g["failures"]
    a = g["amplicons"][0]
    assert a["name"] == "MYREGION_q" and a["label"] == "" and a["placement"] == "exonic"
    for b in a["candidates"]:
        check_pair(m, g, a, b, p)
        assert 12100 <= b["start"] and b["end"] <= 12400
    # a 31-bp region is spanned, like a short exon
    m, g = run_region("SMALL", "1", 8000, 8030, p)
    a = g["amplicons"][0]
    assert a["placement"] == "spanning" and a["pairs"][0]["target_cov"] == 31


# ---------------------------------------------------------------- outputs
def test_outputs(out=Path("test_output")):
    out.mkdir(exist_ok=True)
    p = qpb.Params()
    uc = FakeUCSC(snps=[snp(x, 0.05) for x in range(7880, 8160, 12)],
                  segdups=[{"start": 36000, "end": 37300, "other": "chr5:10-1310", "identity": 99.1}])
    res = [run(s, p, uc)[1] for s in GENES] + [run_region("REG1", "1", 12100, 12400, p, uc)[1]]
    errs = [{"gene": "NOTAGENE", "error": "LookupError: No valid lookup found for symbol NOTAGENE"}]
    qpb.write_excel(res, errs, p, str(out / "test_primers.xlsx"), "GRCh38", False)
    qpb.write_json(res, errs, p, str(out / "data"), "GRCh38", False)
    from openpyxl import load_workbook
    wb = load_workbook(out / "test_primers.xlsx")
    assert wb.sheetnames == ["Primers", "Alternatives", "Amplicons", "Genes", "Problems", "Parameters"]
    ws = wb["Primers"]
    assert ws.max_row - 1 == sum(len(g["amplicons"]) + len(g["failures"]) for g in res)
    head = [c.value for c in ws[1]]
    assert head == qpb.PRIMER_COLS
    rows = [[c.value for c in r] for r in ws.iter_rows(min_row=2)]
    reg = next(r for r in rows if r[0] == "REG1")
    assert reg[1] == "region" and reg[5] == "REG1_qF" and reg[12] == "REG1_qR"
    ex2 = next(r for r in rows if r[0] == "PLUSGENE" and r[1] == "2")
    assert ex2[2] == "CHECK" and ex2[5] == "PLUSGENE_qE2F"
    j = json.loads((out / "data" / "genes" / "PLUSGENE.json").read_text())
    assert "candidates" not in j["amplicons"][0]
    meta = json.loads((out / "data" / "index.json").read_text())
    assert {x["gene"]: x["kind"] for x in meta["genes"]} == {"PLUSGENE": "gene", "MINUSGENE": "gene", "REG1": "region"}
    plus = next(x for x in meta["genes"] if x["gene"] == "PLUSGENE")
    assert (plus["start"], plus["end"]) == (5000, 20600)


def test_cli_end_to_end():
    with tempfile.TemporaryDirectory() as td:
        gl = Path(td) / "genes.txt"
        gl.write_text("PLUSGENE\nMINUSGENE\nNOTAGENE\n# comment\n")
        rg = Path(td) / "regions.txt"
        rg.write_text("REG1 chr1:12100-12400\nPLUSGENE chr1:1-200\n")
        rc_ = qpb.main([str(gl), "--regions", str(rg), "-o", f"{td}/site/x.xlsx",
                        "--json-dir", f"{td}/site/data", "--cache", ""],
                       ensembl=FakeEnsembl(), ucsc=FakeUCSC())
        assert rc_ == 0 and Path(f"{td}/site/x.xlsx").exists()
        meta = json.loads(Path(f"{td}/site/data/index.json").read_text())
        assert meta["rare_snps"] is True
        j = json.loads(Path(f"{td}/site/data/genes/PLUSGENE.json").read_text())
        assert all(p["f_rare"] == [] and p["r_rare"] == [] for a in j["amplicons"] for p in a["pairs"])
        assert [x["gene"] for x in meta["genes"]] == ["PLUSGENE", "MINUSGENE", "REG1"]
        assert sorted(e["gene"] for e in meta["errors"]) == ["NOTAGENE", "PLUSGENE"]  # name clash refused
        # a genome alone (no isPcr) runs the perfect-match scan
        write_2bit(Path(td) / "g.2bit", {"chr1": CHROM})
        assert qpb.main([str(gl), "-o", f"{td}/h.xlsx", "--json-dir", f"{td}/h", "--cache", "",
                         "--genome-2bit", str(Path(td) / "g.2bit")], ensembl=FakeEnsembl(), ucsc=FakeUCSC()) == 0
        meta = json.loads(Path(f"{td}/h/index.json").read_text())
        assert meta["primer_hits"] is True and meta["ispcr"] is False
        j = json.loads(Path(f"{td}/h/genes/MINUSGENE.json").read_text())
        assert all(p["hits"]["checked"] and p["hits"]["f_on_target"] for a in j["amplicons"] for p in a["pairs"])
        # regions alone are enough
        rc_ = qpb.main(["--regions", str(rg), "-o", f"{td}/r.xlsx", "--cache", ""],
                       ensembl=FakeEnsembl(), ucsc=FakeUCSC())
        assert rc_ == 0


def test_mane_track_matches_the_ensembl_model():
    p = qpb.Params()
    pad = p.flank + 20
    mane = qpb.ManeTable(FakeUCSC(), log=quiet)
    assert set(mane.by_symbol) == {"PLUSGENE", "MINUSGENE"}
    for sym in GENES:
        a = mane.model(sym, pad)
        b = qpb.build_model(FakeEnsembl(), sym, None, pad, with_seq=False)
        assert a.strand == b.strand and a.chrom == b.chrom, sym
        assert a.transcript_version == b.transcript_version and a.refseq == b.refseq, sym
        assert a.region_start == b.region_start and a.region_end == b.region_end, sym
        assert [(e.number, e.start, e.end, e.cds_start, e.cds_end) for e in a.exons] == \
               [(e.number, e.start, e.end, e.cds_start, e.cds_end) for e in b.exons], sym
    assert mane.model("NOTAGENE", pad) is None


def test_sequences_are_fetched_in_one_batch():
    p = qpb.Params()
    ens = FakeEnsembl()
    mane = qpb.ManeTable(FakeUCSC(), log=quiet)
    models = [mane.model(sym, p.flank + 20) for sym in GENES] + [qpb.region_model("R", "1", 100, 400, 50)]
    logged = []
    qpb.fetch_sequences(ens, models, batch=50, log=logged.append)
    assert ens.posts == 1 and not [x for x in logged if "warning" in x], logged
    for m in models:
        assert m.seq == ens.sequence(m.chrom, m.region_start, m.region_end, m.strand)


def test_batch_failure_falls_back_to_single_requests():
    class Broken(FakeEnsembl):
        def sequences(self, regions):
            raise RuntimeError("batch endpoint down")
    mane = qpb.ManeTable(FakeUCSC(), log=quiet)
    models = [mane.model(sym, 120) for sym in GENES]
    qpb.fetch_sequences(Broken(), models, batch=50, log=quiet)
    assert all(m.seq for m in models)


def test_ucsc_tm_matches_what_hgpcr_prints():
    """Values UCSC in-silico PCR printed for a POLG pair (pinned in
    exonprimer-batch too)."""
    assert qpb.tm_ucsc("CCACACCTGACCTGTAGCTG") == 59.3
    assert qpb.tm_ucsc("GCAAAGGCAACAGAGACACG") == 62.0


def test_tm_settings_reach_primer3():
    import primer3
    for p in (qpb.Params(), qpb.Params(tm_formula="santalucia", salt_div=1.5, dntp=0.6, dna_conc=50)):
        _, gg = run("PLUSGENE", p)
        for b in amp(gg, "3")["pairs"]:
            assert b["f_tm"] == round(primer3.calc_tm(b["f_seq"], **p.tm_args()), 1), p.tm_formula
    assert qpb.salt_params(None, "santalucia") == dict(salt_mono=50.0, salt_div=1.5, dntp=0.6, dna_conc=50.0)
    assert qpb.salt_params(None, "primer-express")["dna_conc"] == 4.8


def test_structure_checks():
    """Hairpins and dimers are refused as Primer3 refuses them (Tm of the
    structure above 47 C), in a PCR buffer."""
    assert qpb.pair_ok("TGAAGCTCTTCGGCATGGAT", "ACGAAGTCCATGAGCAGCAT")
    assert not qpb.oligo_ok("GCGCGCATATATGCGCGC")                            # hairpin / self-dimer
    assert not qpb.pair_ok("TGAAGCTCTTCGGCATGGAT", "AGCATCCATGCCGAAGAG")     # 3' ends pair
    for sym in GENES:
        _, g = run(sym)
        assert all(qpb.pair_ok(b["f_seq"], b["r_seq"]) for a in g["amplicons"] for b in a["candidates"])


def test_no_run_of_four_g():
    p = qpb.Params()
    for sym in GENES:
        _, g = run(sym, p)
        for a in g["amplicons"]:
            for b in a["candidates"]:
                assert "GGGG" not in b["f_seq"] and "GGGG" not in b["r_seq"]


def test_penalty_cut_off_is_flagged():
    _, g = run("PLUSGENE", qpb.Params(penalty_max=0))
    a = amp(g, "3")
    assert a["status"] == "CHECK" and any("Primer Express penalty" in w for w in a["warnings"])
    _, g = run("PLUSGENE")
    assert not any("Primer Express penalty" in w for w in amp(g, "3")["warnings"])


def test_noncoding_transcript_is_refused_clearly():
    class NonCoding(FakeEnsembl):
        def gene(self, sym):
            g = super().gene(sym)
            for t in g["Transcript"]:
                t.pop("Translation")
            return g
    try:
        qpb.build_model(NonCoding(), "PLUSGENE", None, 100, with_seq=False)
    except LookupError as ex:
        assert "protein-coding" in str(ex)
    else:
        raise AssertionError("a gene with no coding transcript must be refused")


def test_merge_parts():
    """CI designs genes in chunks and the custom regions in a job of their
    own; merge_parts must stitch them into one site and one workbook."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import merge_parts
    assert merge_parts.SEQ_COLS == qpb.SEQ_COLS, "sequence columns must match the single-run writer"
    p = qpb.Params()
    with tempfile.TemporaryDirectory() as td:
        parts = Path(td) / "parts"
        for name, res in (("000", [run("PLUSGENE", p)[1]]), ("001", [run("MINUSGENE", p)[1]]),
                          ("regions", [run_region("REG1", "1", 12100, 12400, p)[1]])):
            qpb.write_excel(res, [], p, str(parts / name / "part.xlsx"), "GRCh38", True)
            qpb.write_json(res, [], p, str(parts / name / "data"), "GRCh38", True)
        site = Path(td) / "site"
        old = sys.argv
        sys.argv = ["merge_parts.py", str(parts), str(site)]
        try:
            merge_parts.main()
        finally:
            sys.argv = old
        meta = json.loads((site / "data" / "index.json").read_text())
        assert [g["gene"] for g in meta["genes"]] == ["MINUSGENE", "PLUSGENE", "REG1"], "genes first, then regions"
        assert meta["ispcr"] is True and all("start" in g for g in meta["genes"])
        assert sorted(f.name for f in (site / "data" / "genes").iterdir()) == ["MINUSGENE.json", "PLUSGENE.json", "REG1.json"]
        from openpyxl import load_workbook
        wb = load_workbook(site / "qpcr_primers.xlsx", read_only=True)
        assert wb.sheetnames == ["Primers", "Alternatives", "Amplicons", "Genes", "Problems", "Parameters"]
        assert sum(1 for _ in wb["Primers"].iter_rows()) == 1 + 4 + 4 + 1


def test_compare_primer_express():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import compare_primer_express as cpe
    import primer3
    p = qpb.Params()
    F, R = "TGAAGCTCTTCGGCATGGAT", "ACGAAGTCCATGAGCAGCAT"
    tf, tr = (round(primer3.calc_tm(x, **p.tm_args())) for x in (F, R))
    with tempfile.TemporaryDirectory() as td:
        # a Primer Express export, with a probe and a stray space in a sequence
        exp = Path(td) / "x_Primers.TXT"
        head = "Start\tLength\tTm\t%GC\tPrimer\t" * 3 + "Length\tTm\t%GC\tTa\tPenalty"
        row = (f"10\t20\t{tf}\t50\t{F[:9]} {F[9:]}\t31\t16\t70\t60\tCCACCTTCCAAGTGAA\t"
               f"60\t20\t{tr}\t50\t{R}\t55\t80\t52\t60\t25.0")
        exp.write_text(head + "\r\n" + row + "\r\n", encoding="utf-8")
        primers, sets = cpe.read_file(str(exp))
        assert primers == {F: tf, R: tr}
        assert sets == [{"F": F, "R": R, "product": 55, "penalty": 25.0}]
        assert p.penalty(55, 20, 20) == 25
        assert cpe.main([str(exp)]) == 0
        # the plain list
        tsv = Path(td) / "pe.tsv"
        tsv.write_text("Name\tSequence\tTm\nA_F\tCCACACCTGACCTGTAGCTG\t59,0\nB_F\tGGGGCCCCGGGGCCCCGGGC\n")
        primers, sets = cpe.read_file(str(tsv))
        assert primers == {"CCACACCTGACCTGTAGCTG": 59.0, "GGGGCCCCGGGGCCCCGGGC": None} and sets == []
        c = cpe.check("GGGGCCCCGGGGCCCCGGGC", p)
        assert not c["rules"]["3'G/C"] and not c["rules"]["run"] and not c["rules"]["GC"]
        assert cpe.main([str(tsv)]) == 0


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
