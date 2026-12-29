#!/usr/bin/env python3
"""Regression suite: every case raised while this script was built.

Run with `python3 test_mnv_trio.py`. Each case states what must happen, so a change
that breaks one is named rather than noticed later. The toy coding sequence is short
enough that every expected answer can be worked out by hand.

    ATG GCA TTC GGT AAC CCG TTA AGA GAG TAA
     1   2   3   4   5   6   7   8   9   10
"""

import sys

import pandas as pd

import mnv_trio as M

TOY = "ATGGCATTCGGTAACCCGTTAAGAGAGTAA"
PROBAND, PARENTS = "CHILD", ["DAD", "MUM"]

HAP0 = ("1|0", "1|0", "0|0")        # haplotype 0, transmitted by DAD
HAP1 = ("0|1", "0|0", "0|1")        # haplotype 1, transmitted by MUM


class Stub:
    """Stands in for Ensembl: one known coding sequence."""

    def __init__(self, sequence=TOY):
        self.sequence = sequence

    def fetch(self, transcript):
        return self.sequence

    def why(self, transcript):
        return "stub"


def table(gene, items, chrom="chr1", positions=None):
    out = []
    for n, item in enumerate(items):
        row = {"SYMBOL": gene, "CHROM": chrom,
               "POS": positions[n] if positions else 1000 + n,
               "REF": "N", "ALT": "N", "Feature": "ENSTTOY",
               "HGVSc": "ENSTTOY:" + item[0],
               PROBAND: item[1], "DAD": item[2], "MUM": item[3]}
        if len(item) > 4:
            row["PS"] = item[4]
        out.append(row)
    return pd.DataFrame(out)


def analyse(gene, items, chrom="chr1", phase_set=None, parents=PARENTS,
            sequence=TOY, positions=None):
    frame = table(gene, items, chrom, positions)
    rows = [row for _, row in frame.iterrows()]
    return M.analyse_transcript("ENSTTOY", rows, PROBAND, parents, phase_set,
                                Stub(sequence))


def codon_rows(results):
    return [r for r in results if r["patient_codon"]]


def refused(results):
    return [r for r in results if r["effect"] == "not reconstructed"]


# --------------------------------------------------------------------- cases

CASES = []


def case(name):
    def register(check):
        CASES.append((name, check))
        return check
    return register


# --- the sequence arithmetic -------------------------------------------------

@case("sequence: a substitution")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4G>A"))])
    assert not bad and seq == TOY[:3] + "A" + TOY[4:], seq


@case("sequence: deletion of a whole codon")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4_6del"))])
    assert not bad and seq == TOY[:3] + TOY[6:], seq


@case("sequence: deletion off a codon boundary")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.5_7del"))])
    assert not bad and seq == TOY[:4] + TOY[7:], seq


@case("sequence: insertion")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4_5insTTT"))])
    assert not bad and seq == TOY[:4] + "TTT" + TOY[4:], seq


@case("sequence: duplication of one base")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4dup"))])
    assert not bad and seq == TOY[:4] + TOY[3] + TOY[4:], seq


@case("sequence: duplication of a codon")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4_6dup"))])
    assert not bad and seq == TOY[:6] + TOY[3:6] + TOY[6:], seq


@case("sequence: delins")
def _():
    seq, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4_6delinsTT"))])
    assert not bad and seq == TOY[:3] + "TT" + TOY[6:], seq


@case("sequence: an intronic change is not a CDS change")
def _():
    for text in ["c.2278-914dup", "c.363+532del", "c.*12A>G", "c.-5G>T", "n.100A>G"]:
        assert M.parse_cds_change(text) is None, text


@case("sequence: overlapping changes are refused")
def _():
    changes = [({}, M.parse_cds_change(h)) for h in ["c.4_6del", "c.5C>T"]]
    _, _, bad = M.build_haplotype(TOY, sorted(changes, key=lambda c: c[1]["start"]))
    assert bad and "overlap" in bad, bad


@case("sequence: a position past the end is refused")
def _():
    _, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.40G>A"))])
    assert bad and "past the end" in bad, bad


@case("sequence: a wrong reference base is refused")
def _():
    _, _, bad = M.build_haplotype(TOY, [({}, M.parse_cds_change("c.4A>T"))])
    assert bad and "does not match the annotation" in bad, bad


@case("sequence: an insertion and a substitution at the same position")
def _():
    # The insertion's span is empty and ends at start - 1, so it must be applied
    # first. Sorted by start alone the order came from the order of the rows, and
    # applying the substitution first consumed the base the insertion needed, which
    # came back as a spurious overlap: the same data in a different row order gave
    # either a reconstruction or a refusal.
    want = TOY[:4] + "TTT" + "T" + TOY[5:]
    for order in (["c.4_5insTTT", "c.5C>T"], ["c.5C>T", "c.4_5insTTT"]):
        changes = sorted([({}, M.parse_cds_change(h)) for h in order],
                         key=lambda c: (c[1]["start"], c[1]["end"]))
        seq, _, bad = M.build_haplotype(TOY, changes)
        assert not bad, (order, bad)
        assert seq == want, (order, seq)


@case("sequence: adjacent changes that do not overlap are applied")
def _():
    pairs = [
        (["c.4_6del", "c.6_7insGGG"], TOY[:3] + "GGG" + TOY[6:]),
        (["c.4_6del", "c.7T>A"], TOY[:3] + "A" + TOY[7:]),
        (["c.4_6del", "c.7_9del"], TOY[:3] + TOY[9:]),
        (["c.4_6dup", "c.7T>A"], TOY[:6] + TOY[3:6] + "A" + TOY[7:]),
    ]
    for order, want in pairs:
        changes = sorted([({}, M.parse_cds_change(h)) for h in order],
                         key=lambda c: (c[1]["start"], c[1]["end"]))
        seq, _, bad = M.build_haplotype(TOY, changes)
        assert not bad, (order, bad)
        assert seq == want, (order, seq, want)


@case("sequence: two insertions at one point are refused")
def _():
    changes = sorted([({}, M.parse_cds_change(h))
                      for h in ["c.4_5insTT", "c.4_5insGG"]],
                     key=lambda c: (c[1]["start"], c[1]["end"]))
    _, _, bad = M.build_haplotype(TOY, changes)
    assert bad and "same point" in bad, bad


# --- the genetic code --------------------------------------------------------

@case("code: the mitochondrial table differs in four codons")
def _():
    differ = {c for c in M.CODON_TABLE if M.CODON_TABLE[c] != M.MITO_TABLE[c]}
    assert differ == {"AGA", "AGG", "ATA", "TGA"}, differ
    assert M.MITO_TABLE["TGA"] == "W" and M.MITO_TABLE["AGA"] == "*"


@case("code: chrM uses the mitochondrial table, chr1 the standard one")
def _():
    assert M.genetic_code("chrM") is M.MITO_TABLE
    assert M.genetic_code("MT") is M.MITO_TABLE
    assert M.genetic_code("chr1") is M.CODON_TABLE


# --- phase -------------------------------------------------------------------

@case("phase: a haploid call is one haplotype")
def _():
    assert M.alt_haplotypes("1") == {0}
    assert M.alt_haplotypes("0") == set()
    assert M.alt_haplotypes("1/0") is None


@case("phase: a multi-allelic genotype is recognised")
def _():
    assert M.is_multiallelic("1|2") and M.is_multiallelic("2/1")
    assert not M.is_multiallelic("1|1") and not M.is_multiallelic("1|0")


# --- codons shared by substitutions ------------------------------------------

@case("two substitutions in one codon, in cis")
def _():
    rows = codon_rows(analyse("A", [("c.4G>A",) + HAP0, ("c.5C>T",) + HAP0]))
    assert len(rows) == 1
    r = rows[0]
    assert (r["ref_codon"], r["patient_codon"]) == ("GCA", "ATA"), r
    assert r["aa_patient"] == "Ile" and r["annotation_changes"]
    assert r["aa_reported_separately"] == "Thr; Val"


@case("two substitutions in trans are not merged")
def _():
    assert codon_rows(analyse("B", [("c.4G>A",) + HAP0, ("c.5C>T",) + HAP1])) == []


@case("three substitutions in one codon")
def _():
    rows = codon_rows(analyse("C", [("c.4G>A",) + HAP0, ("c.5C>T",) + HAP0,
                                    ("c.6A>T",) + HAP0]))
    assert len(rows) == 1 and rows[0]["patient_codon"] == "ATT", rows
    assert rows[0]["aa_reported_separately"] == "Thr; Val; Ala"


@case("a homozygous variant beside a heterozygous one")
def _():
    rows = codon_rows(analyse("D", [("c.4G>A", "1|1", "1|0", "1|0"),
                                    ("c.5C>T",) + HAP0]))
    # haplotype 0 carries both; haplotype 1 carries the homozygous one alone, which
    # annotation reports correctly, so only one row is expected
    assert len(rows) == 1 and rows[0]["patient_codon"] == "ATA", rows
    assert rows[0]["haplotype"] == "haplotype 0"


@case("three substitutions split two-and-one between the haplotypes")
def _():
    rows = codon_rows(analyse("E", [("c.4G>A",) + HAP0, ("c.5C>T",) + HAP0,
                                    ("c.6A>T",) + HAP1]))
    assert len(rows) == 1, rows
    assert rows[0]["haplotype"] == "haplotype 0"
    assert rows[0]["patient_codon"] == "ATA", rows


# --- codons moved by an indel -------------------------------------------------

@case("an in-frame deletion fuses two reference codons")
def _():
    rows = codon_rows(analyse("F", [("c.4G>A",) + HAP0, ("c.5_7delCAT",) + HAP0,
                                    ("c.8T>A",) + HAP0]))
    assert len(rows) == 1, rows
    r = rows[0]
    # survivors: G of codon 2 and TC of codon 3, with c.4 G>A and c.8 T>A applied
    assert r["patient_codon"] == "AAC" and r["aa_patient"] == "Asn", r
    assert r["reference_codon_number"] == "2+3", r
    assert r["annotation_changes"] and "fused" in r["note"]


@case("an in-frame insertion splits a reference codon")
def _():
    rows = codon_rows(analyse("G", [("c.4G>A",) + HAP0, ("c.4_5insTTT",) + HAP0,
                                    ("c.6A>T",) + HAP0]))
    # the two substitutions end up in different codons of the patient; both are
    # reported, because the insertion makes annotation wrong for each of them
    assert len(rows) == 2, rows
    assert [r["patient_codon"] for r in rows] == ["ATT", "TCT"], rows
    assert all(r["annotation_changes"] for r in rows)


@case("two frameshifts that cancel restore the frame")
def _():
    rows = codon_rows(analyse("H", [("c.4delG",) + HAP0, ("c.6A>T",) + HAP0,
                                    ("c.7_8insC",) + HAP0, ("c.13A>G",) + HAP0]))
    # the stretch between them is read in a shifted frame, so the substitution in it
    # must still be reported; nothing downstream is flagged
    assert len(rows) == 1, rows
    assert rows[0]["patient_codon"] == "CTT", rows
    assert rows[0]["annotation_changes"]
    assert "restored by another" in rows[0]["note"], rows[0]["note"]


@case("a frameshift with a substitution below it is reported")
def _():
    results = analyse("I", [("c.4delG",) + HAP0, ("c.6A>T",) + HAP0,
                            ("c.13A>G",) + HAP0])
    shifts = [r for r in results if str(r["effect"]).startswith("frameshift")]
    assert len(shifts) == 1 and shifts[0]["annotation_changes"], results
    assert "sit below the shift" in shifts[0]["note"]


@case("a frameshift with no substitution below it is not reported")
def _():
    assert analyse("J", [("c.4delG",) + HAP0]) == []


@case("a lone in-frame deletion is left to the annotation")
def _():
    assert analyse("K", [("c.4_6delGCA",) + HAP0]) == []


@case("a lone in-frame duplication is left to the annotation")
def _():
    assert analyse("L", [("c.4_6dup",) + HAP0]) == []


# --- things that must be refused rather than guessed --------------------------

@case("a multi-allelic site is refused")
def _():
    out = refused(analyse("M", [("c.4G>A", "1|2", "1|0", "0|2"), ("c.5C>T",) + HAP0]))
    assert len(out) == 1 and "second ALT" in out[0]["note"], out


@case("variants in different phase sets are refused")
def _():
    out = refused(analyse("N", [("c.4G>A", "1|0", "1|0", "0|0", "12345"),
                                ("c.5C>T", "1|0", "1|0", "0|0", "99999")],
                          phase_set="PS"))
    assert len(out) == 1 and "phase sets" in out[0]["note"], out


@case("variants in one phase set are resolved")
def _():
    rows = codon_rows(analyse("O", [("c.4G>A", "1|0", "1|0", "0|0", "12345"),
                                    ("c.5C>T", "1|0", "1|0", "0|0", "12345")],
                              phase_set="PS"))
    assert len(rows) == 1 and rows[0]["patient_codon"] == "ATA", rows


@case("unphased genotypes are resolved from inheritance")
def _():
    rows = codon_rows(analyse("P", [("c.4G>A", "1/0", "1/0", "0/0"),
                                    ("c.5C>T", "1/0", "1/0", "0/0")]))
    assert len(rows) == 1 and rows[0]["phase_source"] == "inheritance", rows
    assert rows[0]["haplotype"] == "from DAD"


@case("inheritance cannot decide when both parents carry both")
def _():
    out = refused(analyse("Q", [("c.4G>A", "1/0", "1/0", "1/0"),
                                ("c.5C>T", "1/0", "1/0", "1/0")]))
    assert len(out) == 1 and "inheritance" in out[0]["note"], out


@case("unphased with no parents is refused")
def _():
    out = refused(analyse("R", [("c.4G>A", "1/0", "1/0", "0/0"),
                                ("c.5C>T", "1/0", "1/0", "0/0")], parents=None))
    assert len(out) == 1 and "not phased" in out[0]["note"], out


@case("a sequence that disagrees with the annotation is refused")
def _():
    out = refused(analyse("S", [("c.4A>T",) + HAP0, ("c.5C>T",) + HAP0]))
    assert len(out) == 1 and "does not match the annotation" in out[0]["note"], out


@case("a transcript whose sequence cannot be fetched is refused")
def _():
    class Missing(Stub):
        def fetch(self, transcript):
            return None

        def why(self, transcript):
            return "HTTP 404 from Ensembl"

    frame = table("T", [("c.4G>A",) + HAP0, ("c.5C>T",) + HAP0])
    out = refused(M.analyse_transcript("ENSTTOY", [r for _, r in frame.iterrows()],
                                       PROBAND, PARENTS, None, Missing()))
    assert len(out) == 1 and "404" in out[0]["note"], out


# --- contig-specific behaviour ------------------------------------------------

@case("a mitochondrial codon is translated with the mitochondrial code")
def _():
    rows = codon_rows(analyse("MT-ND1", [("c.4G>T",) + HAP0, ("c.5C>G",) + HAP0],
                              chrom="chrM"))
    assert len(rows) == 1 and rows[0]["patient_codon"] == "TGA", rows
    assert rows[0]["aa_patient"] == "Trp" and rows[0]["effect"] == "missense", rows


@case("the same codon on a nuclear contig is a stop")
def _():
    rows = codon_rows(analyse("NUC", [("c.4G>T",) + HAP0, ("c.5C>G",) + HAP0]))
    assert rows[0]["aa_patient"] == "Ter" and rows[0]["effect"] == "stop gained", rows


@case("a selenoprotein stop verdict is flagged")
def _():
    rows = codon_rows(analyse("GPX1", [("c.4G>T",) + HAP0, ("c.5C>G",) + HAP0]))
    assert "selenocysteine" in rows[0]["note"], rows[0]["note"]


@case("a haploid call gives one haplotype in cis")
def _():
    rows = codon_rows(analyse("U", [("c.4G>A", "1", "0", "0"),
                                    ("c.5C>T", "1", "0", "0")]))
    assert len(rows) == 1 and rows[0]["patient_codon"] == "ATA", rows


# --- table handling -----------------------------------------------------------

@case("the same variant on two rows is collapsed, not read as a second allele")
def _():
    frame = table("V", [("c.4G>A",) + HAP0, ("c.4G>A",) + HAP0, ("c.5C>T",) + HAP0],
                  positions=[1000, 1000, 1001])
    rows = codon_rows(M.find_codons(frame, PROBAND, PARENTS, Stub()).to_dict("records"))
    assert len(rows) == 1 and rows[0]["patient_codon"] == "ATA", rows


@case("a transcript whose changes cannot meet is not fetched")
def _():
    frame = table("W", [("c.4G>A",) + HAP0, ("c.400G>A",) + HAP0])
    _, wanted = M.candidate_transcripts(frame, PROBAND)
    assert wanted == [], wanted


@case("a transcript with an indel is always fetched")
def _():
    frame = table("X", [("c.4_6del",) + HAP0, ("c.400G>A",) + HAP0])
    _, wanted = M.candidate_transcripts(frame, PROBAND)
    assert wanted == ["ENSTTOY"], wanted


# --- property tests against an independent implementation ---------------------
#
# The two places most easily got wrong are not covered well by hand-picked cases: the
# cursor must not consume a reference base for an insertion, whose span is empty, and a
# deletion's landing index must point at the first base after the deleted span. Both are
# checked here by generating many random change sets and rebuilding the sequence a
# second time with plain right-to-left slicing — a different algorithm, with no cursor
# and no running shift.

import random  # noqa: E402

_BASES = "ACGT"


def _other(base):
    return random.choice([b for b in _BASES if b != base])


def _random_changes(cds, count):
    """Non-overlapping changes, spans separated by a gap, so that applying them right
    to left with plain slicing cannot disturb one another."""
    spots, position = [], 4
    while len(spots) < count and position < len(cds) - 8:
        span = random.choice([1, 1, 2, 3])
        spots.append((position, position + span - 1))
        position += span + random.randint(2, 5)
    out = []
    for start, end in spots:
        kind = random.choice(["sub", "sub", "sub", "del", "ins", "dup"])
        if kind == "sub":
            out.append(("c.%d%s>%s" % (start, cds[start - 1], _other(cds[start - 1])),
                        "sub", start, start, None))
        elif kind == "del":
            text = ("c.%d_%ddel%s" % (start, end, cds[start - 1:end]) if end > start
                    else "c.%ddel%s" % (start, cds[start - 1]))
            out.append((text, "del", start, end, None))
        elif kind == "ins":
            bases = "".join(random.choice(_BASES) for _ in range(random.randint(1, 3)))
            out.append(("c.%d_%dins%s" % (end, end + 1, bases), "ins", end, end, bases))
        else:
            text = "c.%d_%ddup" % (start, end) if end > start else "c.%ddup" % start
            out.append((text, "dup", start, end, None))
    return out


def _independent(cds, changes):
    """Rebuild by plain slicing, right to left: no cursor, no running shift."""
    out = cds
    for text, kind, start, end, bases in sorted(changes, key=lambda c: -c[2]):
        if kind == "sub":
            out = out[:start - 1] + text.split(">")[-1] + out[start:]
        elif kind == "del":
            out = out[:start - 1] + out[end:]
        elif kind == "ins":
            out = out[:end] + bases + out[end:]
        else:
            out = out[:end] + cds[start - 1:end] + out[end:]
    return out


@case("property: the rebuilt sequence matches a right-to-left rebuild")
def _():
    random.seed(20261229)
    trials = 0
    for _ in range(2000):
        cds = "".join(random.choice(_BASES)
                      for _ in range(random.randrange(10, 31) * 3))
        changes = _random_changes(cds, random.randint(2, 6))
        if len(changes) < 2:
            continue
        trials += 1
        parsed = sorted([({"HGVSc": text}, M.parse_cds_change(text))
                         for text, *_ in changes],
                        key=lambda c: (c[1]["start"], c[1]["end"]))
        built, landings, bad = M.build_haplotype(cds, parsed)
        assert not bad, (cds, [t for t, *_ in changes], bad)
        assert built == _independent(cds, changes), (cds, [t for t, *_ in changes],
                                                     built)
        for item, (_, change) in zip(landings, parsed):
            index = item["hap_index"]
            if change["kind"] == "sub":
                assert built[index] == change["new"], (item["row"]["HGVSc"], index)
            elif change["new"]:
                assert built[index:index + len(change["new"])] == change["new"], \
                    (item["row"]["HGVSc"], index)
    assert trials > 1500, trials


@case("property: a reported codon is really at that index in the patient's sequence")
def _():
    random.seed(314159)
    checked = 0
    for _ in range(2000):
        cds = "".join(random.choice(_BASES)
                      for _ in range(random.randrange(10, 31) * 3))
        changes = _random_changes(cds, random.randint(2, 5))
        if len(changes) < 2:
            continue
        rows = [pd.Series({"SYMBOL": "T", "CHROM": "chr1", "POS": 1000 + n,
                           "REF": "N", "ALT": "N", "Feature": "ENSTTOY",
                           "HGVSc": "ENSTTOY:" + text, PROBAND: "1|0",
                           "DAD": "1|0", "MUM": "0|0"})
                for n, (text, *_) in enumerate(changes)]
        results = M.analyse_transcript("ENSTTOY", rows, PROBAND, PARENTS, None,
                                       Stub(cds))
        patient = _independent(cds, changes)
        for r in results:
            if not r["patient_codon"] or "+" in str(r["patient_codon"]):
                continue
            index = int(r["codon"]) - 1
            actual = patient[index * 3:index * 3 + 3]
            checked += 1
            assert r["patient_codon"] == actual, (r["codon"], r["patient_codon"], actual)
            assert r["aa_patient"] == M.aa3(M.CODON_TABLE.get(actual, "?")), \
                (actual, r["aa_patient"])
    assert checked > 50, checked


# --- targeted generators ------------------------------------------------------
#
# Uniformly random change sets almost never produce the configurations that matter: of
# 2,000 random trials above, only about 126 yield a codon worth reporting at all. These
# generators construct each hard configuration deliberately and in bulk, and check both
# halves of the claim — that a reported row is right, and that a row exists exactly when
# the script's own rule says it should. A missing row is the failure that earlier
# versions kept making, and only the second half catches it.


def _rand_cds(codons):
    return "".join(random.choice(_BASES) for _ in range(codons * 3))


def _reference_codon(cds, position):
    index = (position - 1) // 3
    return cds[index * 3:index * 3 + 3]


def _predicted(cds, position, alt, code=None):
    """What annotation reports for one substitution on its own."""
    codon = list(_reference_codon(cds, position))
    codon[(position - 1) % 3] = alt
    return (code or M.CODON_TABLE).get("".join(codon), "?")


def _analyse_raw(cds, records, chrom="chr1", gene="G"):
    rows = [pd.Series({"SYMBOL": gene, "CHROM": chrom, "POS": 1000 + n, "REF": "N",
                       "ALT": "N", "Feature": "ENSTTOY", "HGVSc": "ENSTTOY:" + rec[0],
                       PROBAND: rec[1], "DAD": rec[2], "MUM": rec[3]})
            for n, rec in enumerate(records)]
    return M.analyse_transcript("ENSTTOY", rows, PROBAND, PARENTS, None, Stub(cds))


def _apply(cds, ops):
    """Right-to-left rebuild; ops are (kind, start, end, bases)."""
    out = cds
    for kind, start, end, bases in sorted(ops, key=lambda o: -o[1]):
        if kind == "sub":
            out = out[:start - 1] + bases + out[start:]
        elif kind == "del":
            out = out[:start - 1] + out[end:]
        elif kind == "ins":
            out = out[:end] + bases + out[end:]
    return out


@case("generated: an in-frame deletion fuses two codons, every offset and length")
def _():
    random.seed(1)
    for _ in range(200):
        codons = random.randint(14, 30)
        cds = _rand_cds(codons)
        offset = random.choice([1, 2])
        length = random.choice([3, 6, 9])
        first = random.randint(2, codons - length // 3 - 3)
        start = 3 * (first - 1) + offset + 1
        second = first + length // 3
        left = 3 * (first - 1) + random.choice(range(0, offset)) + 1
        right = 3 * (second - 1) + random.choice(range(offset, 3)) + 1
        alt_left, alt_right = _other(cds[left - 1]), _other(cds[right - 1])
        records = [
            ("c.%d%s>%s" % (left, cds[left - 1], alt_left), "1|0", "1|0", "0|1"),
            ("c.%d_%ddel%s" % (start, start + length - 1,
                               cds[start - 1:start + length - 1]), "1|0", "1|0", "0|1"),
            ("c.%d%s>%s" % (right, cds[right - 1], alt_right), "1|0", "1|0", "0|1"),
        ]
        patient = _apply(cds, [("sub", left, left, alt_left),
                               ("del", start, start + length - 1, None),
                               ("sub", right, right, alt_right)])
        rows = [r for r in _analyse_raw(cds, records) if r["patient_codon"]]
        fused = [r for r in rows if "+" in str(r["reference_codon_number"])]
        assert len(fused) == 1, (offset, length, first, rows)
        got = fused[0]
        assert got["reference_codon_number"] == "%d+%d" % (first, second), got
        index = int(got["codon"]) - 1
        assert got["patient_codon"] == patient[index * 3:index * 3 + 3], got


@case("generated: an in-frame insertion splits a codon, every offset")
def _():
    random.seed(2)
    for _ in range(200):
        codons = random.randint(14, 30)
        cds = _rand_cds(codons)
        offset = random.choice([1, 2])
        which = random.randint(2, codons - 5)
        after = 3 * (which - 1) + offset
        bases = "".join(random.choice(_BASES) for _ in range(random.choice([3, 6])))
        left = 3 * (which - 1) + random.choice(range(0, offset)) + 1
        right = 3 * (which - 1) + random.choice(range(offset, 3)) + 1
        alt_left, alt_right = _other(cds[left - 1]), _other(cds[right - 1])
        records = [
            ("c.%d%s>%s" % (left, cds[left - 1], alt_left), "1|0", "1|0", "0|1"),
            ("c.%d_%dins%s" % (after, after + 1, bases), "1|0", "1|0", "0|1"),
            ("c.%d%s>%s" % (right, cds[right - 1], alt_right), "1|0", "1|0", "0|1"),
        ]
        patient = _apply(cds, [("sub", left, left, alt_left),
                               ("ins", after, after, bases),
                               ("sub", right, right, alt_right)])
        rows = [r for r in _analyse_raw(cds, records) if r["patient_codon"]]
        landed_left = left - 1
        landed_right = (right - 1) + len(bases)
        # the whole point: the two substitutions end up in different codons
        assert landed_left // 3 != landed_right // 3, (offset, which)
        for position, alt, landed in ((left, alt_left, landed_left),
                                      (right, alt_right, landed_right)):
            codon = patient[(landed // 3) * 3:(landed // 3) * 3 + 3]
            here = [r for r in rows if int(r["codon"]) - 1 == landed // 3]
            if M.CODON_TABLE.get(codon, "?") != _predicted(cds, position, alt):
                assert here, ("missing row", position, codon)
            if here:
                assert here[0]["patient_codon"] == codon, (here[0], codon)


@case("generated: two frameshifts that cancel, substitution in the stretch")
def _():
    random.seed(3)
    done = 0
    for _ in range(300):
        codons = random.randint(16, 30)
        cds = _rand_cds(codons)
        length = random.choice([1, 2])
        start = random.randint(7, 3 * codons - 40)
        insert_at = start + length + random.randint(2, 6)
        middle = start + length + 1
        if middle >= insert_at:
            continue
        done += 1
        bases = "".join(random.choice(_BASES) for _ in range(length))
        alt = _other(cds[middle - 1])
        deletion = ("c.%d_%ddel%s" % (start, start + length - 1,
                                      cds[start - 1:start + length - 1])
                    if length > 1 else "c.%ddel%s" % (start, cds[start - 1]))
        records = [(deletion, "1|0", "1|0", "0|1"),
                   ("c.%d%s>%s" % (middle, cds[middle - 1], alt), "1|0", "1|0", "0|1"),
                   ("c.%d_%dins%s" % (insert_at, insert_at + 1, bases),
                    "1|0", "1|0", "0|1")]
        patient = _apply(cds, [("del", start, start + length - 1, None),
                               ("sub", middle, middle, alt),
                               ("ins", insert_at, insert_at, bases)])
        assert len(patient) == len(cds), (length, start)
        rows = [r for r in _analyse_raw(cds, records) if r["patient_codon"]]
        landed = (middle - 1) - length
        codon = patient[(landed // 3) * 3:(landed // 3) * 3 + 3]
        here = [r for r in rows if int(r["codon"]) - 1 == landed // 3]
        if M.CODON_TABLE.get(codon, "?") != _predicted(cds, middle, alt):
            assert here, ("missing row", length, start, middle)
        if here:
            assert here[0]["patient_codon"] == codon, (here[0], codon)
    assert done > 200, done


@case("generated: two and three substitutions in one codon, every combination")
def _():
    random.seed(10)
    for _ in range(300):
        codons = random.randint(10, 30)
        cds = _rand_cds(codons)
        which = random.randint(2, codons - 1)
        offsets = sorted(random.sample([0, 1, 2], random.choice([2, 2, 3])))
        positions = [3 * (which - 1) + o + 1 for o in offsets]
        alts = [_other(cds[p - 1]) for p in positions]
        want = list(cds[(which - 1) * 3:(which - 1) * 3 + 3])
        for offset, alt in zip(offsets, alts):
            want[offset] = alt
        want = "".join(want)
        records = [("c.%d%s>%s" % (p, cds[p - 1], a), "1|0", "1|0", "0|1")
                   for p, a in zip(positions, alts)]
        rows = [r for r in _analyse_raw(cds, records) if r["patient_codon"]]
        assert len(rows) == 1, (which, offsets, rows)
        assert rows[0]["patient_codon"] == want and int(rows[0]["codon"]) == which, rows
        reported = rows[0]["aa_reported_separately"].split("; ")
        assert len(reported) == len(offsets), rows
        assert rows[0]["annotation_changes"] == all(
            M.aa3(M.CODON_TABLE.get(want, "?")) != r for r in reported), rows


@case("generated: a homozygous variant beside a heterozygous one")
def _():
    random.seed(11)
    for _ in range(200):
        codons = random.randint(10, 30)
        cds = _rand_cds(codons)
        which = random.randint(2, codons - 1)
        first, second = random.sample([0, 1, 2], 2)
        p1, p2 = 3 * (which - 1) + first + 1, 3 * (which - 1) + second + 1
        a1, a2 = _other(cds[p1 - 1]), _other(cds[p2 - 1])
        records = [("c.%d%s>%s" % (p1, cds[p1 - 1], a1), "1|1", "1|0", "1|0"),
                   ("c.%d%s>%s" % (p2, cds[p2 - 1], a2), "1|0", "1|0", "0|0")]
        both = list(cds[(which - 1) * 3:(which - 1) * 3 + 3])
        both[first], both[second] = a1, a2
        rows = [r for r in _analyse_raw(cds, records) if r["patient_codon"]]
        on_zero = [r for r in rows if r["haplotype"] == "haplotype 0"]
        assert len(on_zero) == 1 and on_zero[0]["patient_codon"] == "".join(both), rows
        # haplotype 1 carries the homozygous variant alone, which annotation gets right
        assert not [r for r in rows if r["haplotype"] == "haplotype 1"], rows


@case("generated: three substitutions split two-and-one between the haplotypes")
def _():
    random.seed(12)
    for _ in range(200):
        codons = random.randint(10, 30)
        cds = _rand_cds(codons)
        which = random.randint(2, codons - 1)
        offsets = [0, 1, 2]
        random.shuffle(offsets)
        pair, lone = offsets[:2], offsets[2]
        records, codon = [], list(cds[(which - 1) * 3:(which - 1) * 3 + 3])
        for offset in pair:
            position = 3 * (which - 1) + offset + 1
            alt = _other(cds[position - 1])
            codon[offset] = alt
            records.append(("c.%d%s>%s" % (position, cds[position - 1], alt),
                            "1|0", "1|0", "0|0"))
        position = 3 * (which - 1) + lone + 1
        records.append(("c.%d%s>%s" % (position, cds[position - 1],
                                       _other(cds[position - 1])), "0|1", "0|0", "0|1"))
        rows = [r for r in _analyse_raw(cds, records) if r["patient_codon"]]
        assert len(rows) == 1 and rows[0]["haplotype"] == "haplotype 0", rows
        assert rows[0]["patient_codon"] == "".join(codon), rows


@case("generated: a frameshift with a substitution below it")
def _():
    random.seed(13)
    done = 0
    for _ in range(200):
        codons = random.randint(16, 30)
        cds = _rand_cds(codons)
        length = random.choice([1, 2])
        start = random.randint(7, 3 * codons - 30)
        below = start + length + random.randint(3, 15)
        if below > 3 * codons - 3:
            continue
        done += 1
        deletion = ("c.%d_%ddel%s" % (start, start + length - 1,
                                      cds[start - 1:start + length - 1])
                    if length > 1 else "c.%ddel%s" % (start, cds[start - 1]))
        records = [(deletion, "1|0", "1|0", "0|1"),
                   ("c.%d%s>%s" % (below, cds[below - 1], _other(cds[below - 1])),
                    "1|0", "1|0", "0|1")]
        shifts = [r for r in _analyse_raw(cds, records)
                  if str(r["effect"]).startswith("frameshift")]
        assert len(shifts) == 1, (length, start, below)
        assert shifts[0]["annotation_changes"]
        assert "c.%d" % below in str(shifts[0]["note"]), shifts[0]["note"]
    assert done > 120, done


@case("generated: row order never changes the answer")
def _():
    random.seed(14)
    for _ in range(200):
        codons = random.randint(10, 30)
        cds = _rand_cds(codons)
        position = random.randint(5, 3 * codons - 6)
        bases = "".join(random.choice(_BASES) for _ in range(random.choice([1, 2, 3])))
        insertion = ("c.%d_%dins%s" % (position - 1, position, bases),
                     "1|0", "1|0", "0|1")
        substitution = ("c.%d%s>%s" % (position, cds[position - 1],
                                       _other(cds[position - 1])), "1|0", "1|0", "0|1")

        def summary(records):
            return sorted((r["codon"], r["patient_codon"], r["effect"])
                          for r in _analyse_raw(cds, records))

        assert summary([insertion, substitution]) == \
            summary([substitution, insertion]), (cds, position, bases)


@case("generated: the mitochondrial table is used on chrM and not elsewhere")
def _():
    random.seed(15)
    differing = 0
    for _ in range(200):
        codons = random.randint(10, 30)
        cds = _rand_cds(codons)
        which = random.randint(2, codons - 1)
        first, second = random.sample([0, 1, 2], 2)
        p1, p2 = 3 * (which - 1) + first + 1, 3 * (which - 1) + second + 1
        a1, a2 = _other(cds[p1 - 1]), _other(cds[p2 - 1])
        records = [("c.%d%s>%s" % (p1, cds[p1 - 1], a1), "1|0", "1|0", "0|1"),
                   ("c.%d%s>%s" % (p2, cds[p2 - 1], a2), "1|0", "1|0", "0|1")]
        codon = list(cds[(which - 1) * 3:(which - 1) * 3 + 3])
        codon[first], codon[second] = a1, a2
        codon = "".join(codon)
        if codon in ("AGA", "AGG", "ATA", "TGA"):
            differing += 1
        for chrom, code in (("chrM", M.MITO_TABLE), ("chr1", M.CODON_TABLE)):
            rows = [r for r in _analyse_raw(cds, records, chrom=chrom)
                    if r["patient_codon"]]
            if rows:
                assert rows[0]["aa_patient"] == M.aa3(code.get(codon, "?")), \
                    (chrom, codon, rows[0]["aa_patient"])
    # the four codons that differ must actually have come up, or this proves nothing
    assert differing > 3, differing


@case("generated: a selenoprotein is flagged exactly when a TGA is involved")
def _():
    random.seed(16)
    for _ in range(200):
        codons = random.randint(10, 30)
        cds = _rand_cds(codons)
        which = random.randint(2, codons - 1)
        first, second = random.sample([0, 1, 2], 2)
        p1, p2 = 3 * (which - 1) + first + 1, 3 * (which - 1) + second + 1
        records = [("c.%d%s>%s" % (p1, cds[p1 - 1], _other(cds[p1 - 1])),
                    "1|0", "1|0", "0|1"),
                   ("c.%d%s>%s" % (p2, cds[p2 - 1], _other(cds[p2 - 1])),
                    "1|0", "1|0", "0|1")]
        rows = [r for r in _analyse_raw(cds, records, gene="GPX1")
                if r["patient_codon"]]
        if rows:
            involved = "TGA" in (rows[0]["ref_codon"], rows[0]["patient_codon"])
            assert involved == ("selenocysteine" in str(rows[0]["note"])), rows[0]


# ----------------------------------------------------------------------- main

def main():
    width = max(len(name) for name, _ in CASES)
    failed = []
    for name, check in CASES:
        try:
            check()
            print("  ok    %s" % name)
        except AssertionError as problem:
            failed.append((name, problem))
            print("  FAIL  %-*s  %s" % (width, name, problem))
        except Exception as problem:                      # noqa: BLE001
            failed.append((name, problem))
            print("  ERROR %-*s  %s: %s" % (width, name, type(problem).__name__, problem))
    print("\n%d cases, %d failed" % (len(CASES), len(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
