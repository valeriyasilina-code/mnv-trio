#!/usr/bin/env python3
"""
mnv_trio — read a patient's codons from the patient's own sequence.

Annotation tools (VEP, SnpEff, ANNOVAR) evaluate variants one at a time. Each amino
acid they report is computed from a reference codon with exactly one base changed. When
the patient's codon differs from that — because a second substitution falls in the same
codon, or because an indel has moved the codon boundaries — the reported amino acid is
not the patient's. The error goes both ways: a real stop can be missed, and a stop that
is not there can be reported.

This script does not try to find the cases one by one. It rebuilds the coding sequence
of each haplotype the patient carries, applying every change on that haplotype, and
translates it. Whether two changes "share a codon" is then not a question that has to be
asked: the codons are simply read off the patient's sequence.

Working in CDS coordinates, which is what HGVSc gives, removes three problems at once:
the sequence is already spliced, so no codon can be split by an intron; it is already in
the transcript's orientation, so strand never enters; and no exon boundaries are needed.

Phase is taken from the best source available:
  1. phased genotypes in the input (GT written with "|"), per phase set if one is given
  2. inheritance, when both parents are present: variants from the same parent are on
     one haplotype
  3. otherwise the transcript is reported unreconstructed, never guessed

Reference coding sequences come from Ensembl REST, or from a local CDS FASTA.
"""

import argparse
import json
import re
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict

import pandas as pd

# ---------------------------------------------------------------- genetic code

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    b1 + b2 + b3: _AAS[i * 16 + j * 4 + k]
    for i, b1 in enumerate(_BASES)
    for j, b2 in enumerate(_BASES)
    for k, b3 in enumerate(_BASES)
}

# The mitochondrial genome is translated with a different code: two of the four
# differences turn a stop into an amino acid or back, so the standard table gives a
# wrong answer there, not a near miss.
MITO_TABLE = dict(CODON_TABLE, AGA="*", AGG="*", ATA="M", TGA="W")

# In a selenoprotein an in-frame TGA is read as selenocysteine when a SECIS element is
# present. Whether a particular TGA is recoded cannot be decided from a variant table,
# so these genes are flagged rather than retranslated.
SELENOPROTEINS = {
    "SELENOP", "SELENOW", "SELENOK", "SELENOS", "SELENOT", "SELENOM", "SELENON",
    "SELENOF", "SELENOH", "SELENOI", "SELENOO", "SELENOV", "GPX1", "GPX2", "GPX3",
    "GPX4", "GPX6", "DIO1", "DIO2", "DIO3", "TXNRD1", "TXNRD2", "TXNRD3", "SEPHS2",
    "MSRB1",
}

THREE_LETTER = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Ter",
}


def aa3(one):
    return THREE_LETTER.get(one, one)


def genetic_code(chrom):
    name = str(chrom).upper().replace("CHR", "")
    return MITO_TABLE if name in ("M", "MT") else CODON_TABLE


def codon_at(sequence, index):
    """The codon at a 0-based codon index, or "" past the end."""
    piece = sequence[index * 3:index * 3 + 3]
    return piece if len(piece) == 3 else ""


def translate(sequence, code):
    """Translate from the first base, stopping after the first stop codon."""
    out = []
    for i in range(0, len(sequence) - 2, 3):
        amino = code.get(sequence[i:i + 3], "?")
        out.append(amino)
        if amino == "*":
            break
    return "".join(out)


# --------------------------------------------------------------- reference CDS

class EnsemblCDS:
    """Coding sequences from the Ensembl REST API, cached per transcript."""

    def __init__(self, assembly="GRCh38", pause=0.2):
        host = ("rest.ensembl.org" if assembly.upper() == "GRCH38"
                else "grch37.rest.ensembl.org")
        self.base = "https://%s/sequence/id" % host
        self.pause = pause
        self._cache = {}
        self.failures = {}

    def fetch(self, transcript):
        """The transcript's coding sequence, or None with the reason in self.failures.

        A failure is recorded rather than raised, so one unreachable transcript does
        not end the run — but it is recorded with its reason, never swallowed: a
        silent "could not be fetched" is indistinguishable from a bug in this code.
        """
        name = str(transcript).split(".")[0]
        if name in self._cache:
            return self._cache[name]
        url = "%s/%s?type=cds&content-type=application/json" % (self.base, name)
        request = urllib.request.Request(url, headers={"User-Agent": "mnv_trio"})
        sequence = None
        try:
            with urllib.request.urlopen(request, timeout=30) as handle:
                body = json.loads(handle.read())
            sequence = body["seq"].upper()
        except urllib.error.HTTPError as problem:
            self.failures[name] = "HTTP %s from Ensembl: %s" % (
                problem.code, problem.read()[:200].decode("utf-8", "replace"))
        except urllib.error.URLError as problem:
            self.failures[name] = "could not reach Ensembl: %s" % problem.reason
        except (KeyError, ValueError) as problem:
            self.failures[name] = "Ensembl returned no sequence: %r" % (problem,)
        self._cache[name] = sequence
        time.sleep(self.pause)
        return sequence

    def why(self, transcript):
        return self.failures.get(str(transcript).split(".")[0], "reason not recorded")


class FastaCDS:
    """Coding sequences from a local CDS FASTA, keyed by transcript id."""

    def __init__(self, path):
        self.sequences = {}
        name, parts = None, []
        with open(path) as handle:
            for line in handle:
                if line.startswith(">"):
                    if name:
                        self.sequences[name] = "".join(parts).upper()
                    name = line[1:].split()[0].split(".")[0]
                    parts = []
                else:
                    parts.append(line.strip())
        if name:
            self.sequences[name] = "".join(parts).upper()

    def fetch(self, transcript):
        return self.sequences.get(str(transcript).split(".")[0])

    def why(self, transcript):
        return "the FASTA has no entry for this transcript"


# ------------------------------------------------------------------ HGVSc parse

_SUB = re.compile(r"c\.(\d+)([ACGT])>([ACGT])$")
_INDEL = re.compile(r"c\.(\d+)(?:_(\d+))?(delins|del|dup|ins)([ACGT]*)$")


def parse_cds_change(value):
    """An HGVSc change as a replacement of a span of the coding sequence.

    Returns a dict with 1-based inclusive CDS coordinates:
      start, end   the span of the reference that is replaced; a pure insertion has
                   end == start - 1, an empty span
      new          the bases that replace it, or None for a duplication, whose
                   inserted bases are only known once the sequence is in hand
      kind         sub, del, ins, dup or delins
      stated       the reference bases the HGVSc names, when it names any, for checking
      copy_of      for a duplication, the span being copied

    Returns None for anything outside the CDS: intronic offsets (+, -), UTR positions
    (* and negative) and non-coding transcripts all fail to match, and none of them can
    change a codon.
    """
    if not isinstance(value, str):
        return None
    text = value.split(":")[-1]

    match = _SUB.match(text)
    if match:
        position = int(match.group(1))
        return {"start": position, "end": position, "new": match.group(3),
                "kind": "sub", "stated": match.group(2), "copy_of": None}

    match = _INDEL.match(text)
    if not match:
        return None
    start = int(match.group(1))
    end = int(match.group(2)) if match.group(2) else start
    kind, bases = match.group(3), match.group(4)

    if kind == "del":
        return {"start": start, "end": end, "new": "", "kind": "del",
                "stated": bases or None, "copy_of": None}
    if kind == "delins":
        if not bases:
            return None
        return {"start": start, "end": end, "new": bases, "kind": "delins",
                "stated": None, "copy_of": None}
    if kind == "ins":
        # c.100_101insACG: the bases go between 100 and 101, an empty span at 101
        if not bases:
            return None
        return {"start": end, "end": end - 1, "new": bases, "kind": "ins",
                "stated": None, "copy_of": None}
    if kind == "dup":
        # c.100_102dup inserts a copy of 100..102 straight after 102
        return {"start": end + 1, "end": end, "new": None, "kind": "dup",
                "stated": None, "copy_of": (start, end)}
    return None


# ----------------------------------------------------------------------- phase

def alt_haplotypes(genotype):
    """Indices of the haplotypes carrying ALT, or None if the call is not phased.

    A haploid call — one allele with no separator, as written for a male's sex
    chromosomes and for the mitochondrial genome — has a single haplotype.
    """
    if not isinstance(genotype, str):
        return None
    genotype = genotype.strip()
    if len(genotype) == 1 and genotype.isdigit():
        return {0} if genotype == "1" else set()
    if "|" not in genotype:
        return None
    return {i for i, allele in enumerate(genotype.split("|")) if allele == "1"}


def carries_alt(genotype):
    if not isinstance(genotype, str):
        return None
    return "1" in genotype.replace("|", "/").split("/")


def is_multiallelic(genotype):
    """True when the call names a second ALT allele described by another row."""
    if not isinstance(genotype, str):
        return False
    return any(a.isdigit() and int(a) > 1
               for a in genotype.replace("|", "/").split("/"))


def split_by_haplotype(rows, proband, parents, phase_set):
    """Partition the variants of a transcript between the haplotypes carrying them.

    A diploid patient has two coding sequences, and each is built from the variants on
    it alone. Returns (partition, source, problem): partition maps a haplotype label to
    its variants, source names how phase was decided, and problem is a sentence when
    phase could not be resolved and nothing may be reconstructed.
    """
    if any(is_multiallelic(r[proband]) for r in rows):
        return None, "none", ("a genotype names a second ALT allele; the table does not "
                              "say which allele a 1 refers to")

    if phase_set:
        sets = {str(r.get(phase_set)) for r in rows}
        sets.discard("nan")
        sets.discard("None")
        sets.discard("")
        sets.discard(".")
        if len(sets) > 1:
            return None, "none", ("the variants lie in different phase sets (%s); a "
                                  "haplotype index means nothing across phase sets"
                                  % ", ".join(sorted(sets)))

    haplotypes = [alt_haplotypes(r[proband]) for r in rows]
    if all(h is not None for h in haplotypes):
        partition = defaultdict(list)
        for row, where in zip(rows, haplotypes):
            for index in where:
                partition["haplotype %d" % index].append(row)
        return dict(partition), "phased genotype", None

    if parents:
        partition = defaultdict(list)
        for row in rows:
            carriers = [p for p in parents if carries_alt(row[p])]
            if len(carriers) != 1:
                return None, "none", ("phase cannot be taken from inheritance: %s is "
                                      "carried by %d of the parents"
                                      % (str(row["HGVSc"]).split(":")[-1],
                                         len(carriers)))
            partition["from " + carriers[0]].append(row)
        return dict(partition), "inheritance", None

    return None, "none", "the genotypes are not phased and no parents were given"


# ------------------------------------------------------------- reconstruction

def build_haplotype(cds, changes):
    """Apply a haplotype's changes to the coding sequence.

    `changes` is a list of (row, parsed) sorted by CDS position. Returns
    (sequence, landings, problem). Each landing describes where a change ended up:
    its 0-based index in the new sequence, the codon index there, the codon index it
    came from in the reference, and whether the reading frame at that point still
    matches the reference frame.
    """
    pieces = []
    landings = []
    cursor = 0          # how much of the reference CDS has been consumed, 0-based
    shift = 0           # length change accumulated so far

    previous_insertion = None
    for row, parsed in changes:
        start, end, kind = parsed["start"], parsed["end"], parsed["kind"]
        if end < start and previous_insertion == start:
            # two separate records inserting at the identical point on one haplotype:
            # which comes first is not stated anywhere, and the answer depends on it
            return None, None, ("two changes insert at the same point, c.%d; their "
                                "order is not determined" % start)
        if end < start:
            previous_insertion = start
        if start - 1 < cursor:
            return None, None, ("two changes on one haplotype overlap at c.%d; they "
                                "cannot both be applied" % start)
        if max(start - 1, end) > len(cds):
            return None, None, ("c.%d is past the end of the coding sequence (%d bases)"
                                % (max(start - 1, end), len(cds)))

        span = cds[start - 1:end]
        if parsed["stated"] and span != parsed["stated"]:
            return None, None, ("the coding sequence does not match the annotation: "
                                "c.%d is %s in the reference but the annotation says %s"
                                % (start, span or "-", parsed["stated"]))

        if kind == "dup":
            copy_start, copy_end = parsed["copy_of"]
            replacement = cds[copy_start - 1:copy_end]
        else:
            replacement = parsed["new"]

        pieces.append(cds[cursor:start - 1])
        landing_index = (start - 1) + shift
        landings.append({
            "row": row,
            "kind": kind,
            "cds_start": start,
            "ref_codon_index": (start - 1) // 3,
            "hap_index": landing_index,
            "hap_codon_index": landing_index // 3,
            "frame_ok": shift % 3 == 0,
            "shift_before": shift,
        })
        pieces.append(replacement)
        cursor = max(cursor, end)
        shift += len(replacement) - (end - (start - 1))

    pieces.append(cds[cursor:])
    return "".join(pieces), landings, None


def predicted_alone(cds, parsed, code):
    """The amino acid annotation reports for one substitution on its own."""
    if not parsed or parsed["kind"] != "sub":
        return None
    start = parsed["start"]
    codon = list(codon_at(cds, (start - 1) // 3))
    if len(codon) != 3:
        return None
    codon[(start - 1) % 3] = parsed["new"]
    return code.get("".join(codon), "?")


# ------------------------------------------------------------------- analysis

def analyse_transcript(transcript, rows, proband, parents, phase_set, source_cds):
    """Rebuild each haplotype of one transcript and report codons that differ."""
    first = rows[0]
    gene = first.get("SYMBOL")
    chrom = first["CHROM"]
    code = genetic_code(chrom)

    partition, phase_source, problem = split_by_haplotype(rows, proband, parents,
                                                          phase_set)
    cds = source_cds.fetch(transcript)
    if cds is None:
        return [unreconstructed(gene, transcript, chrom, rows, "unknown", "none",
                                "no coding sequence for this transcript: %s"
                                % source_cds.why(transcript))]
    if problem:
        return [unreconstructed(gene, transcript, chrom, rows, "unknown", phase_source,
                                problem)]

    reference_protein = translate(cds, code)
    results = []

    for label, carried in sorted(partition.items()):
        changes = sorted(
            ((row, parse_cds_change(row["HGVSc"])) for row in carried),
            # by (start, end), not start alone: an insertion's span is empty and ends
            # at start - 1, so this puts it before a substitution or deletion that
            # begins at the same position. Sorting by start alone leaves their order
            # to the order of the rows in the table, and applying the substitution
            # first consumes the base the insertion still needs, which comes back as
            # a spurious overlap. The same data in a different row order would then
            # give a reconstruction or a refusal.
            key=lambda pair: (pair[1]["start"], pair[1]["end"]))
        sequence, landings, trouble = build_haplotype(cds, changes)
        if trouble:
            results.append(unreconstructed(gene, transcript, chrom, carried, label,
                                           phase_source, trouble))
            continue

        total_shift = len(sequence) - len(cds)
        protein = translate(sequence, code)

        # group the changes by the codon they land in on this haplotype
        by_codon = defaultdict(list)
        for landing in landings:
            by_codon[landing["hap_codon_index"]].append(landing)

        # A codon whose frame does not match the reference is skipped only when there
        # is a frameshift row below to account for it. When two indels cancel each
        # other the frame is restored, no frameshift row is emitted, and the codons in
        # the stretch between them are still read in a shifted frame: those must be
        # reported individually or they fall between the two.
        recovered = total_shift % 3 == 0

        for codon_index in sorted(by_codon):
            group = by_codon[codon_index]
            if not all(item["frame_ok"] for item in group) and not recovered:
                continue        # inside an unrecovered frameshift, summarised below
            row = describe(gene, transcript, chrom, label, phase_source, code, cds,
                           sequence, codon_index, group, reference_protein, protein)
            if row:
                results.append(row)

        # A frameshift is reported by the annotation already. It is worth a row here
        # only when a substitution of this haplotype falls below the shift, because
        # then the amino acid annotation gave for that substitution is read in a frame
        # the patient does not use.
        below = [item for item in landings
                 if item["kind"] == "sub" and not item["frame_ok"]]
        if total_shift % 3 and below:
            results.append(frameshift_row(gene, transcript, chrom, label, phase_source,
                                          landings, below, cds, sequence,
                                          reference_protein, protein, total_shift))

    return results


def describe(gene, transcript, chrom, label, phase_source, code, cds, sequence,
             codon_index, group, reference_protein, protein):
    """One codon of one haplotype, compared with what annotation reported."""
    hap_codon = codon_at(sequence, codon_index)
    reference_indices = sorted({item["ref_codon_index"] for item in group})
    ref_codon = "+".join(codon_at(cds, i) for i in reference_indices)
    ref_aa = "+".join(aa3(code.get(codon_at(cds, i), "?")) for i in reference_indices)
    hap_aa = code.get(hap_codon, "?") if hap_codon else "?"

    substitutions = [item for item in group if item["kind"] == "sub"]
    kinds = {item["kind"] for item in group}
    fused = len(reference_indices) > 1

    # A codon carrying no substitution is not this script's business: a lone in-frame
    # indel is reported correctly by the annotation as an insertion or a deletion, and
    # comparing codon index i of two sequences of different length says nothing — the
    # codons after an indel are shifted as a block, not changed.
    if not substitutions:
        return None

    reported = []
    for item in group:
        alone = predicted_alone(cds, parse_cds_change(item["row"]["HGVSc"]), code)
        reported.append(aa3(alone) if alone else "(indel)")

    # The claim this script makes is narrow: for each substitution, annotation computed
    # an amino acid from a reference codon with that one base changed. Report when the
    # patient's codon encodes something else, or when more than one substitution landed
    # in one codon of the patient.
    predicted = [r for r in reported if r != "(indel)"]
    changed = bool(predicted) and all(aa3(hap_aa) != r for r in predicted)
    if len(substitutions) < 2 and not changed:
        return None

    notes = []
    if not all(item["frame_ok"] for item in group):
        notes.append("the reading frame here is shifted relative to the reference by "
                     "an indel upstream and restored by another downstream, so this "
                     "codon has no counterpart at the same number in the reference")
    if fused:
        notes.append("reference codons %s were fused into one"
                     % " and ".join(str(i + 1) for i in reference_indices))
    if kinds - {"sub"}:
        notes.append("an in-frame %s on this haplotype moved the codon"
                     % "/".join(sorted(kinds - {"sub"})))
    if str(gene) in SELENOPROTEINS and "TGA" in (ref_codon, hap_codon):
        notes.append("selenoprotein: an in-frame TGA here may be selenocysteine, not a "
                     "stop, so the stop verdict is not reliable")

    positions = [int(item["row"]["POS"]) for item in group]
    return {
        "gene": gene,
        "transcript": transcript,
        "chrom": chrom,
        "haplotype": label,
        "codon": codon_index + 1,
        "reference_codon_number": "+".join(str(i + 1) for i in reference_indices),
        "codon_start": min(positions),
        "codon_end": max(positions),
        "igv_locus": "%s:%d-%d" % (chrom, min(positions) - 10, max(positions) + 10),
        "positions": "; ".join(str(p) for p in positions),
        "variants": "; ".join(str(item["row"]["HGVSc"]).split(":")[-1]
                              for item in group),
        "phase_source": phase_source,
        "ref_codon": ref_codon,
        "patient_codon": hap_codon,
        "ref_aa": ref_aa,
        "aa_reported_separately": "; ".join(reported),
        "aa_patient": aa3(hap_aa),
        "effect": classify(code.get(codon_at(cds, reference_indices[0]), "?"), hap_aa),
        "annotation_changes": bool(changed and substitutions),
        "note": " | ".join(notes),
    }


def frameshift_row(gene, transcript, chrom, label, phase_source, landings, below,
                   cds, sequence, reference_protein, protein, total_shift):
    """A haplotype whose frame is shifted, with substitutions read below the shift."""
    first = min(below, key=lambda item: item["hap_index"])
    positions = [int(item["row"]["POS"]) for item in landings]
    return {
        "gene": gene,
        "transcript": transcript,
        "chrom": chrom,
        "haplotype": label,
        "codon": first["hap_codon_index"] + 1,
        "reference_codon_number": str(first["ref_codon_index"] + 1),
        "codon_start": min(positions),
        "codon_end": max(positions),
        "igv_locus": "%s:%d-%d" % (chrom, min(positions) - 10, max(positions) + 10),
        "positions": "; ".join(str(p) for p in positions),
        "variants": "; ".join(str(item["row"]["HGVSc"]).split(":")[-1]
                              for item in landings),
        "phase_source": phase_source,
        "ref_codon": "", "patient_codon": "", "ref_aa": "",
        "aa_reported_separately": "", "aa_patient": "",
        "effect": ("frameshift: the frame shifts by %+d; the protein is %d residues "
                   "against %d in the reference"
                   % (total_shift, len(protein), len(reference_protein))),
        "annotation_changes": True,
        "note": ("%d substitution(s) on this haplotype sit below the shift, so the "
                 "amino acid reported for each was read in a frame the patient does "
                 "not use: %s" % (len(below), "; ".join(
                     str(item["row"]["HGVSc"]).split(":")[-1] for item in below))),
    }


def unreconstructed(gene, transcript, chrom, rows, label, phase_source, why):
    positions = [int(r["POS"]) for r in rows]
    return {
        "gene": gene,
        "transcript": transcript,
        "chrom": chrom,
        "haplotype": label,
        "codon": "",
        "reference_codon_number": "",
        "codon_start": min(positions),
        "codon_end": max(positions),
        "igv_locus": "%s:%d-%d" % (chrom, min(positions) - 10, max(positions) + 10),
        "positions": "; ".join(str(p) for p in positions),
        "variants": "; ".join(str(r["HGVSc"]).split(":")[-1] for r in rows),
        "phase_source": phase_source,
        "ref_codon": "", "patient_codon": "", "ref_aa": "",
        "aa_reported_separately": "", "aa_patient": "",
        "effect": "not reconstructed",
        "annotation_changes": False,
        "note": why,
    }


def classify(ref_aa, alt_aa):
    if not alt_aa or alt_aa == "?":
        return "could not be translated"
    if ref_aa == alt_aa:
        return "synonymous"
    if alt_aa == "*":
        return "stop gained"
    if ref_aa == "*":
        return "stop lost"
    return "missense"


# --------------------------------------------------------------------- driver

def read_table(path):
    if str(path).lower().endswith((".xlsx", ".xlsm")):
        return pd.read_excel(path)
    separator = "," if str(path).lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=separator, low_memory=False)


def candidate_transcripts(table, proband):
    """Transcripts worth rebuilding: those where two changes could meet in one codon.

    Rebuilding every transcript with a coding change would mean a reference sequence
    for each. Only a transcript carrying at least two changes can have a codon with
    more than one, and only changes that are close together, or an indel which moves
    every codon after it, can meet.
    """
    carried = table[table[proband].map(carries_alt) == True]  # noqa: E712
    parsed = carried["HGVSc"].map(parse_cds_change)
    coding = carried[parsed.notna()].copy()
    if coding.empty:
        return coding, []
    values = [v for v in parsed if v is not None]
    coding["cds_start"] = [v["start"] for v in values]
    coding["change_kind"] = [v["kind"] for v in values]

    wanted = []
    for transcript, group in coding.groupby("Feature"):
        if len(group) < 2:
            continue
        positions = sorted(group["cds_start"])
        close = any(b - a <= 6 for a, b in zip(positions, positions[1:]))
        if close or (group["change_kind"] != "sub").any():
            wanted.append(transcript)
    return coding, wanted


def find_codons(table, proband, parents, reference, phase_set=None, progress=None):
    coding, transcripts = candidate_transcripts(table, proband)
    results = []
    for number, transcript in enumerate(transcripts, 1):
        if progress and number % 10 == 0:
            print("  %d of %d transcripts" % (number, len(transcripts)), file=progress)
        rows = [row for _, row in coding[coding["Feature"] == transcript].iterrows()]
        seen, unique = set(), []
        for row in rows:                      # the same variant can be listed twice
            key = (row["POS"], row["REF"], row["ALT"], row["HGVSc"])
            if key not in seen:
                seen.add(key)
                unique.append(row)
        results.extend(analyse_transcript(transcript, unique, proband, parents,
                                          phase_set, reference))
    return pd.DataFrame(results)


def write_report(found, path):
    lines = []
    for _, row in found.iterrows():
        header = "%s  %s  codon %s  %s  %s" % (
            row["gene"], row["haplotype"], row["codon"], row["transcript"], row["chrom"])
        lines.append(header)
        lines.append("-" * len(header))

        for change, where in zip(str(row["variants"]).split("; "),
                                 str(row["positions"]).split("; ")):
            lines.append("    %-18s %s:%s" % (change, row["chrom"], where))
        lines.append("    phase from %s" % row["phase_source"])
        lines.append("")

        if row["patient_codon"]:
            if str(row["reference_codon_number"]) != str(row["codon"]):
                lines.append("    reference codon %s, codon %s in the patient"
                             % (row["reference_codon_number"], row["codon"]))
            lines.append("    reference   %-9s %s" % (row["ref_codon"], row["ref_aa"]))
            lines.append("    patient     %-9s %s   <- %s"
                         % (row["patient_codon"], row["aa_patient"], row["effect"]))
            lines.append("")
            if row["annotation_changes"]:
                lines.append("    the annotation reported %s for these changes;"
                             % row["aa_reported_separately"])
                lines.append("    none of those is the amino acid the patient carries.")
            else:
                lines.append("    the annotation reported %s."
                             % row["aa_reported_separately"])
        else:
            lines.append("    %s" % row["effect"])

        if row["note"]:
            lines.append("")
            for part in str(row["note"]).split(" | "):
                lines.append("    NOTE: %s." % part)

        lines.append("")
        lines.append("    IGV: %s" % row["igv_locus"])
        lines.append("")
        lines.append("")

    with open(path, "w") as handle:
        handle.write("\n".join(lines))


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Rebuild each haplotype's coding sequence and read the patient's "
                    "codons from it.")
    parser.add_argument("input", help="annotated variant table (.tsv, .csv or .xlsx)")
    parser.add_argument("--proband", required=True, help="genotype column of the proband")
    parser.add_argument("--parents", nargs=2, metavar="COL",
                        help="genotype columns of both parents, for phasing by inheritance")
    parser.add_argument("--column", action="append", default=[], metavar="EXPECTED=ACTUAL",
                        help="rename an input column, e.g. --column CHROM=Chromosome")
    parser.add_argument("--phase-set", metavar="COL",
                        help="column holding each variant's phase set (PS). With "
                             "read-backed phasing a haplotype index means something "
                             "only inside one phase set; without this option every | "
                             "in the table is assumed comparable.")
    parser.add_argument("--cds-fasta", help="local FASTA of coding sequences, keyed by "
                                            "transcript id; Ensembl REST is used without it")
    parser.add_argument("--assembly", default="GRCh38", choices=["GRCh38", "GRCh37"])
    parser.add_argument("-o", "--output", default="mnv_candidates.tsv")
    parser.add_argument("--report", help="readable text report [the output name with .txt]")
    parser.add_argument("--all", action="store_true",
                        help="keep every rebuilt codon, not only those where the "
                             "annotation is wrong")
    args = parser.parse_args(argv)

    table = read_table(args.input)

    renames = {}
    for item in args.column:
        if "=" not in item:
            parser.error("--column needs the form EXPECTED=ACTUAL, got %r" % item)
        expected, actual = item.split("=", 1)
        if actual not in table.columns:
            parser.error("column %r is not in the input" % actual)
        renames[actual] = expected
    if renames:
        table = table.rename(columns=renames)

    missing = [c for c in ["CHROM", "POS", "REF", "ALT", "Feature", "HGVSc", args.proband]
               if c not in table.columns]
    if missing:
        parser.error(
            "input is missing required columns: %s\nthe input has: %s\n"
            "use --column EXPECTED=ACTUAL to map them"
            % (", ".join(missing), ", ".join(map(str, table.columns))))
    if args.phase_set and args.phase_set not in table.columns:
        parser.error("phase-set column %r is not in the input" % args.phase_set)

    reference = FastaCDS(args.cds_fasta) if args.cds_fasta else EnsemblCDS(args.assembly)

    found = find_codons(table, args.proband, args.parents, reference, args.phase_set,
                        progress=sys.stderr)
    if found.empty:
        print("no codon carries more than one change", file=sys.stderr)
        return 0

    if not args.all:
        keep = found["annotation_changes"] | (found["note"] != "") | \
               found["effect"].astype(str).str.startswith(("frameshift", "not "))
        found = found[keep]

    found = found.sort_values(["gene", "haplotype", "codon"])
    found.to_csv(args.output, sep="\t", index=False)
    report = args.report or (args.output.rsplit(".", 1)[0] + ".txt")
    write_report(found, report)

    print("rows written: %d" % len(found), file=sys.stderr)
    print("table: %s\nreadable report: %s" % (args.output, report), file=sys.stderr)
    print("the annotation is wrong in %d of them"
          % int(found["annotation_changes"].sum()), file=sys.stderr)
    stuck = found[found["effect"] == "not reconstructed"]
    if len(stuck):
        print("%d haplotype(s) could not be rebuilt; see the note column"
              % len(stuck), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
