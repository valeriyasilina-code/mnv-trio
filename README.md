# mnv_trio

Reads a patient's codons from the patient's own coding sequence, instead of guessing
them from the reference.

## The problem

VEP, SnpEff and ANNOVAR evaluate variants one at a time. Every amino acid they report
is computed from a reference codon with exactly one base changed. When the patient's
codon is not that codon, the reported amino acid is not the patient's. The error runs
both ways: a real stop can be missed, and a stop that is not there can be reported.

The patient's codon differs from the one annotation used whenever a second change falls
in the same codon, or an indel on the same haplotype has moved the codon boundaries.

## How it works

The first version of this script grouped substitutions by reference codon number and
asked whether they were in cis. That model kept springing leaks — a deletion that fused
two codons, an insertion that split one, a frameshift, a homozygous variant beside a
heterozygous one, three substitutions split two-and-one between the haplotypes. Each
was the same leak: the question was being asked of the reference when it should have
been asked of the patient.

So it does the direct thing instead:

1. Take the CDS position of every change from `HGVSc`.
2. Split the changes between the haplotypes that carry them.
3. For each haplotype, apply its changes to the reference coding sequence and translate
   the result.
4. Report the codons where annotation's per-variant amino acid is not what the patient's
   sequence encodes.

Whether two changes "share a codon" is then not a question anyone has to ask. The codons
are read off the patient's sequence.

### What working in CDS coordinates removes

`HGVSc` is a coordinate in the coding sequence, which is already spliced and already in
the transcript's orientation. So three things stop being problems rather than being
solved:

- **Strand disappears.** No reverse complement, no deciding whether a transcript is on
  the minus strand. Six of the twelve genes in the worked example below are on the minus
  strand and need no special handling at all.
- **A codon split by an intron cannot happen.** In the CDS codons are contiguous by
  construction.
- **Exon boundaries are never needed** — not to compute with, not even to check.

It also costs fewer network requests, not more: one sequence per transcript, rather than
one codon per candidate.

### Validation that comes for free

Every change names the reference base it replaces, and that base must match the coding
sequence at that position. A transcript whose sequence disagrees with the annotation —
a version mismatch, the wrong assembly — is reported and not translated, rather than
being translated into a plausible wrong answer.

### Compared with other tools

[MAC](https://doi.org/10.1186/s12864-015-1779-7) merges MNVs into single records before
annotation, so that VEP computes the right amino acid itself.
[get_MNV](https://github.com/PathoGenOmics-Lab/get_MNV) works from a VCF with its own
GTF. Both read phase from the alignments and need a BAM.

This one takes phase from a trio, which is what a diagnostic laboratory usually has, and
runs **after** annotation on the table the pipeline already produced. Nothing in the
pipeline has to change, and no transcript model has to be kept in step with the one the
annotation used — the reading frame comes from the annotation's own `HGVSc`. For a
laboratory whose pipeline you cannot touch, that is the only way in.

## Usage

```bash
python mnv_trio.py annotated_variants.tsv \
    --proband  CHILD:GT \
    --parents  FATHER:GT MOTHER:GT \
    -o mnv_candidates.tsv
```

| option | what it does |
| --- | --- |
| `--parents A B` | phase by inheritance when the genotypes are not phased |
| `--phase-set PS` | the column holding each variant's phase set — see below |
| `--cds-fasta f.fa` | read coding sequences locally instead of from Ensembl |
| `--assembly GRCh37` | use the GRCh37 Ensembl endpoint |
| `--all` | keep every rebuilt codon, not only those where the annotation is wrong |
| `--column EXPECTED=ACTUAL` | map a column name, repeatable |

Required columns: `CHROM`, `POS`, `REF`, `ALT`, `Feature`, `HGVSc`, and the proband's
genotype column. `SYMBOL` is used if present. Input may be `.tsv`, `.csv` or `.xlsx`.
Run with a column missing and it prints the columns the input actually has.

### Starting from a VCF

```bash
bcftools +split-vep annotated.vcf.gz -d -A tab \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%SYMBOL\t%Feature\t%Consequence\t%HGVSc\t%HGVSp[\t%GT]\n' \
  > table.tsv
```

`-d` writes one line per transcript. Add a header with these names and one column per
sample. VEP needs `--hgvs` for `HGVSc` to be present at all.

### Phase sets

A phased genotype's haplotype index means something only inside one phase set.
Statistical phasing (Beagle, SHAPEIT, the 1000 Genomes panel) phases a whole chromosome,
so every `|` in such a table is comparable. Read-backed phasing — WhatsHap, HapCUT2,
DRAGEN — phases in blocks and writes a `PS` tag, and there `1|0` in one block says
nothing about `1|0` in another.

Comparing them anyway reports cis for variants never shown to share a haplotype, which
is the kind of confident wrong answer this script exists to avoid. Pass `--phase-set PS`
and changes from different sets are left unreconstructed. Without it, every `|` is
assumed comparable: right for statistically phased data, wrong for read-backed data.

## Output

A table named by `-o` and a readable report beside it. One row per codon of one
haplotype:

```
QARS1  haplotype 1  codon 45  ENST00000306125  chr3
----------------------------------------------------
    c.133G>T           chr3:49104456
    c.135T>A           chr3:49104454
    phase from phased genotype

    reference   GGT       Gly
    patient     TGA       Ter   <- stop gained

    the annotation reported Cys; Gly for these changes;
    none of those is the amino acid the patient carries.

    IGV: chr3:49104444-49104466
```

| column | meaning |
| --- | --- |
| `gene`, `transcript`, `chrom` | where it is |
| `haplotype` | which haplotype this codon belongs to, and how it was identified |
| `codon` | the codon's number in the patient's sequence |
| `reference_codon_number` | the codon it came from in the reference; differs from `codon` once an indel has shifted the frame, and names two codons when a deletion fused them |
| `codon_start`, `codon_end`, `positions`, `igv_locus` | the genomic positions of the changes, ready to paste into IGV |
| `variants` | the changes landing in this codon of this haplotype |
| `phase_source` | phased genotype, inheritance, or none |
| `ref_codon`, `patient_codon` | the reference codon and the one the patient carries |
| `ref_aa`, `aa_reported_separately`, `aa_patient` | the reference amino acid, what annotation reported for each change on its own, and what the patient's codon encodes |
| `effect` | missense, synonymous, stop gained, stop lost, or a frameshift summary |
| `annotation_changes` | true when none of the separately reported amino acids is the patient's |
| `note` | why a row needs a human |

## What is reported, and what is not

The claim is narrow: **for each substitution, annotation computed an amino acid from a
reference codon with that one base changed; report when the patient's codon encodes
something else.** A row appears when more than one substitution lands in one codon of
one haplotype, or when a single substitution's amino acid is not what the patient
carries because an indel moved its codon.

Things deliberately **not** reported:

- **A lone in-frame indel.** Annotation reports it correctly as an insertion or a
  deletion. Comparing codon index *i* of two sequences of different length says nothing:
  the codons after an indel are shifted as a block, not changed. An earlier version of
  this script did make that comparison and called a clean one-codon deletion a
  "missense Glu→Leu".
- **A frameshift with no substitution below it.** Annotation already says the frame
  shifts and the protein is destroyed. A frameshift *is* reported when a substitution of
  the same haplotype sits below the shift, because the amino acid reported for that
  substitution was read in a frame the patient does not use there.
- **Changes that cannot share a codon.** Intronic offsets (`c.123+5A>G`), UTR positions
  and non-coding transcripts are skipped.

## How each case is handled

| case | what happens |
| --- | --- |
| two or more substitutions in one codon, in cis | reconstructed and recomputed |
| the same, split between the haplotypes | each haplotype is rebuilt separately, so a genuine pair on one haplotype is still found |
| a homozygous variant beside a heterozygous one | both haplotypes are reported; they can carry different codons and different amino acids |
| three substitutions in one codon | reconstructed; each haplotype gets whichever of them it carries |
| an in-frame deletion fusing two codons | reconstructed, with `reference_codon_number` naming both source codons |
| an in-frame insertion splitting a codon | the two substitutions land in different patient codons and are reported as such; no fused codon is invented |
| a frameshift indel | reported only when a substitution of the same haplotype sits below the shift |
| two frameshifts that cancel (−1 then +1) | the frame is restored, the region between them is read correctly, and nothing downstream is flagged |
| a codon split by an intron | impossible: the CDS is spliced |
| a minus-strand transcript | nothing to do: the CDS is already in transcript orientation |
| a multi-allelic site | the transcript is reported unreconstructed — the table does not say which ALT a `1` refers to |
| the same variant on two rows | collapsed, not treated as a second allele |
| a haploid call (`1`, as for a male's X and Y and the mitochondrial genome) | read as a single haplotype |
| variants in different phase sets | unreconstructed, with `--phase-set` |
| overlapping changes on one haplotype | unreconstructed: they cannot both be applied |
| adjacent changes that do not overlap | applied, in order of `(start, end)` so that an insertion precedes a change beginning at the same position |
| two records inserting at the identical point | unreconstructed: their order is not stated anywhere |
| a transcript whose sequence disagrees with the annotation | unreconstructed, naming the position and both bases |
| mitochondrial genes | translated with the vertebrate mitochondrial code: `AGA` and `AGG` are stops, `TGA` is Trp, `ATA` is Met |
| a selenoprotein | flagged whenever a TGA is involved: an in-frame TGA may be selenocysteine, so the stop verdict is not reliable |

## Worked example

Run on a 1000 Genomes trio (HG00542, HG00543, HG00544) annotated with VEP: 249,440
variants, of which 2,771 are changes inside a CDS carried by the proband.
`example/mnv_candidates.tsv` is the output. The input table is not redistributed here.

Of 2,065 transcripts with a coding change, 391 carry two or more, and 57 have two changes
close enough to meet in one codon or an indel that moves every codon after it. Those 57
are the ones whose coding sequence is fetched.

Fourteen rows come out. Twelve are codons carrying two substitutions, and in eight of
them the patient's amino acid is neither of the two reported:

| gene | haplotype | codon | reference | patient | reported separately | actually |
| --- | --- | --- | --- | --- | --- | --- |
| BIRC2 | 1 | 270 | GCA (Ala) | ATA | Thr; Val | **Ile** |
| QARS1 | 1 | 45 | GGT (Gly) | TGA | Cys; Gly | **Ter** |
| PRSS1 | 0 | 224 | AAC (Asn) | AGA | Ser; Lys | **Arg** |
| AHNAK2 | 1 | 1185 | TCG (Ser) | ATG | Thr; Leu | **Met** |
| FTHL17 | 1 | 148 | GAG (Glu) | TTG | Ter; Val | **Leu** |
| LAMA2 | 0 | 362 | AGA (Arg) | TTA | Ter; Ile | **Leu** |
| LILRB3 | 1 | 120 | TTC (Phe) | GCC | Val; Ser | **Ala** |
| OBSCN | 0 | 3252 | AGA (Arg) | TTA | Ter; Ile | **Leu** |

Both directions of the error are here. In QARS1 annotation reports two missense changes
and the codon is in fact a stop. In LAMA2, OBSCN and FTHL17 one of the two variants is
reported as a stop, and once the codon is read whole there is no stop at all.

These eight are the same eight the reference-codon version found, with the same amino
acids — computed by an entirely different route, which is the strongest check available
here. In the other four codons (HNRNPCL1, PRKCH, KIR2DL1, FLG) the combined amino acid
happens to equal one of the reported ones, so the annotation is not wrong.

### The two rows the reference-codon model could not produce

**TMPRSS5.** The proband carries `c.517del`, a frameshift, on haplotype 0, and
`c.1134C>T` homozygously. So haplotype 0 carries both: the frame shifts from codon 173
and the substitution at codon 378 sits below it. Annotation calls `c.1134C>T`
synonymous, computed in the reference frame. On haplotype 1 it genuinely is synonymous.
**The two haplotypes give different answers** — which a model that asks one question per
codon cannot express.

**FMN2.** On haplotype 0 the insertion `c.2852_2853insA` shifts the frame by +1, and
`c.2864C>T` and `c.2868G>T` sit below it, reported by annotation as missense and
synonymous in the reference frame. `c.2822G>C` is on the other haplotype and is
correctly left out of that haplotype's sequence.

### Phasing from inheritance

With the phasing stripped from the genotypes, so that phase must come from the parents:
the variants transmitted by one parent form one haplotype. Codons where a variant is
carried by both parents or by neither are reported unreconstructed rather than guessed.
Consanguinity raises the share of codons this affects.

## Limitations

- **A multi-base substitution emitted as one record is not combined with a neighbouring
  SNV.** Some callers merge adjacent substitutions (GATK with `--max-mnp-distance`,
  DRAGEN), so a codon can arrive as one `c.133_134delinsTG` plus one `c.135T>A`. The
  `delins` is applied to the sequence, so the patient's codon is right — but annotation's
  prediction for the `delins` as a unit is not reconstructed, so the comparison for that
  row is made on the substitution alone.
- **The script sees only what reached the table.** Annotation run with `--pick`, or
  restricted to canonical or MANE transcripts, hides codons in the transcripts it
  dropped; a partner variant removed by filtering before annotation makes its codon
  invisible.
- **Only transcripts where changes could meet are rebuilt.** Two changes more than 6
  bases apart in a transcript with no indel cannot share a codon, so such transcripts
  are skipped to avoid fetching a sequence for each.
- **Mitochondrial heteroplasmy is not haplotype structure.** Two heteroplasmic variants
  may sit on different molecules; a genotype cannot say.
- **Selenocysteine recoding is flagged, not resolved.** Whether a particular in-frame
  TGA is read as Sec needs the SECIS element, which a variant table does not carry.
- Ensembl REST is queried once per rebuilt transcript. Pass `--cds-fasta` to work
  offline.

## Tests

```bash
python3 test_mnv_trio.py
```

57 cases in about two seconds, each stating what must happen: the sequence arithmetic
for every kind of change, the genetic code tables, phase from each source, every row the
script is supposed to produce and every one it is supposed to refuse. The toy coding
sequence is short enough that each expected answer can be checked by hand:

```
ATG GCA TTC GGT AAC CCG TTA AGA GAG TAA
 1   2   3   4   5   6   7   8   9   10
```

Several of these cases are there because an earlier version got them wrong. The suite is
the record of that, and the reason the same mistakes cannot come back unnoticed.

The last two are property tests rather than examples. Hand-picked cases are weak exactly
where the arithmetic is easiest to get wrong — the cursor must not consume a reference
base for an insertion, whose span is empty, and a deletion's landing index must point at
the first base after the deleted span. So they generate a few thousand random coding
sequences with random non-overlapping changes, rebuild each a second time with plain
right-to-left slicing — a different algorithm, no cursor and no running shift — and
require the two to agree; then they check that the three letters the script calls the
patient's codon really do sit at that index in the independently built sequence, and that
the amino acid is that codon translated.

Ten more are targeted generators. Uniformly random change sets almost never produce the
configurations that matter — of 2,000 random trials only about 126 yield a codon worth
reporting at all — so these construct each hard case deliberately and in bulk: a deletion
fusing two codons at every offset and length, an insertion splitting one at every offset,
two frameshifts that cancel with a substitution in the stretch between them, two and
three substitutions in one codon in every combination, a homozygous variant beside a
heterozygous one, three substitutions split two-and-one between the haplotypes, a
frameshift with a substitution below it, the same records in both row orders, the
mitochondrial table against the standard one, and the selenoprotein flag.

Each checks both halves of the claim: that a reported row is right, **and** that a row
exists exactly when the script's own rule says it should. The second half is the one that
matters — a missing row is the failure earlier versions kept making, and no amount of
checking the rows that do appear would have caught it.

Two further cases guard something that is easy to get wrong twice. Changes are applied in order
of `(start, end)`, not of `start` alone: an insertion's span is empty and ends at
`start - 1`, so it has to be applied before a substitution or deletion beginning at the
same position. Sorted by `start` alone their order came from the order of the rows in the
table, and applying the substitution first consumed the base the insertion still needed,
which came back as a spurious overlap — so the same data in a different row order gave
either a reconstruction or a refusal. Two records inserting at the identical point are
refused outright: nothing in the table says which of them comes first.

## Data in this repository

`example/` holds only the script's own output: genomic coordinates, HGVSc strings, the
codons it rebuilt and the amino acids it computed. It carries no sample identifiers, no
genotypes, and none of the third-party annotation the input table also had — no CADD,
ClinVar, gnomAD, AlphaMissense, SpliceAI, ACMG or OMIM content is redistributed here.

The input table itself is not in this repository. It was built from the 1000 Genomes
trio HG00542, HG00543 and HG00544 (CHS), whose data is released without embargo and
whose donors consented to open public release of de-identified genetic data. If you use
these examples, cite the project:

> The 1000 Genomes Project Consortium. A global reference for human genetic variation.
> *Nature* 526, 68–74 (2015). https://doi.org/10.1038/nature15393

No patient data from any other source appears here, and `.gitignore` keeps variant
tables, VCFs and alignments out of the repository by default.

## Licence

MIT — see `LICENSE`.

## Requirements

`pandas`; `openpyxl` for `.xlsx` input. No other dependency — the reference comes over
HTTP or from a plain FASTA.
