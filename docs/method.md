# Design method

How each assay is chosen, and what is checked before it is called OK.
[← back to the README](../README.md)

## Targets

1. **Exon structure** — the **MANE Select** transcript (RefSeq NM reported), from the UCSC `mane`
   track, one request per chromosome; Ensembl REST only for a transcript you name in `genes.txt`,
   a gene with no MANE transcript (Ensembl canonical is then used), or a row the track cannot
   provide. This is the exonprimer-batch code, unchanged, so both tools number exons identically.
2. **One target per coding exon** — its coding part by default (`--target coding`), or the whole
   exon (`--target full`). Non-coding exons are not targeted. Exons are numbered by their rank in
   the transcript.
3. **Custom regions** — each line of `regions.txt` (`NAME chr:start-end`, up to 50 kb) is one more
   target, handled exactly like an exon: the region is both the target and the "exon".

## Where the amplicon may sit

The design is meant for **genomic DNA** — confirming an exon deletion or duplication, for instance
— so what matters is that the amplicon interrogates the target:

- the amplicon must cover at least **40 target bases** (`--min-overlap`), or the **whole target**
  when it is shorter than that;
- the primers may sit anywhere in the exon or up to **100 bp into the flanking intron**
  (`--flank`), and the **lowest Primer Express penalty wins**, wherever it sits — as Primer Express
  ranks an exon pasted with its flanking intron. On equal penalty, a pair entirely inside the exon
  (placement `exonic`) comes before one that reaches into the intron (`spanning`). An exon shorter
  than the minimum amplicon, 50 bp, is always spanned, and the amplicon then contains all of it.

A spanning amplicon is not a warning — it is noted, because a deletion that removes only the exon
and not the primer sites is still detected, but a breakpoint inside the flank would be read
differently.

A **custom region** is what you chose to target: its pair stays inside it, and reaches into the
flanking sequence only when nothing fits there.

## Primer rules and penalty

Primer3 is run to reproduce Primer Express — its rules, its Tm and its penalty, measured on its
output (see [Primer Express](primer-express.md)):

| | value | flag |
|---|---|---|
| primer Tm (Primer Express formula) | 58–60 °C (± 0.06 °C, the formula's precision) | `--tm`, `--tm-formula` |
| primer length | 16–30 nt, 20 costs nothing | `--size` |
| primer GC | 30–80 % | `--gc` |
| 3′ end | ≤ 2 G/C among the last five bases | `--max-end-gc` |
| runs | no run of 4 G; other runs up to 6 | `--max-poly-g`, `--max-poly-x` |
| pair ΔTm | ≤ 2 °C | `--max-tm-diff` |
| amplicon | 50–150 bp | `--product MIN OPT MAX` |
| **penalty** | **5 × (amplicon − 50) + \|F length − 20\| + \|R length − 20\|**; a best pair at 100 or more is flagged | `--penalty-max` |

The penalty is Primer3's own, with weights set to give exactly Primer Express's number, so the
shortest amplicon wins: with these rules most exons get a 50–55 bp amplicon. Alternatives must
differ from each other by at least 3 bases at the 3′ end of each primer, so they are genuinely
different pairs.

**Hairpins and primer-dimers** are refused as Primer3 refuses them — any hairpin, self-dimer or
primer-dimer, anywhere or anchored on a 3′ end, whose Tm exceeds 47 °C — computed in a PCR buffer
(50 mM Na⁺, 1.5 mM Mg²⁺, 0.6 mM dNTP, 50 nM primer). In SYBR Green any dimer fluoresces, so this
is checked on every candidate. Primer3 searches pairs without these checks, one amplicon-size band
at a time from the shortest, and they are applied to its candidates afterwards with the same
thermodynamic model — many times faster than inside its search. Primer3 may reuse a primer across
the pairs it returns, so a good primer whose first partner fails a check is still paired with
others; the "3 bases apart" rule for alternatives is applied after the checks. Primer Express sets no GC clamp, and a clamp would fight the 3′ G/C rule, so none is
applied.

If nothing is found, the design is retried once with relaxed settings (Tm 57–61 °C, ≤ 3 G/C at
the 3′ end, runs one base longer, amplicon up to 200 bp, primers up to 150 bp into the intron), and
the result is flagged. The extra reach is for short exons between AT-rich introns — PTEN exon 3,
45 bp, has no pair within 100 bp on either side.

## Safeguards

**1. Common SNPs under primers.** Common variants from UCSC `dbSnp155Common` (MAF ≥ 1 % in
1000 Genomes; `--snp-maf 0.05` to raise the cut-off) are masked before Primer3. On genomic DNA
this is the safeguard that matters most for copy-number work: a heterozygous SNP under a primer
amplifies one allele less well and reads like a heterozygous deletion.

**2. Repeats.** Ensembl soft-masking (RepeatMasker, TRF, Dust) plus UCSC `rmsk`.

Design runs in tiers and stops at the first that works:

| Tier | Accepted | Status |
|---|---|---|
| `clean` | no common SNP and no repeat anywhere under either primer | OK |
| `repeat-5p` | a repeat touches only the 5′ part of a primer (3′ end in unique sequence) | Check |
| `snp-5p` | a common SNP lies under a primer, but never in its last 5 bases (`--snp-3prime`) | Check |

The full order of preference is: Primer Express settings before relaxed; `clean` before
`repeat-5p` before `snp-5p`; then the lowest penalty. So a clean pair that reaches into the
intron is preferred to an exonic pair with a SNP under it. `--strict` keeps only `clean`.

SNPs **between** the primers are listed as a note, not a warning: they do not affect
amplification, only — slightly — the melt curve.

**Rare variants under primers — listed, never avoided.** Every other variant of UCSC `dbSnp155`
(all of dbSNP 155, not only the common set) that lies under a primer of the finished design is
listed with its distance from the primer's 3′ end and its **highest frequency in the large reference
cohorts** — gnomAD genomes, gnomAD exomes, TOPMed, ALFA (dbGaP_PopFreq), ExAC, 1000 Genomes and ESP,
each ≥ 2,500 individuals ("no frequency in large cohorts" when none of them reports one). The 24
smaller dbSNP cohorts are ignored for this number: dbSNP stores one frequency per cohort but not how
many alleles it rests on, and a small cohort reports 50 % for a single allele seen once (SGDP_PRJ
"0.5/1"), meaningless next to TOPMed's 1.1 % from 2,923 carrier alleles for the same variant.
With gnomAD-scale data almost every exonic base carries some variant — 58 in the 141 bp around
ABCC6 exon 29 — mostly at 1 in 10,000 to 1 in 1,000,000, so these never change the design, the
ranking or the status: an assay with only rare variants under its primers stays **OK**. They are
there so that, for a patient whose own variant is known, you can see at once whether it falls under
a primer. On the website they are hidden until **Show rare SNPs under primers** is ticked (the
choice is remembered in the browser); the Excel workbook always has them, in two `(info)` columns. In the build they are read straight from UCSC's `dbSnp155.bb` (`--dbsnp-bigbed`): only the index
nodes and data blocks under the amplicons, in batched range requests over one connection, each
retried with a growing pause; without it, one UCSC API request per target (fine for a few genes).
`--no-rare-snps` turns the listing off.

**3. High homology.**
- Targets overlapping a segmental duplication (UCSC `genomicSuperDups`, ≥ 90 % identity, ≥ 1 kb)
  are flagged with the identity and the duplicated locus. For copy-number work this is the case
  where a specific in-silico PCR result is least reassuring: a mismatched paralog can still
  amplify.
- With `--ispcr` and `--genome-2bit`, every candidate pair (best and alternatives) is run through
  UCSC **isPcr** genome-wide, with the settings of the UCSC In-Silico PCR web tool (15 perfect
  3′ bases, products up to 4 kb). Specific pairs are moved first; off-target products are listed.
  Hits on alt/fix haplotype contigs are ignored. The GitHub workflow downloads isPcr and the
  genome automatically.
- With `--genome-2bit`, every candidate primer is also searched genome-wide for **perfect
  matches** (both strands, alt/fix contigs ignored) — what SNPCheck reports as a primer that
  "aligns to other regions".
  - **Other perfect sites are information** (a note, the assay stays OK). A primer bound alone
    elsewhere is only copied linearly; it gives no exponential product unless a partner primer
    faces it nearby, and the forward + reverse case is exactly what isPcr checks.
  - **A product made by one primer alone** — two of its perfect sites facing each other within
    4 kb (an inverted repeat) — is a real second product, which isPcr's forward + reverse search
    does not look for: the pair is ranked down and, if it stays best, flagged **Check**.
  - Example: `ABCC6_qE29F` also matches perfectly at chr18:73,447,803–73,447,821, with no
    partner nearby — listed, OK.
  - The scan is one vectorised pass over the `.2bit` (16-mer codes of the primers' 3′ ends, then
    a base-by-base check), about 1–2 minutes per build job; `--no-primer-hits` skips it.

## Status

An assay is **OK** only if it is `clean`, designed within the Primer Express rules with a penalty
under 100, outside segmental duplications and — when checked — gives exactly one in-silico PCR
product, at the target. Otherwise it is **Check**, with the reasons listed. A target with no pair at all is
**FAIL**, with Primer3's own explanation of what it rejected.
