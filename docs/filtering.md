# VCF filtering & harmonization

Each step is a parameterized command backed by `bcftools`/`bedtools`, reporting
before/after variant counts.

```bash
plasgenomicsutils caller_pass_filter --input in.bcf --output 01.bcf         # the caller's own FILTER column
plasgenomicsutils hard_qc_filter --input 01.bcf --output 02.bcf            # QD/MQ/SOR/RankSums
plasgenomicsutils singleton_filter_add_ads --input 01.bcf --output 02.bcf  # drop singletons, add FORMAT/ADS
plasgenomicsutils tandem_repeat_mask --input 02.bcf --output 03.bcf        # --bed defaults to builtin:pf3d7_tandem_repeats
plasgenomicsutils core_region_filter  --input 03.bcf --output 04.bcf       # keep core genome
plasgenomicsutils paralog_mask        --input 04.bcf --output 05.bcf       # drop paralog/multigene families (optional, see Pipeline)
plasgenomicsutils filter_ad_regenotype --input-vcf 05.bcf --output-vcf 06.bcf  # clean low AD, re-genotype
plasgenomicsutils spanning_del_filter --input 06.bcf --output 07.bcf       # `*` -> missing, then drop the allele
plasgenomicsutils biallelic_snp_filter --input 07.bcf --output 08.bcf --no-biallelic  # SNPs only; keep multiallelic ones
plasgenomicsutils sample_coverage_filter --input 08.bcf --output 09.bcf
plasgenomicsutils locus_missingness_filter --input 09.bcf --output 10.bcf
plasgenomicsutils maf_filter --input 10.bcf --output 11.bcf --maf-min 0.02 --maf-max 0.98
```

### The callset keeps multiallelic SNPs

`biallelic_snp_filter` asks two separate questions, and the shipped default now answers them
differently: **SNPs only, yes; one ALT per record, no.**

A site with three alleles is where independent origins sit. At *pfpx1* codon 384, D384A,
D384G and D384Y arose separately, and `-M2` deletes exactly those sites. Everything this
pipeline feeds can read them:

| consumer | how |
|---|---|
| `hmmibd-rs` | models a per-allele frequency vector; `--max-all` defaults to 8 |
| Fws | `1 - sum(p^2)` over every allele, at both levels |
| `maf_filter` | `INFO/MAF`, the second-most-common allele |
| the QC filter here | SOR and the `*BZ` effect sizes pool every ALT |
| `singleton_filter_add_ads` | carrier counts are per ALT |

Pass `--biallelic` (or `"biallelic": true` in the config) when the consumer genuinely needs
one ALT per record. The R package's `load_genotypes()` still does, until its backend is
replaced — it reports how many records it skipped, so the loss is visible, but it is a loss.

The whitelist does **not** rescue a multiallelic record from `--biallelic`. Letting one
through would break anything downstream relying on the file being biallelic, silently and far
from here. Instead the run says which whitelisted records the step removed, so a resistance
codon that turns out to be multiallelic announces itself at the moment it goes:

```
     WARNING: 1 whitelisted record(s) were removed by biallelic_snp_filter, which does not
     honour the whitelist.
       Pf3D7_13_v3:1725591 A>C,G
```

### `*` alleles: `spanning_del_filter` (off by default)

A `*` in ALT says a deletion called somewhere else covers this position in some samples.

**`--snps-only` drops every record carrying one.** It asks for sites where every sample has a
base to compare, and `A > *,T` is not one however well T behaves: part of the cohort has no
sequence there at all. Keeping it would make `--snps-only` mean two different things
depending on whether the overlapping deletion happened to be called.

**`spanning_del_filter` is how you keep those sites**, and it is worth more than it looks.
It recodes the deleted calls as missing and drops the allele, after which the record really
is a clean SNP and passes `--snps-only` normally. Measured on the shipped Pf7 fixture, after
trimming alleles no genotype carries:

| SNP panel from `--snps-only` | records | of which multiallelic |
|---|---|---|
| as-is | 577 | 50 |
| after `spanning_del_filter` | **755** | 64 |

So the step adds 178 records — **31% more SNPs** — because a `*` sitting beside a real SNP is
common in a joint callset and would otherwise take the whole record with it.

**A singleton `*` is handled earlier, by `singleton_filter_add_ads`.** That step blanks the
calls naming a `*` carried by `<= --min-samples` samples and trims the allele off, in both
its record-level and its per-allele mode. The reasoning is the singleton filter's, not this
one's: a deletion in one sample out of hundreds is a private observation like any other
singleton, and leaving it on the record costs a SNP that everyone else carries. A `*` with
more carriers than that is untouched and is this step's call.

**Re-genotyping can put a singleton `*` back, so it cleans up after itself.**
`filter_ad_regenotype` re-derives genotypes from the cleaned allele depths, which moves the
carrier counts the singleton step judged: an allele it saw with two carriers can have one
afterwards. Its `singletons` param applies the same rule again to the genotypes that will
actually be filtered, without adding a step to the chain, and defaults to `"star"` — the step
that creates the problem is the one that fixes it. On a 249-sample *P. falciparum* callset
this recovered a further 330 SNP records that a surviving lone `*` would have taken out of
the panel. Set `"singletons": "none"` to skip it, `"real"` or `"all"` to widen it.

**It is still off by default**, because the recode discards a real observation. A `*` is a
confident statement that the sequence is absent, not a failure to call: a site with 20 deleted
samples and 5 carrying a variant comes out reading as though 20 samples could not be
genotyped. In *P. falciparum* that weighs heavier than elsewhere, since across the dimorphic
regions a deletion is frequently the *other haplotype* rather than a dropout, and which
samples carry it is a result. Turn it on when the question is about the variants of the
**non-deleted** strains and the deletion itself is not the subject.

The cost is bounded and reported per run. At the 369 fixture records where `*` sits beside
real alleles, a mean 17.2% of called samples carry it; 77% of those records lose under a
quarter of their samples, and none loses more than 90%. A call is nulled slot by slot, so
`*/T` becomes `./T` and keeps the `T` it does carry — 14.5% of the fixture's `*` calls are
partial like that. Only a call naming nothing but `*` goes fully missing. Because the loss
shows up as missingness at sites that still look healthy in the variant counts, run
`locus_missingness_filter` after this step, not before.

### How `*` is counted

A record carrying a `*` is its own class, `spanning_del`, whatever its other alleles read —
so the tally agrees with the filter rather than promising SNPs that `--snps-only` then
removes. On the shipped fixture, post-trim, that is 1,617 of 3,123 records: routinely the
largest class in a joint callset, which is why it is named rather than left to share `other`
with symbolic alleles and breakends.

Region masks (`tandem_repeat_mask`, `core_region_filter`, `paralog_mask`) take `--bed`,
a plain path or a bundled asset via `builtin:<name>` (`pf3d7_core_regions`,
`pf3d7_paralog_genes`, `pf3d7_tandem_repeats`).

## Non-variant records come first

Calling a region list reports every position in it, so a callset carries a record wherever
a sample is simply reference (`ALT` is `.`). `no_alt_filter` removes those in their own
step, before any QC rule, so `variant_counts.tsv` keeps the two reasons apart — how many
positions had nothing to call, and how many real variants failed quality:

```
  input                      437
  no_alt_filter              275     <- 162 positions were non-variant
  caller_pass_filter         275     <- nothing the caller had flagged
  hard_qc_filter             175     <- 100 variants failed QC
```

**This is not cosmetic: the bias statistics are computed whether or not an ALT was
called.** A non-variant record still carries `FS`, `RPBZ`, `MQBZ` and the rest, describing
the non-reference reads that were present but not called — so a hard QC rule removes
non-variant records on its own, and without this step those removals are silently mixed in
with the failing variants. On a real 400-position region list, QC took out 41 of 162
non-variant records: 31 for strand bias, 22 for read position, a few for mapping quality.

Those are positions where non-reference evidence exists but is biased enough that no ALT
was called — arguably where a reference call is least safe. `--keep-no-alts` (or
`"params": {"keep": true}`) passes them through instead, for a fill-in workflow where
"this sample is reference here" is the answer being sought; they are counted either way.
In the default chain the end result is the same, since `biallelic_snp_filter` drops
non-variant records later regardless — what changes is where they go and what the counts
tell you.

## Substitutions GATK wrote as indels

HaplotypeCaller assembles a haplotype and aligns it to the reference with Smith-Waterman
scored at match 200, mismatch -150, gap open -260, gap extend -11. Under those weights an
insertion plus a deletion often scores above the mismatches they stand for, so a multi-base
substitution arrives as two indel records. The *pfcrt* CVIET haplotype — `ATG AAT AAA` to
`ATT GAA ACA` across codons 74-76 — comes out as `403618 A>AT`, `403622 AT>A` and
`403625 A>C`, where three mismatches score 150 and the two gaps score 458. Nothing in GATK
then asks whether the gaps cancel, so an SNP-only chain keeps K76T and drops codons 74 and
75.

GATK does record that they belong together: every carrier has the same `PID` on all three,
the physical phasing from the assembled haplotype. `resolve_shifted_indels` groups records
by `PID`, rebuilds each sample's haplotypes over the cluster, and where every haplotype is
reference-length replaces the cluster with one SNP record per changed base. A cluster with
a net length change is a real indel and is left alone, as is one wider than `--max-span`
(50 bp). Derived records carry `AD`/`DP` and INFO from the nearest source record and
`INFO/SHIFTED` naming the sources; `PL`, `GQ`, `PGT`, `PID`, `PS` and `SB` are dropped.
A sample heterozygous at two or more of a cluster's records with no `PGT` to phase them
cannot be laid out, and writing it missing would take a genotype from a sample that has
reads there. `max_unresolved` is how many such samples a rewrite may cost; a cluster that
would cost more is left exactly as it was. The trade is very uneven, which is what sets
the default at 1: on the same cohort 195 of 491 clusters cost nothing and give 1,495 SNPs,
the next 60 cost one sample each and give 458 more, and the 87 worst cost over 25 samples
each for 332 SNPs between them. Set 0 to never write a missing genotype at all.

**It runs first, right after `no_alt_filter`, and the position is the point.** A cluster
only balances while all of its records are present, and every later step removes some of
them. On a 249-sample sWGA cohort, run first it found 491 resolvable clusters worth 3,032
SNPs; run after the QC and repeat steps, 47 worth 251. At the default `max_unresolved` of 1 it
rewrites 255 of those clusters, for 1,953 SNPs, at a cost of 60 genotypes out of ~122,000.

This is not a corner case. In that cohort, before any filtering, 6,947 phase groups are
balanced, 2,784 rebuild into equal-length substitution blocks, and 920 are tight
one-insertion-one-deletion blocks in the core outside tandem repeats, together hiding 2,492
SNPs.

A callset without `FORMAT/PID` — not GATK's, or phasing stripped — is passed through with a
note. The step needs the reference FASTA for the bases between a cluster's records and
takes it from the header's `##reference` line unless `--reference` is given. A pipeline run
checks this **before any step writes**, so a missing reference fails in the first second
rather than at step nine:

```
ERROR: step 'resolve_shifted_indels' has no reference: none was given and the callset's header names none
  It rebuilds a cluster's haplotypes from the reference bases between its records, so it
  cannot run without one. Set "reference" in the step's params (or --reference when
  running the step alone), or disable the step with "enabled": false.
```

The check is skipped where the step has nothing to do (no `FORMAT/PID`) or is disabled, so
a bcftools callset is never refused for want of a reference it would not read.

## The caller's own FILTER column is its own step

A joint callset arrives with the caller's verdicts already in `FILTER`: Pf7's VQSR tranches
and `Low_VQSLOD`, its region classes (`SubtelomericHypervariable`, `Mitochondrion`, ...),
`MissingVQSLOD` on the contigs VQSR never scored. `caller_pass_filter` keeps the records
whose `FILTER` is `PASS` or `.` and counts what it removes **by flag**, so "the caller had
already flagged all of it" is something the log says:

```
[02] caller_pass_filter -> 02_caller_pass_filter.bcf
NOTE: 19 record(s) removed on the caller's own FILTER (MissingVQSLOD;Mitochondrion: 19)
     variants: 0
     no variants remain after [02] caller_pass_filter; 13 later step(s) not run
```

`"allow"` lists flags to tolerate — a record whose flags are *all* allowed is kept.
`["MissingVQSLOD", "Mitochondrion", "Apicoplast"]` keeps the organelle records a nuclear
VQSR model could not score. `"enabled": false` keeps everything the caller flagged and lets
the metric thresholds decide.

When the caller's verdicts are not wanted at all — a VQSR model trained on the wrong data,
region classes this chain re-derives from its own BEDs — `--reset-filter` (or
`"reset_filter": true` in the config) clears the FILTER column on every record before the
chain runs. It is a step `00` with its own output and tally row, and it reports what it
cleared by flag, so the decision leaves a trace:

```
[00] reset_filter -> 00_reset_filter.bcf
NOTE: FILTER cleared on every record; 19 carried a caller flag (MissingVQSLOD;Mitochondrion: 19)
```

`caller_pass_filter` then finds nothing to act on and says so. The finer tool is its
`"allow"` list; the reset is the blunt one.

`hard_qc_filter` judges on its metrics alone and **does not act on the FILTER column**. It
used to, by selecting `PASS` after applying its thresholds — which enforced the caller's
flags silently, as though they were its own metrics, and emptied any callset the caller
had flagged throughout with no word as to why. It now reports the flags it left in place:

```
NOTE: 6 kept record(s) carry a FILTER set by the caller (MissingVQSLOD;Mitochondrion: 6);
      hard_qc_filter judges on its own metrics and does not act on those -- caller_pass_filter does
```

On a Pf7 callset the two steps in sequence keep exactly what the old single step kept; the
difference is that the FILTER-only removals are now their own number in `variant_counts.tsv`.

## When a step removes everything

A step that leaves no variants stops the run. The later steps are listed as `not run (no
variants remain)` in the log and in `variant_counts.tsv`, no SNP panel is written, and the
exit is clean. Before this the chain carried on: a sample-coverage rule over zero loci
dropped every sample, and a callset with no samples has lost the FORMAT tags the next step
reads, so the run died two steps later on `the tag "ADS" is not defined` — an error about
the wrong thing.

## What the callset looks like at the end

The chain ends with two report steps that change nothing. `sample_summary` is one row per
sample: the coverage columns `sample_coverage_filter` decides on and the Fws columns
`fws_filter` decides on, side by side, with `would_drop_coverage` / `would_drop_fws` saying
what those filters *would* do at their thresholds. `variant_summary` is the records by
class and, within each class, by how many ALT alleles they carry, as counts and as fractions
of the callset and of the class:

```
[16] sample_summary (report) -> 16_sample_summary.tsv
     351 sample(s): median fraction covered 1.000, 0 under 0.8; Fws scored for 351 over 617 site(s), median 0.998, 348 monoclonal at >= 0.95
[17] variant_summary (report) -> 17_variant_summary.tsv
     617 record(s): snps 617 100.0% (biallelic 591 95.8%, triallelic 26 4.2%)
```

They exist because the filters that would say these things are the ones most often switched
off, and they only speak for the samples they drop. `FORMAT/ADS` is added on a temporary
copy when the input lacks it. Both are also commands (`sample_summary`, `variant_summary`)
for any callset.

## The frequency floor, and where the variation actually is

The default floor is **1%**, not 2%. The floor a callset is *stored* at should be the most
permissive one any downstream analysis wants, because a stricter filter is one command away
on a 1% callset and impossible on a 2% one once the sub-floor records are gone.

`maf_spectrum` runs just before the filter and says what each choice would cost:

```
ALL (n=249, 96,677 records): 1% 59,736 (62%), 2% 37,598 (39%), 5% 19,567 (20%), 10% 12,829 (13%)
```

The *P. falciparum* site frequency spectrum is steep enough that round numbers move more of
the panel than they look like they should: 2% keeps 39% of the records and 1% keeps 62%. The
extra band sits at roughly three carriers of 249. With `--meta` and `--group-col` the
spectrum is also computed per group, because a grouped floor keeps a record when **any one**
group clears the bar, and an allele at 10% in one country and absent in another is 5%
pooled.

**What the two floors do downstream**, measured on a 249-sample cohort with the same
upstream chain:

| | 1% panel | 2% panel |
|---|---|---|
| SNPs | 59,736 | 37,598 |
| informative sites per IBD pair | 7,212 | 6,745 |
| background IBD (unrelated pairs) | 0.0142 | 0.0175 |
| SNPs per IBD segment | 50 | 38 |
| SNPs after LD pruning (PCA) | 22,556 | 17,218 |
| correlation of PC1-5 between panels | 0.95 – 0.99 | |

Pairwise IBD agrees closely between the two (Pearson 0.986), and the highly related pairs are
identical. What changes is the **background**: at 1% the IBD fraction between unrelated pairs
falls by about a fifth, and it falls for 90% of those pairs, because rare alleles discriminate
true IBD from identity by chance. Segments are also better supported, 50 SNPs each against
38. For PCA the two panels give the same top five components; LD pruning removes a larger
share of the 1% panel (62% against 52%), which is the extra rare variants being the
correlated lineage markers they were expected to be. So the 1% floor helps IBD, is neutral
for PCA, and the analyses that want a stricter floor should apply their own.

## Filtering a superset callset as though it were the cohort

An allele frequency, a missingness rate and a carrier count are properties of *who is in
the file*. Call 249 samples and a locus clears a 2% floor; call the same 249 inside a
cohort of 374 and the extra samples dilute it below the floor, so the locus is gone —
even though nothing about those 249 changed. Running the chain twice and whitelisting the
smaller run's loci works, and is a lot of redundant computation.

`stat_samples` names the analysis cohort inside the larger callset. The steps whose verdict
is a cohort statistic then judge each locus on that cohort while **keeping every sample's
genotypes**:

```bash
plasgenomicsutils filter_pipeline --input all.bcf --config config.json \
  --outdir out --stat-samples cohort.txt
```

```json
{"stat_samples": "cohort.txt", "steps": [...]}
```

It applies to `singleton_filter_add_ads`, `locus_missingness_filter` and `maf_filter`, and
each takes `--stat-samples` on its own too. `sample_coverage_filter` and `fws_filter` are
deliberately excluded: they judge *samples* rather than loci, so "whose statistic decides"
does not arise — restrict those by giving them fewer samples.

Under the hood the callset is subset with `bcftools view -S`, which removes samples and
never records, the statistics are computed there, and they are carried back onto the full
callset by `bcftools annotate` matching on `CHROM,POS,REF,ALT` into `_SUB`-suffixed INFO
tags. So a record is judged by its own subset statistic and no neighbour's, and the suffix
means a subset-computed number can never be mistaken for the cohort's own.

**What it recovers, and what it cannot.** On a 374-sample callset containing a randomly
chosen 249, the 249-only run ended with 37,598 loci and the plain 374 run with 34,407,
5,446 of the smaller run's loci being absent from the larger. Judging the last steps on the
249 recovers 4,566 of them. The rest are not a statistics problem: at those positions the
374 callset carries extra ALT alleles the 249 never had, so the record is genuinely a
different record (`C>T` against `C>T,G`), and no choice of whose frequency decides will
make the two agree.

## Hard QC on a bcftools callset

`hard_qc_filter` defaults to GATK's metrics — `QD`, `MQ`, `SOR`, `MQRankSum`,
`ReadPosRankSum` — none of which a `bcftools mpileup | bcftools call` VCF contains.
`--caller bcftools` asks the same questions of the tags bcftools writes instead:

| the question | GATK | bcftools |
|---|---|---|
| is the variant only on one strand? | `SOR > 3` | `SOR > 3`, computed from `ADF`/`ADR` |
| does the variant sit at the ends of reads? | `ReadPosRankSum < -5` | `abs(RPBZ) > 5`, `abs(SCBZ) > 5`, each with effect `> 0.15` |
| are the reads carrying it poorly mapped? | `MQRankSum < -5`, `MQ < 55` | `abs(MQBZ) > 5`, `abs(MQSBZ) > 5`, each with effect `> 0.15`; `MQ < 55` |
| is the call weak for its depth? | `QD < 10` | `QUAL/INFO/DP` (off by default — see below) |
| — | — | `abs(BQBZ)` (with effect), `MQ0F` (optional extras) |

```bash
plasgenomicsutils hard_qc_filter --caller bcftools --input in.bcf --output 01.bcf
```

As a pipeline step, `caller` is written into `--emit-default-config` at its default so it
is discoverable rather than something you have to know exists:

```json
{"name": "hard_qc_filter", "params": {"caller": "bcftools"}}
```

**The `*BZ` tags are two-sided**, and getting that backwards silently keeps the records it
should drop. GATK's rank sums are signed so that one direction is the artifact, and the
usual filter is one-sided; bcftools documents its z-scores as "closer to 0 is better", and
a variant stacked at read ends turns up as either sign, so these are tested on `abs()`.

### Strand bias is measured, not tested

bcftools writes `FS`, a Fisher p-value for strand bias — but a p-value answers *am I sure
there is a skew*, and that answer turns yes for any skew at all once enough reads are
pooled. `FS` is computed over every sample at once, so a fixed cutoff means something
different in a callset of 20 samples than in one of 400: the same site, called from the
same reads, moves toward the cutoff purely because more samples carry it.

So the strand-bias test is `SOR`, GATK's strand odds ratio, which measures **how big** the
skew is and does not move when a cohort grows. bcftools writes no `SOR`, so it is computed
from the 2×2 table in `INFO/ADF` and `INFO/ADR` and compared at the same `> 3` GATK uses —
one threshold that means the same thing in either mode.

`--strand-bias-p` adds `FS` back if you want a significance test as well. Two things to
know before relying on it: at a few hundred samples it rejects sites with no meaningful
skew at all, and `INFO/FS` is a 32-bit float, so any p below about `1e-38` is stored as
exactly `0.0` — a genuinely one-strand artifact and a merely deep site become the same
number in the file.

The same caution applies to the `*BZ` tags, and they get the same treatment. Each is a
Mann-Whitney z-score comparing two groups of reads pooled over every sample at the site —
ref against alt for `RPBZ`, `SCBZ`, `MQBZ` and `BQBZ`, forward against reverse for `MQSBZ` —
and a z-score grows with the reads behind it: the same modest shift in read position
scores z = 1 in one sample and z = 30 pooled over 400. So a z only counts when the **effect
size** behind it, which does not move with depth, is also above `--bias-eff` (default 0.15):

    eff = |z| * sqrt((n1 + n2 + 1) / (12 * n1 * n2))

with `n1`, `n2` the two groups' read counts from `INFO/ADF` + `INFO/ADR`. It is how far
*P(a read from one group ranks above a read from the other)* sits from 0.5, so 0.15 is a
65:35 split (rank-biserial correlation 0.3). Multiply every count by the same factor and it
is unchanged, exactly as SOR is.

The effect is a *qualifier* on the z, not a replacement, because it is noisy where the z is
not: at a single sample's depth a shift of 0.15 is within sampling error, and a threshold on
the effect alone fails four times as many low-depth sites as the z does, all of them noise.
Requiring both is the z rule where reads are few (z = 5 at 100 reads per allele already
implies an effect of 0.2) and the effect rule where reads are many, and there is no depth at
which it is stricter than the z alone. On a 374-sample sWGA callset the read-position z was
failing 64–73% of sites above 8,000 pooled reads; with the effect required as well it fails
18–20%, the same rate as at lower depth. `--bias-eff none` restores the plain z tests.
The evidence behind this, with figures and the data to regenerate them, is kept outside
the package (`investigations/bias_eff/` in the project's home directory).

This is a bcftools-mode fix, and GATK mode does not need it: in the GVCF workflow
GenotypeGVCFs combines `ReadPosRankSum` and `MQRankSum` across samples as the **median of
the per-sample z-scores**, which cannot grow with cohort size (checked against the GATK
source and two joint-called callsets, where the largest |ReadPosRankSum| over thousands
of sites was 5.2). `--caller gatk` therefore keeps its plain thresholds. A multi-sample
VCF from HaplotypeCaller run directly on many BAMs, with no GVCF step, does pool reads and
would inflate; none of the project's callsets are of that kind.

**`QD < 10`** (was 20 before v0.3.2). QD is QUAL over the reads of the non-reference
samples, so depth cancels out of it; the 20 was mostly removing thinly covered sWGA sites by
proxy, which the missingness and coverage filters do directly. The evidence is in the
project's `investigations/qd_threshold/`.

**`QD` does not carry across.** bcftools QUAL is not on GATK's scale — a clean 40x site
called at QUAL 222 has `QUAL/DP` of 5.6, so reusing GATK-mode's `QD < 10` would throw away a
good callset. It is therefore off by default under `--caller bcftools`; pass `--qd` to set
it on a scale you have checked. Every threshold takes `none` to switch that test off.

### Calling so the tags are there

`call_variants` runs `bcftools mpileup | bcftools call` asking for exactly what the filter
reads, so the two cannot drift apart:

```bash
plasgenomicsutils call_variants --ref Pf3D7.fasta --bam-list bams.txt \
  --regions crt_region_snps.bed --threads 8 --output crt_snps.bcf
```

**`--threads` splits the region list, it does not thread bcftools.** `bcftools mpileup
--threads` only parallelises compression; the pileup itself is one core, so the way to use
a machine is a job per chunk of regions. With `--threads 8` a 400-region list is split into
8 chunks of 50, called concurrently, then indexed and `bcftools concat`-ed back into one
file. `--chunk-size` sets a fixed size instead, which evens out uneven regions at the cost
of more jobs. Without `--regions` there is nothing to split and it runs a single job.

Splitting is not quite bit-for-bit, and it is worth knowing how. The same positions come
out, with the same genotypes, depths, allele depths and bias statistics; **QUAL can move by
a few points at a handful of records** — indels, and the odd SNP beside one — because
mpileup derives indel likelihoods and BAQ from the reads around a position, and which
neighbours share a chunk changes with the split. That is `bcftools mpileup -R` itself, not
this wrapper: cutting a region file in half by hand and concatenating reproduces it exactly.
Nothing downstream here reads QUAL, but a QUAL cutoff of your own is the one thing affected.

Calling emits **all sites in the regions**, not just variants, since a region list is
usually a list of positions to fill in and a reference call there is the answer. Pass
`--variants-only` for whole-genome calling.

**Hundreds of BAMs on a network filesystem need `--bam-batch`.** Every region job opens
every alignment, so 600 BAMs over 5 jobs is 6,000 open files (BAM plus index) against one
NFS server at once, and the run stalls in I/O rather than computing. `--bam-batch 100`
caps that the way the CNV pipeline's Fws step does: the alignments are cut into contiguous
groups of at most 100, one job runs per group and region chunk, and no more than
`--threads` x 100 are open whatever the cohort size.

```bash
plasgenomicsutils call_variants --ref Pf3D7.fasta --bam-list bams.txt \
  --regions crt_region_snps.bed --threads 8 --bam-batch 100 --skip-indels \
  --output crt_snps.bcf
```

The groups are called separately, so a group where no sample carries an ALT does not
emit it and the group callsets disagree on alleles. `harmonize_bcf`'s machinery puts them
back on one allele set -- an allele a group never saw gets AD 0 for that group's samples,
which is what its pileup found, and genotypes are re-indexed rather than re-called -- and
`bcftools merge` joins them. What comes out is checked against the joint call in the
tests: **the same genotypes, AD/ADF/ADR and INFO read counts (AD, ADF, ADR, DP, DP4) for
every sample**, in the same sample order, with the ALTs in alphabetical rather than
bcftools' order. What the split does change:

* **The per-site statistics are combined by rule, not computed over all reads.** bcftools
  computes `RPBZ`, `MQBZ`, `MQSBZ`, `SCBZ`, `BQBZ`, `FS`, `MQ` and QUAL over the reads it
  has, and with the reads in different groups there is no recovering the pooled value.
  The merge keeps the smallest `FS` (a p-value, so the most significant) and averages the
  z-scores and quality summaries. A z pooled over all the reads would grow with the number
  of groups (roughly sqrt(G) for the same effect), so these lean towards *keeping* a site
  under `hard_qc_filter`; the effect-size guard (`--bias-eff`, from ADF/ADR) is on the
  exact counts and unaffected, as is SOR.
* **SNP-only output, and `--skip-indels` is required.** Harmonizing is SNP-only, so
  indel records could only be called and then dropped. Rather than let them vanish
  unannounced, `--bam-batch` on a cohort larger than the batch is an error without
  `--skip-indels`; passing it is the acknowledgement, and the groups do not spend time
  computing indels either.
* **No PL.** A likelihood for a genotype a group never scored does not exist, so the field
  is dropped. Nothing in this package reads it.
* **With `--variants-only`**, a site that is variant in one group and reference in another
  is emitted only by the first, so the other group's samples come out with missing
  genotypes there. Calling a region list without `--variants-only` (the default) is exact.

A cohort no larger than the batch is one group and calls exactly as without the option.
`--keep-chunks` keeps the per-group callsets, harmonized and not, for inspection.

Chunks keep the extension of the file they came from, because **bcftools reads the
coordinate convention off it** — a `.bed` is 0-based half-open, anything else is 1-based
`CHROM POS`. Splitting a `.bed` into extensionless pieces would silently shift every region
by one base.

**Samples are named after their files.** One BAM per sample is the usual arrangement, so
`--ignore-RG` is on by default: each alignment is one sample whatever its read groups say.
bcftools then names each sample after the *path* it was given, so the last step renames
them to the file name with `--sample-suffix` removed -- `.bam` by default:

| BAM | default | `--sample-suffix .sorted.dup.pf.bam` |
|---|---|---|
| `/tank/wgs/17017-227227.sorted.dup.pf.bam` | `17017-227227.sorted.dup.pf` | `17017-227227` |

Pass the whole trailing part you want gone. A suffix that would leave two samples with the
same name is an error, raised **before** any calling starts rather than after an hour of
it. `--no-ignore-rg` reads names from the RG `SM` tags instead, and `--no-rename-samples`
keeps the path-derived names. `--dry-run` prints the commands without running them.

The equivalent by hand, if you would rather drive it yourself — most of what the filter
reads is written by default, but `FS`, `ADF`/`ADR` and `SCR` have to be asked for:

```bash
bcftools mpileup -f REF.fa \
  -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP,FORMAT/SP,FORMAT/SCR,INFO/AD,INFO/ADF,INFO/ADR,INFO/FS,INFO/SCR \
  IN.bam -Ou | bcftools call -m -Ob -o OUT.bcf   # add -v for variants only
```

`RPBZ`, `SCBZ`, `MQBZ`, `MQSBZ`, `BQBZ`, `MQ0F`, `MQ` and `DP` come out of `mpileup`
anyway and cannot be requested explicitly. If a callset is missing what a threshold reads,
the step **stops and names the tags** rather than running: a bcftools comparison against an
absent tag is simply false, so the filter would otherwise keep every record and report
nothing wrong.

`ADF`/`ADR` are worth having beyond this step — they are what
[`strand_bias_scan`](commands.md) reads to flag SSE fake-het artifacts per site, and
`FORMAT/SP` is the per-sample version of the same question.

### Whitelisting regions from a region filter

All three take `--keep-bed`: a BED of regions to keep whatever that filter says. Use it when a
mask is right in general but wrong somewhere specific — a few positions inside a tandem repeat
that are known to be real, or a gene the paralog list catches but you trust.

```bash
plasgenomicsutils tandem_repeat_mask --input 02.bcf --output 03.bcf \
  --keep-bed keep_these.bed
```

It is region-based, so one line covers a whole gene without enumerating its variants:

```
Pf3D7_05_v3	958000	962200	pfmdr1        # every variant in the gene survives this filter
Pf3D7_07_v3	403623	403626	pfcrt-AA76    # or just one codon
```

Three things worth knowing:

- **This exempts a variant from that one rule only.** Whitelisted variants still face every
  other filter in the chain — QC, re-genotyping, coverage, MAF. It is not a "keep no matter
  what" list.
- **The BED is 0-based half-open**, like any BED, and unlike a VCF `POS`. Getting that wrong
  shifts everything a base, so each filter reports how many variants the whitelist actually
  rescued and warns when the answer is zero — a silent no-op is otherwise indistinguishable
  from success.
- **A whitelisted region rescues whole records.** Overlapping any part of a record is enough,
  so a one-base entry keeps a variant whose `REF` is longer than one base (`bedtools` sizes a
  record as `[POS-1, POS-1+len(REF))`, which reaches past a single position).

In the pipeline config it is just another param:

```json
{ "name": "tandem_repeat_mask",
  "params": { "bed": "builtin:pf3d7_tandem_repeats", "keep_bed": "keep_these.bed" } }
```

#### Building one from amino-acid positions

Residue numbers are usually how these exceptions are known ("*pfpx1* 1701 and 1705 are fine").
`aa_intervals()` in `plasgenomicsutilsR` converts them, and its default output is already
0-based half-open — the BED convention — so it can be written straight out:

```r
cds <- read_gff_cds(paste0("https://ftp.ensemblgenomes.ebi.ac.uk/pub/protists/release-63/",
                           "gff3/plasmodium_falciparum/",
                           "Plasmodium_falciparum.GCA000002765v3.63.gff3.gz"))
codons <- aa_intervals(data.frame(transcript_id = "pfpx1", aa_position = c(1701, 1705)), cds)
write.table(codons[, c("chrom", "start", "end", "name")], "keep_these.bed",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
```

Do not pass `one_based_output = TRUE` here — that is for numbers you quote in text, and would
put every interval one base off. If a codon straddles an intron its `start`/`end` span the
intron too (`spans_intron` flags it), which for a whitelist only means exempting a little more
than the three bases; use `codon_positions` if you want exactly the coding bases.

!!! note "Step order depends on your input"
    For an already-biallelic core-SNP callset the default order works. For a raw,
    multiallelic joint callset, run `biallelic_snp_filter` **before**
    `singleton_filter_add_ads` (whose `FORMAT/ADS` and the downstream MAF assume
    biallelic sites). MAF filtering is per-population — run once per cohort.

## AD cleaning and re-genotyping

`filter_ad_regenotype` judges depth by `AD`/`ADS` (not `DP`), zeros sub-threshold
allele depths per sample, recomputes `ADS`, and re-genotypes conservatively: alleles
are ranked by depth and a heterozygote is called only when the minor allele's
within-sample frequency is ≥ `--het-min-af` (default 0.1). This preserves the
mixed-infection signal Fws/COI analyses depend on. `--restrict-to-called-alleles`
narrows the caller's existing genotypes instead of re-deriving from AD.

The default was 0.2 up to v0.4.0. That is too strict where a real minor allele sits in the
10-20% range at good depth, which a duplicated gene whose copies differ can do as easily as a
mixed infection: a *pfcrt* duplication carrier with `AD=548,118` (17.7%) came out `0/0`. Pass
`--het-min-af 0.2` to go back to the older threshold.

**Indels and `*`.** A heterozygote naming an indel or the spanning deletion `*` needs
`--het-min-af-indel` instead (default 0.2, where it always was). A low-level indel in a handful
of samples is a common sWGA artifact, and one surviving call of it makes
`biallelic_snp_filter --snps-only` drop the record, so calling indels as readily as SNPs would
throw out loci that are sound in everyone else.

**Read tiers.** One frequency cutoff treats 2 reads in 20 like 100 in 1000. `--het-tiers` (off by
default) replaces `--het-min-af` for SNP heterozygotes with a list of `MIN_AF:MIN_READS` pairs,
where a lower frequency has to bring more reads and meeting any one pair is enough:

```bash
plasgenomicsutils filter_ad_regenotype --input-vcf in.bcf --output-vcf out.bcf \
  --het-tiers 0.2:2,0.1:5,0.05:20
```

In a pipeline config the same thing is a list of pairs:

```json
{"name": "filter_ad_regenotype", "params": {"het_tiers": [[0.2, 2], [0.1, 5], [0.05, 20]]}}
```

Reads are counted on the minor allele after AD cleaning, so no tier can sit below `--min-freq`.
A count this high at a low frequency needs a deep site, and a site far deeper than the rest of
its sample can be uneven sWGA or a collapsed paralog, so look at where the added calls fall
before relying on them. Indels and `*` still go by `--het-min-af-indel`.

**Samples with no AD.** A sample whose `AD`/`ADS` is missing keeps its genotype as called, and
every other sample in the record is re-genotyped. Up to v0.4.0 one such sample passed the whole
record through untouched, so a joint callset kept the caller's own genotypes at those sites
whatever the thresholds, and at more of them the more samples it had.

**Ploidy.** The default keeps the conventional diploid coding used for *Plasmodium*
(`0/1` = mixed infection). `--ploidy {1,2}` sets it explicitly and is validated against
the input ploidy per record: a value **greater** than the input errors (genotypes and
likelihoods cannot be promoted), **equal** is fine, and **less** warns and trims. Use
`--ploidy 1` for true haploid calls (the single best-supported allele).

**Stale genotype-linked fields.** Re-genotyping writes a fresh `GT`, so a caller's
`Number=G` fields (`PL`/`GL`) from a different ploidy — e.g. a diploid `GT` forced over
hexaploid calls — become inconsistent and would break
`bcftools view --trim-alt-alleles`. `filter_ad_regenotype` blanks them to a consistent
length automatically as it writes. For files that did **not** go through re-genotyping,
`strip_stale_format` does the same on its own:

```bash
plasgenomicsutils strip_stale_format --input calls.bcf --output clean.bcf            # null only the inconsistent PL records (surgical, keeps valid ones)
plasgenomicsutils strip_stale_format --input calls.bcf --output clean.bcf --mode always --fields PL GL   # drop the fields entirely
```

`biallelic_snp_filter` applies the same surgical fix before trimming, so the default
chain never chokes on these fields.

`maf_filter` takes `--maf-min`/`--maf-max`; since the bounds are usually symmetric,
`--maf-max` defaults to `1 - maf_min` when unset (so `maf_min = 0.02` gives a `[0.02, 0.98]`
window). Set both for an asymmetric window.

**Per-group MAF.** With `--meta <table.tsv> --group-col country` (a per-sample metadata
table with a `sample` column and the group column), a site is kept if its minor-allele
frequency is ≥ `--maf-min` in **any** group. It is computed on the combined VCF — the
per-group frequencies pick the *sites* to keep, then that union is applied back to the
original, so **every sample's genotypes are preserved**. A carrier whose variant is below
the threshold *within its own group* keeps its real `0/1`/`1/1` call whenever the site is
kept via another group (and a `0/0` sample stays `0/0`) — there is no split-and-merge, so
nothing is blanked. A variant that is rare in *every* group is dropped.

```bash
plasgenomicsutils maf_filter --input in.bcf --output maf.bcf \
  --maf-min 0.02 --meta samples.tsv --group-col country
```

## Pipeline

Run an ordered, config-driven chain and tally counts per step:

```bash
plasgenomicsutils filter_pipeline --emit-default-config pipeline.json
plasgenomicsutils filter_pipeline --input in.bcf --config pipeline.json --outdir filtered/
```

Each step writes `filtered/NN_<name>.bcf` (indexed) plus a `variant_counts.tsv` tally.
Alongside the total, every row carries the **variant classes** behind it — `snps`, `indels`,
`mnps`, `mixed`, `other`, `no_alt` — so where the non-SNPs went is a column rather than a
re-run:

```
step                      count   snps  indels
input                     437     241   34
no_alt_filter             275     241   34
hard_qc_filter            194     179   15
singleton_filter_add_ads  175     163   12
tandem_repeat_mask        167     163   4
biallelic_snp_filter      160     160   0
```

A record belongs to exactly one class: `snps` means *every* ALT is a single-base
substitution, matching what `biallelic_snp_filter --snps-only` keeps. A record carrying both
a substitution and an indel is `mixed`, not counted under both — calling it a SNP is how a
mixed record slips through a SNP filter unnoticed. The breakdown costs nothing: the total
falls out of the same pass.

### The config that actually ran

`filtered/config_used.json` records the run's configuration with **every unset parameter
filled in from the step's own defaults**, so the thresholds that did the work sit beside the
results instead of in whichever version of the package was installed that day:

```json
{ "name": "hard_qc_filter",
  "params": { "caller": "bcftools", "qd": "auto", "mq": 55, "sor": 3,
              "read_pos_z": 5.0, "max_bias_z": 5.0, "strand_bias_p": "auto", ... } }
```

Steps switched off keep their entry and their defaults — what did *not* run is part of the
record too. A `_meta` block notes the package version, the absolute input path and the start
time, and is ignored on the way back in: the file is a valid config, so re-running it
reproduces the run. It is written before the first step, so a run that dies partway still
leaves the record of what it was attempting.

### Keeping the footprint down

`remove_intermediates` (or `--remove-intermediates`) deletes each step's callset the moment
the next step has read it, so a long chain over a large cohort costs one intermediate on disk
rather than all of them:

```bash
plasgenomicsutils filter_pipeline --input in.bcf --config pipeline.json \
  --outdir filtered/ --remove-intermediates
```

The input is never touched, the final callset and its SNP panel stay, and the side tables —
the tally, the config record, the coverage and Fws tables — are small and are kept whatever
this says. `variant_counts.tsv` still has a row per step, with `removed` marking the ones
whose file is gone, so the run is as auditable as it was; only the bytes are missing.

### The default chain

```mermaid
flowchart TD
    IN(["input callset — VCF / BCF"])
    S01["01 · no_alt_filter *"]
    S01a["02 · resolve_shifted_indels"]
    S01b["03 · caller_pass_filter *"]
    S02["03 · hard_qc_filter *"]
    S03["03 · singleton_counts"]
    S04["04 · singleton_filter_add_ads *"]
    S05["05 · tandem_repeat_mask *"]
    S06["06 · core_region_filter *"]
    S07["07 · paralog_mask *"]
    S08["08 · filter_ad_regenotype"]
    S09["09 · biallelic_snp_filter"]
    S10["10 · sample_coverage_filter"]
    S11["11 · locus_missingness_filter *"]
    S12["12 · maf_filter *"]
    S13["13 · fws_filter"]
    OUT(["filtered callset + SNP panel BED"])

    IN --> S01 --> S01a --> S01b --> S02 --> S03 --> S04 --> S05 --> S06 --> S07 --> S08
    S08 --> S09 --> S10 --> S11 --> S12 --> S13 --> OUT

    classDef variant stroke:#0f766e,stroke-width:2px
    classDef genotype stroke:#b45309,stroke-width:2px
    classDef sample stroke:#6d28d9,stroke-width:2px
    classDef report stroke:#64748b,stroke-width:1px,stroke-dasharray:2 3
    classDef disabled stroke:#a16207,stroke-width:2px,stroke-dasharray:6 4

    class S01,S01b,S02,S04,S05,S06,S09,S11,S12 variant
    class S08 genotype
    class S10 sample
    class S03 report
    class S07,S13 disabled
```

Reading it: a **teal** step removes variants, **amber** rewrites genotypes without removing
any, **purple** removes samples, and the **dotted grey** one is a report that changes nothing.
The two **dashed gold** steps ship switched off. A `*` marks the eight steps that honour
`keep_bed`.

That colouring is the distinction the config itself does not show, and it explains most of the
chain's shape:

* **08 removes nothing.** It zeroes alleles under the AD floor and re-calls the genotypes; a
  sample left with no evidence becomes `./.`. Everything below reads the cleaned calls.
* **09 is the only type-aware step**, so indels ride the whole chain to it. It comes after 08
  because trimming unused ALT alleles is what collapses a site that looked multiallelic only
  because of a since-re-genotyped artifact.
* **10 and 13 remove samples**, so every allele frequency below them is computed over a
  smaller cohort. `fws_filter` removes no variants at all, which is why re-running 11 and 12
  after it is worth doing when the site set has to match the samples that remain.
* **`keep_bed` exempts a variant from one rule, not from the chain.** 09, 10 and 13 judge whole
  sites or whole samples and cannot be whitelisted — which is how a whitelisted locus can
  survive hard QC and still disappear at step 10.

A disabled step keeps its number, so the outputs read `01_`, `02_`, `04_` … with 03 missing.
That keeps a file name pointing at the config entry that produced it.

### Turning steps on and off

A step with `"enabled": false` stays in the config and out of the run. JSON has no comments,
so that is how an optional step stays discoverable instead of being something you have to
know exists:

```json
{ "name": "paralog_mask", "enabled": false,
  "params": { "bed": "builtin:pf3d7_paralog_genes" } }
```

**`paralog_mask` ships off.** `core_region_filter` has already removed the subtelomeric
multigene families that mismap worst; most of what `paralog_mask` would take next sits in the
core and is single-copy. Some of that genuinely misbehaves, but a lot of it is fine, and
dropping all of it costs real signal — paralogy is not by itself evidence a locus is
unusable. Set `"enabled": true` when mismapping is specifically what you are controlling for,
or run the step standalone on the region you doubt.

### Why a sample was dropped

`sample_coverage_filter` writes the coverage table its decision is read from, beside the step
that produced it — `filtered/09_sample_coverage_filter_cov_info.tsv`:

| sample | n_loci | n_covered | frac_covered | n_missing_ads | mean_ads | ads_min | frac_min | margin | dropped |
|---|---|---|---|---|---|---|---|---|---|
| RCN13010 | 1901 | 843 | 0.443 | 0 | 15.64 | 5 | 0.5 | −0.057 | True |
| RCN13048 | 1901 | 912 | 0.480 | 0 | 57.26 | 5 | 0.5 | −0.020 | True |
| RCN13065 | 1901 | 964 | 0.507 | 0 | 32.15 | 5 | 0.5 | +0.007 | False |

Sorted worst-covered first, so a surprising drop is the first thing you read. `margin` is
`frac_covered - frac_min`: negative means dropped, and near zero means the sample sat on the
threshold rather than being obviously bad — `RCN13048` above missed by 0.02 while carrying a
mean ADS of 57, i.e. deeply sequenced where it *is* covered and simply absent elsewhere.
That is the distinction `mean_ads` and `n_missing_ads` exist to make, and it usually decides
whether to lower `frac_min` or drop the sample. The same rows go to the console for anything
dropped or within 0.05 of the threshold, and `--cov-table` writes them from the standalone
command.

The table is derived from the same counts as the keep/drop decision, so it always accounts for
what happened rather than being a second measurement that might disagree.

### Keeping only monoclonal infections

`fws_filter` drops every sample whose Fws falls below a threshold, leaving the ones a single
clone dominates. It ships in the default config **switched off**, because unlike everything
else in the chain it is not a quality rule — it changes which infections the callset
describes, and that is an analysis decision:

```json
{"name": "fws_filter", "enabled": false, "params": {"fws_min": 0.95}}
```

```bash
plasgenomicsutils fws_filter --input 12_maf_filter.bcf --output monoclonal.bcf --fws-min 0.92
```

Three things about where it goes and what it touches:

**It runs at the end, not as an entry gate.** Fws reads a sample's within-host diversity
against the cohort's own allele frequencies, so it wants a callset the rest of the chain has
already filtered and re-genotyped — the AD floor in `filter_ad_regenotype` is what removes
the minor-allele noise Fws would otherwise score as a second clone.

**It drops samples and no variants.** Removing samples changes every allele frequency, so a
site that cleared a MAF or missingness bar with the whole cohort may not clear it with the
one that remains. Deciding what that means for the site set is yours, so nothing is quietly
removed here; `AC`/`AN`/`AF` are refreshed on the way out, so putting `maf_filter` and
`locus_missingness_filter` after it re-applies them to the survivors:

```json
{"name": "fws_filter",  "params": {"fws_min": 0.92}},
{"name": "maf_filter",  "params": {"maf_min": 0.02}},
{"name": "locus_missingness_filter"}
```

**A sample it cannot score is dropped, not kept.** With no usable sites there is no Fws, and
an unknown sample is not a monoclonal one — keeping it would readmit exactly what the step
exists to remove. Those are counted and named separately from the polyclonal drops.

Like `sample_coverage_filter`, it writes the table its decision came from beside the step
(`filtered/13_fws_filter_fws.tsv`, or `--fws-table` from the standalone command) with one row
per sample — `sample`, `fws`, `n_sites`, `monoclonal`, `dropped` — and prints anything
dropped or within 0.05 of the threshold to the console, so a sample that missed by a hair is
visible without opening the file. A threshold that keeps nobody is an error rather than an
empty callset, since on an unfiltered input that is the likeliest reading.

Neither this nor `sample_coverage_filter` is whitelistable: `keep_bed` names regions, and
these steps judge samples. Use `calculate_fws` when the scores themselves are what you want
rather than a filtered callset — it reports the same numbers with
`--monoclonal-threshold`.

The final callset's **SNP panel BED** is written automatically next to the last step
(`filtered/NN_<last>.snps.bed`) — this is the panel the IBD tools read, so it feeds straight
into `build_ibd_matrix`:

```bash
plasgenomicsutils build_ibd_matrix --blocks hmmibd.tsv.gz \
  --snps filtered/10_maf_filter.snps.bed --snp-format bed --output ibd_matrix.npz
```

The BED's `chrom:pos` name column matches the SNP ids you'd get from the VCF, so a panel
taken as BED or VCF is interchangeable. Pass `--no-snp-bed` to skip it.

## Harmonization

Align the allele sets of separately-called cohorts before `bcftools merge`:

```bash
plasgenomicsutils harmonize_bcf --files cohortA.bcf cohortB.bcf cohortC.bcf --stub harmonized
```

It strips stale `Number=A/R/G` fields that a reshaped `AD` would otherwise break, builds
the per-site ALT union, and re-genotypes only changed samples. Indel-context records are
dropped by default (`--keep-indels` to disable).

It reports what it did per file — records read, ALT alleles zeroed and removed, records
reduced to ref-only, then records written, records that gained ALTs, and **union sites absent
from the file**.

### Sites one cohort never called

That last count is the one to read. Harmonizing settles which *alleles* the files agree on, not
which *sites* each one contains: a site only cohort A called is simply not written for cohort B.
`bcftools merge` then fills B's samples there with a missing genotype **and a missing
`FORMAT/AD`**, whole-cohort at a time.

That breaks any tool reading `AD` as an integer. hmmibd-rs stops at the first one with:

```
Error: error in processing bcf file: BcfReaderError(NumericaValueEmptyInt)
```

To keep only the sites every cohort called:

```bash
bcftools view -e 'FMT/AD="."' merged.bcf -Ob -o merged.nomiss.bcf
```

Use `FMT/AD="."`, not `FMT/AD[0]="."` — indexing a `Number=R` field per sample does not test
for a missing value and silently matches nothing. Note this is not the same as filtering on
missing genotypes: plenty of sites carry genuine per-sample missing `GT` while `AD` is present,
so `-i 'N_PASS(GT="mis")=0'` would throw away far more than necessary.

The alternative, if you would rather keep those sites, is a caller that tolerates missing depth
— `locus_missingness_filter` will trim them by missingness fraction, but any site absent from a
whole cohort fails that too.

## Strand-bias artifacts

Illumina sequence-specific errors produce fake heterozygous calls whose ALT reads sit
almost entirely on one strand. Scan a biallelic callset carrying per-strand depths and
emit a blacklist BED (feed it to `tandem_repeat_mask --bed`):

```bash
bcftools mpileup -a FORMAT/ADF,FORMAT/ADR -f ref.fa -b bams.txt -Ou \
  | bcftools norm -m- -f ref.fa -Ob -o strand.bcf
plasgenomicsutils strand_bias_scan --input-vcf strand.bcf --out-tsv verdicts.tsv --out-bed sse.bed
```

Characterize one site at read level (and optionally dump ALT reads):

```bash
plasgenomicsutils strand_read_check --bam sample.bam --pos Pf3D7_12_v3:975431 \
  --ref ref.fa --alt-base A --extract-reads
```

See [Strand-bias artifacts](strand_bias_artifact_exclusion.md) for the detection rules.
