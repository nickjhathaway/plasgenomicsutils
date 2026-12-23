"""Within-sample AD cleaning + re-genotyping over a whole VCF/BCF.

A site's ``DP`` can look deep while the depth actually used to genotype (``AD`` /
its sum ``ADS``) is tiny — such sites are almost always repetitive/artifact
regions. This judges depth by AD, zeros sub-threshold allele depths per sample,
recomputes ADS, and re-genotypes conservatively from the cleaned counts so a
little genotyping error does not force discarding otherwise-good biallelic SNPs.

Uses cyvcf2 for bulk per-record FORMAT-array access (read AD/ADS and write
AD/ADS/GT as whole (n_samples x n_alleles) arrays), which is far faster than
per-sample access on large cohorts. The re-genotyping matches
:func:`plasgenomicsutils.lib.ad_genotype.regenotype_from_ad` exactly.
"""

from __future__ import annotations

import os
import re
import shutil
import sys
import tempfile
from math import comb

import numpy as np

from .ad_genotype import clean_ad_matrix, regenotype_from_ad, regenotype_matrix
from .singletons import SINGLETON_RECODE_MODES, singleton_allele_indices

_MISS = np.iinfo(np.int32).min  # cyvcf2 sentinel for a missing integer FORMAT value

# genotype-linked (Number=G) FORMAT fields whose likelihoods are meaningless once we
# re-genotype from AD. Re-genotyping writes a diploid GT, so leaving a caller's PL from a
# different ploidy (e.g. hexaploid calls forced to diploid) makes the record internally
# inconsistent and breaks `bcftools view --trim-alt-alleles` downstream. We blank them to
# a diploid-consistent length on every re-genotyped record.
_GT_LIKELIHOOD_TAGS = ("PL", "GL", "GP", "PP", "PG")


def _present_likelihood_tags(vcf) -> list[str]:
    present = []
    for t in _GT_LIKELIHOOD_TAGS:
        try:
            if vcf.get_header_type(t) is not None:
                present.append(t)
        except KeyError:
            pass
    return present


def _format_ids(vcf) -> set:
    """The FORMAT tag IDs a cyvcf2 VCF's header declares."""
    return set(re.findall(r"^##FORMAT=<ID=([^,>]+)", vcf.raw_header, flags=re.M))


def parse_het_tiers(tiers) -> list[tuple[float, int]] | None:
    """Read tiers as ``[(min_af, min_reads), ...]``, highest fraction first.

    Takes the command line's ``"0.2:2,0.1:5,0.05:20"`` or a config's list of pairs. Stops on
    a set that cannot be meant: a lower fraction has to need more reads than a higher one,
    or the higher tier never decides anything.
    """
    if tiers is None:
        return None
    pairs = [t.split(":") for t in tiers.split(",")] if isinstance(tiers, str) else tiers
    try:
        out = sorted(((float(af), int(reads)) for af, reads in pairs), reverse=True)
    except (TypeError, ValueError):
        out = []
    if not out:
        raise SystemExit("ERROR: --het-tiers takes MIN_AF:MIN_READS pairs, e.g. "
                         f"0.2:2,0.1:5,0.05:20; got {tiers!r}")
    for af, reads in out:
        if not 0 < af <= 0.5:
            raise SystemExit("ERROR: a --het-tiers minor-allele frequency must be between "
                             f"0 and 0.5; got {af:g}")
        if reads < 1:
            raise SystemExit(f"ERROR: a --het-tiers tier needs at least 1 read; got {reads}")
    for (hi, hi_reads), (lo, lo_reads) in zip(out, out[1:]):
        if hi == lo:
            raise SystemExit(f"ERROR: --het-tiers names {hi:g} more than once")
        if lo_reads <= hi_reads:
            raise SystemExit(f"ERROR: the --het-tiers tier at {lo:g} must need more reads than "
                             f"the one at {hi:g} ({hi_reads}); got {lo_reads}")
    return out


def _het_thresholds(ref: str, alts, snp: float, indel: float, tiers=None, ad=None):
    """The het threshold of each allele: ``indel`` for an indel or ``*``, else ``snp``.

    With ``tiers`` a SNP allele's threshold depends on its own depth, so the result is per
    sample, shaped like ``ad``: the lowest fraction whose read count it meets, or infinity.
    """
    is_indel = np.array([False] + [a == "*" or len(a) != len(ref) for a in alts])
    if tiers is None:
        return np.where(is_indel, indel, snp)
    th = np.full(ad.shape, np.inf)
    for af, reads in tiers:                         # highest fraction first
        th[ad >= reads] = af
    th[:, is_indel] = indel
    return th


def _fit_ploidy(gt, ploidy: int) -> list:
    """A cyvcf2 genotype (alleles..., phased) kept as called, at the output ploidy.

    Only changes anything when the ploidies differ: one distinct allele is repeated, two
    make a diploid het, and a call with more alleles than the output can name is missing.
    """
    alleles, phased = list(gt[:-1]), gt[-1]
    if len(alleles) == ploidy:
        return alleles + [phased]
    named = sorted({a for a in alleles if a >= 0})
    if not named or len(named) > ploidy:
        return [-1] * ploidy + [phased]
    return (named * ploidy if len(named) == 1 else named) + [phased]


def filter_ad_regenotype(input_vcf: str, output_vcf: str, *, min_reads: int = 2,
                         min_freq: float = 0.01, het_min_af: float = 0.1,
                         het_min_af_indel: float = 0.2,
                         het_tiers=None,
                         restrict_to_called: bool = False,
                         drop_stale_likelihoods: bool = True,
                         ploidy: int | None = None,
                         add_ads: bool = True,
                         singletons: str | None = "star",
                         singleton_min_samples: int = 1) -> None:
    """Clean AD and re-genotype every record; records lacking AD pass through.

    The frequency denominator is the ``ADS`` FORMAT field (summed genotyping
    depth). ADS is recomputed from the cleaned AD before writing. A record is
    passed through unchanged if it lacks AD in every sample.

    A sample whose own AD/ADS is missing keeps its genotype, AD and ADS as they were --
    there are no depths to judge it by -- and the other samples are re-genotyped as usual.
    (One such sample used to exempt the whole record, which left a large joint callset
    with many sites still carrying the caller's genotypes whatever the thresholds were.)

    ``het_min_af`` (default 0.1) is the within-sample frequency the minor allele needs for
    a heterozygous call. ``het_min_af_indel`` (default 0.2) is the same for a het naming an
    indel or the spanning deletion ``*`` on either side. It is stricter because a low-level
    indel in a handful of samples is a common amplification artifact (sWGA especially), and
    calling it costs the locus: ``biallelic_snp_filter --snps-only`` drops any record with
    such an allele still in use, however good the SNP is in everyone else.

    ``het_tiers`` (default ``None``, off) replaces ``het_min_af`` for SNP hets with a rule
    that asks for more reads the lower the fraction is: ``[(0.2, 2), (0.1, 5), (0.05, 20)]``
    calls a het at 20% on 2 reads of the minor allele, at 10% on 5 and at 5% on 20. Any one
    tier is enough. ``het_min_af_indel`` still decides the hets that name an indel or ``*``.
    See :func:`parse_het_tiers` for the forms it takes.

    ``add_ads`` (default ``True``) derives ADS from AD -- their sum, which is what
    ``singleton_filter_add_ads`` computes -- when the callset does not carry it, and
    adds the header line. Without this a callset with no ADS is passed through
    untouched: every record silently unfiltered, which looks exactly like a filter
    that had nothing to do. Set it ``False`` to keep that pass-through behaviour.

    ``restrict_to_called`` limits each sample's genotype to the alleles the
    upstream caller already used, so calls are only narrowed, never promoted to a
    new allele. Use it when the caller's likelihood-based genotypes should be
    trusted over raw read counts.

    ``drop_stale_likelihoods`` (default ``True``) blanks genotype-linked FORMAT
    fields (``PL``/``GL``/…) on every re-genotyped record: writing the output GT
    makes a caller's original-ploidy likelihoods inconsistent, which would break
    ``bcftools view --trim-alt-alleles`` later. They are unused downstream.

    ``singletons`` blanks the calls naming a near-private allele **after** the re-genotyping,
    and trims the allele off. ``"star"`` (the default) takes the spanning deletion ``*``
    only, ``"real"`` the bases and indels only, ``"all"`` both, and ``None`` (or ``"none"``)
    does nothing, on the same rule and the same threshold (``singleton_min_samples``) as
    :func:`~plasgenomicsutils.lib.vcf_filters.singleton_add_ads` -- one shared
    :func:`~plasgenomicsutils.lib.singletons.singleton_allele_indices` decides it, so the two
    cannot drift apart.

    ``"star"`` is the default because re-genotyping **moves the carrier counts the earlier
    singleton step judged**. Calls that step saw are dropped here for thin depth and new ones are called
    from the cleaned AD, so an allele carried by two samples at the singleton filter can be
    carried by one afterwards. For a ``*`` that is expensive: ``biallelic_snp_filter
    --snps-only`` rejects any record carrying one, so a SNP the whole cohort carries leaves
    the panel because a single sample's deletion survived the re-genotyping. Running the
    same rule again here, on the genotypes that will actually be filtered, closes that gap
    without adding a step to the chain. A ``*`` with more carriers than the threshold is
    still left alone, for ``spanning_del_filter`` to judge.

    ``ploidy`` sets the output genotype ploidy. ``None`` (default) keeps the
    conventional diploid coding used for *Plasmodium* (``0/1`` = mixed infection).
    When given it is validated against the input ploidy per record: a request
    **greater** than the input ploidy raises an error (genotypes/likelihoods cannot
    be promoted); **equal** is fine; **less** is allowed but warns and trims the
    genotype-linked fields to the lower ploidy. ``1`` calls the single
    best-supported allele (haploid); ``2`` is diploid.
    """
    from cyvcf2 import VCF, Writer

    out_ploidy = 2 if ploidy is None else int(ploidy)
    if out_ploidy not in (1, 2):
        raise SystemExit("ERROR: --ploidy must be 1 (haploid) or 2 (diploid)")
    if singletons == "none":
        singletons = None
    if singletons is not None and singletons not in SINGLETON_RECODE_MODES:
        raise SystemExit(f"ERROR: --singletons must be one of "
                         f"{', '.join(SINGLETON_RECODE_MODES)} or none; got {singletons!r}")
    tiers = parse_het_tiers(het_tiers)
    if tiers and tiers[-1][0] < min_freq:
        raise SystemExit(f"ERROR: the --het-tiers tier at {tiers[-1][0]:g} is below min_freq "
                         f"({min_freq:g}), which removes those alleles before any tier is read")
    do_real = singletons in ("real", "all")
    do_star = singletons in ("star", "all")
    n_recoded = 0            # records that lost at least one allele to the singleton rule

    vcf = VCF(input_vcf)
    n_samples = len(vcf.samples)
    gl_tags = _present_likelihood_tags(vcf) if drop_stale_likelihoods else []
    # asked before the header is touched: cyvcf2 raises KeyError on v.format() for a tag
    # the header does not declare, so this has to gate every read of it
    in_ads = "ADS" in _format_ids(vcf)
    derive_ads = add_ads and not in_ads
    if derive_ads:
        vcf.add_format_to_header({
            "ID": "ADS", "Number": "1", "Type": "Integer",
            "Description": "Summed allelic depth (sum of AD), the reads used to genotype"})
        sys.stderr.write("NOTE: no FORMAT/ADS in the input; deriving it as the sum of AD\n")
    out = Writer(output_vcf, vcf)
    warned_reduce = False
    for v in vcf:
        ad = v.format("AD")
        if ad is None:
            out.write_record(v)
            continue
        ad = ad.astype(np.int64)
        ads = v.format("ADS") if in_ads else None
        if ads is None:
            if not derive_ads:
                out.write_record(v)
                continue
            # the sum of this sample's own AD, which is what ADS means
            depth = np.where(ad < 0, 0, ad).sum(axis=1).astype(np.int64)
        else:
            depth = ads[:, 0].astype(np.int64)
        no_depth = (ad < 0).any(axis=1) | (depth < 0)
        if no_depth.all():                      # nothing on this record to judge
            out.write_record(v)
            continue
        untouched = np.flatnonzero(no_depth)    # kept as called; restored after the calls
        raw_ad = ad[untouched]
        raw_ads = np.full(len(untouched), _MISS) if ads is None else ads[untouched, 0]
        ad[untouched] = 0
        depth[untouched] = 0

        cleaned = clean_ad_matrix(ad.astype(float), depth.astype(float),
                                  min_reads, min_freq, protect_ref=False)
        new_ads = cleaned.sum(axis=1).astype(np.int32)
        gts = v.genotypes  # list of [a1, a2, ..., phased]
        called_gts = {int(i): list(gts[i]) for i in untouched}

        if ploidy is not None:
            in_ploidy = max((len(g) - 1 for g in gts), default=out_ploidy)
            if out_ploidy > in_ploidy:
                raise SystemExit(
                    f"ERROR: --ploidy {out_ploidy} exceeds the input genotype ploidy "
                    f"({in_ploidy}) at {v.CHROM}:{v.POS}; genotypes/likelihoods cannot be "
                    "promoted to a higher ploidy.")
            if out_ploidy < in_ploidy and not warned_reduce:
                sys.stderr.write(
                    f"WARNING: reducing genotype ploidy {in_ploidy} -> {out_ploidy}; "
                    "genotype-linked FORMAT fields (PL/GL/…) are trimmed to match.\n")
                warned_reduce = True

        het_th = _het_thresholds(v.REF, v.ALT, het_min_af, het_min_af_indel, tiers, cleaned)
        if out_ploidy == 1:
            major = np.argmax(cleaned, axis=1)          # ties -> lowest allele index
            totals = cleaned.sum(axis=1)
            for i in range(len(gts)):
                a = -1 if totals[i] == 0 else int(major[i])
                gts[i] = [a, gts[i][-1]]
        elif restrict_to_called:
            for i in range(len(gts)):
                called = tuple(gts[i][:-1])
                g = regenotype_from_ad([int(x) for x in cleaned[i]],
                                       het_th[i] if tiers else het_th,
                                       called_alleles=called)
                gts[i] = [-1, -1, gts[i][-1]] if g is None else [g[0], g[1], gts[i][-1]]
        else:
            gt_a, gt_b = regenotype_matrix(cleaned, het_th)
            for i in range(len(gts)):
                gts[i] = [int(gt_a[i]), int(gt_b[i]), gts[i][-1]]

        for i, g in called_gts.items():
            gts[i] = _fit_ploidy(g, out_ploidy)

        if singletons is not None and v.ALT:
            # on the genotypes just written, not the ones the caller or an earlier step saw
            arr = np.array([[a for a in g[:-1]] for g in gts], dtype=np.int64)
            drop = set(singleton_allele_indices(list(v.ALT), arr,
                                                min_samples=singleton_min_samples,
                                                real=do_real, star=do_star))
            if drop:
                n_recoded += 1
                for g in gts:
                    for k in range(len(g) - 1):
                        if g[k] in drop:
                            g[k] = -1

        cleaned[untouched] = raw_ad
        new_ads[untouched] = raw_ads
        v.set_format("AD", cleaned.astype(np.int32))
        v.set_format("ADS", new_ads)
        v.genotypes = gts
        if gl_tags:
            # Number=G length for this record at the output ploidy
            n_alleles = len(v.ALT) + 1
            g_width = comb(n_alleles - 1 + out_ploidy, out_ploidy)
            miss = np.full((n_samples, g_width), _MISS, dtype=np.int32)
            for t in gl_tags:
                if v.format(t) is not None:
                    v.set_format(t, miss)
        out.write_record(v)

    out.close()
    vcf.close()

    if n_recoded:
        # The blanked allele is still in the ALT column until something trims it -- the same
        # split `singleton_to_missing` and `spanning_del_filter` keep, and the same trim.
        # Imported here rather than at module scope: `vcf_filters` is the higher layer.
        from .vcf_filters import _trim_alt_alleles, out_flag
        sys.stderr.write(
            f"NOTE: singleton alleles ({singletons}) blanked on {n_recoded} record(s) after "
            "re-genotyping; trimming them from ALT\n")
        tmp = tempfile.NamedTemporaryFile(
            suffix=os.path.splitext(output_vcf)[1] or ".bcf", delete=False).name
        try:
            shutil.copyfile(output_vcf, tmp)
            _trim_alt_alleles(tmp, output_vcf, out_fmt=out_flag(output_vcf))
        finally:
            for suffix in ("", ".csi"):
                if os.path.exists(tmp + suffix):
                    os.remove(tmp + suffix)
