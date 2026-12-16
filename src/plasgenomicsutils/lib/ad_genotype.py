"""Shared AD cleaning + re-genotyping for haploid (blood-stage Plasmodium) calls.

Two problems use this core:
  * within-sample cleaning of low-level AD artifacts, then re-genotyping, and
  * harmonizing separately-called cohorts before merging.

Re-genotyping ranks alleles by depth and only calls a heterozygote when the
minor allele's within-sample frequency is >= ``het_min_af``; otherwise the
sample is called homozygous for the major allele. In a haploid organism a real
``0/1`` indicates a mixed (polyclonal) infection, so this threshold suppresses
sequencing-error hets while keeping genuine mixed-infection signal.
"""

from __future__ import annotations

import numpy as np


def _thresholds(het_min_af, n_alleles: int):
    """One het threshold per allele, from a single value or one given per allele."""
    th = np.asarray(het_min_af, dtype=float)
    return np.full(n_alleles, float(th)) if th.ndim == 0 else th


def regenotype_from_ad(ad_counts, het_min_af: float = 0.2, called_alleles=None):
    """Re-call a genotype from per-allele AD counts.

    Returns a ``(a, b)`` allele-index tuple, or ``None`` when the sample has no
    supporting reads (missing).

      * total 0                    -> None (missing)
      * only one allele supported  -> homozygous for it
      * minor-allele AF < het_min_af -> homozygous for the major allele
      * otherwise                  -> heterozygous for the top two alleles

    ``het_min_af`` is one threshold, or one per allele. Given per allele, a het has to clear
    the stricter of its two alleles' thresholds, and the minor allele is the deepest one
    that does -- so an allele held to a high bar cannot hide a shallower one that passes.

    ``called_alleles`` restricts the candidates to the allele indices the caller
    already used for this sample. This only narrows an existing call (a hom-ref
    sample can lose support and go missing, but never gain an alternate allele),
    which preserves an upstream caller's genotypes when its likelihood-based
    calls are trusted over raw read counts. Leave it ``None`` to re-derive the
    genotype from AD alone.
    """
    total = sum(ad_counts)
    if total == 0:
        return None

    candidates = list(range(len(ad_counts)))
    if called_alleles is not None:
        # Restricting the CANDIDATES is the whole of what this option does; the call itself
        # is then made the same way as without it -- ranked by depth, heterozygous only
        # when the minor allele clears ``het_min_af``. It used to return the two
        # lowest-indexed supported alleles as a het whatever their depths, which made
        # ``het_min_af`` a no-op under ``--restrict-to-called-alleles`` at ploidy 2: a
        # caller's 0/1 backed by one alternate read in a hundred stayed 0/1. Narrowing that
        # to 0/0 is exactly the "can lose support" the option promises.
        allowed = {a for a in called_alleles if a is not None and a >= 0}
        candidates = [i for i in candidates if i in allowed]
        if not candidates:
            return None
        if not any(ad_counts[i] > 0 for i in candidates):
            return None

    ranked = sorted(((i, ad_counts[i]) for i in candidates), key=lambda x: -x[1])
    top_idx, _ = ranked[0]

    if len(ranked) < 2 or ranked[1][1] == 0:
        return (top_idx, top_idx)

    th = _thresholds(het_min_af, len(ad_counts))
    for idx, count in ranked[1:]:
        if count > 0 and count / total >= max(th[idx], th[top_idx]):
            a, b = sorted([top_idx, idx])
            return (a, b)
    return (top_idx, top_idx)


def regenotype_matrix(ad, het_min_af: float = 0.2):
    """Vectorized :func:`regenotype_from_ad` over a cleaned (n_samples, n_alleles) AD matrix.

    Returns ``(gt_a, gt_b)`` int arrays of allele indices, with ``-1, -1`` for
    samples with no supporting reads. Reproduces the scalar rule exactly, including
    its tie-breaking (rank by depth; ties by ascending allele index via a stable
    sort). ``het_min_af`` may also be an (n_samples, n_alleles) array, a threshold for each
    sample's own allele. Only the default path — pass ``called_alleles`` sample-by-sample to
    :func:`regenotype_from_ad` for the restrict-to-called-alleles behavior.
    """
    ad = np.asarray(ad, dtype=float)
    m, k = ad.shape
    total = ad.sum(axis=1)
    rows = np.arange(m)
    top = np.argmax(ad, axis=1)                     # ties -> ascending index
    th = np.broadcast_to(_thresholds(het_min_af, k), (m, k))
    # the minor allele is the deepest of those clearing the threshold alongside the major
    with np.errstate(invalid="ignore", divide="ignore"):
        freq = np.where(total[:, None] > 0, ad / total[:, None], 0.0)
    ok = (ad > 0) & (freq >= np.maximum(th, th[rows, top][:, None]))
    ok[rows, top] = False
    second = np.argmax(np.where(ok, ad, -1.0), axis=1)
    het = ok.any(axis=1)
    gt_a = np.where(het, np.minimum(top, second), top)
    gt_b = np.where(het, np.maximum(top, second), top)
    missing = total == 0
    gt_a = np.where(missing, -1, gt_a)
    gt_b = np.where(missing, -1, gt_b)
    return gt_a.astype(int), gt_b.astype(int)


def clean_ad_matrix(ad, depth, min_reads: int, min_freq: float,
                    protect_ref: bool = False):
    """Zero out per-sample allele depths that fall below the thresholds.

    Parameters
    ----------
    ad : (n_samples, n_alleles) array of allele depths.
    depth : (n_samples,) per-sample total depth used as the frequency denominator.
    min_reads : zero an allele whose read count is < this.
    min_freq : zero an allele whose within-sample frequency (count/depth) is < this.
    protect_ref : if True, never zero the reference allele (column 0).

    Returns a new float array with sub-threshold entries set to 0.
    """
    ad = ad.astype(float).copy()
    depth = depth.astype(float)
    start = 1 if protect_ref else 0
    for a in range(start, ad.shape[1]):
        fail_depth = ad[:, a] < min_reads
        with np.errstate(invalid="ignore", divide="ignore"):
            freq = ad[:, a] / depth
        fail_freq = freq < min_freq
        ad[np.where(fail_depth | fail_freq), a] = 0
    return ad
