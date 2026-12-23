"""Tests for the shared AD cleaning + re-genotyping core."""

import numpy as np

from plasgenomicsutils.lib.ad_genotype import (
    clean_ad_matrix, regenotype_from_ad, regenotype_matrix,
)


def test_regenotype_matrix_matches_scalar():
    # the vectorized re-genotyper must reproduce the scalar one exactly, incl. tie-breaking
    rng = np.random.default_rng(0)
    for k in (2, 3, 4):
        ad = rng.integers(0, 40, size=(5000, k)).astype(float)
        ad[rng.random((5000, k)) < 0.3] = 0
        ga, gb = regenotype_matrix(ad, 0.2)
        for i in range(ad.shape[0]):
            want = regenotype_from_ad(list(ad[i]), 0.2)
            got = None if ga[i] == -1 else (int(ga[i]), int(gb[i]))
            assert want == got, f"k={k} ad={list(ad[i])} want={want} got={got}"


def test_regenotype_missing_and_hom():
    assert regenotype_from_ad([0, 0]) is None
    assert regenotype_from_ad([10, 0]) == (0, 0)
    assert regenotype_from_ad([0, 10]) == (1, 1)


def test_regenotype_het_threshold():
    # minor AF 0.1 < 0.2 -> homozygous major (ref)
    assert regenotype_from_ad([9, 1]) == (0, 0)
    # minor AF 0.5 -> heterozygous
    assert regenotype_from_ad([5, 5]) == (0, 1)
    # minor AF ~0.23 >= 0.2 -> heterozygous
    assert regenotype_from_ad([10, 3]) == (0, 1)


def test_regenotype_multiallelic_and_custom_threshold():
    # two alts tie -> het of the top two allele indices (sorted)
    assert regenotype_from_ad([0, 5, 5]) == (1, 2)
    # a stricter threshold turns a 0.25 minor into homozygous major
    assert regenotype_from_ad([9, 3], het_min_af=0.3) == (0, 0)


def test_clean_ad_matrix_zeros_subthreshold():
    ad = np.array([[10, 1], [5, 5]], dtype=float)
    depth = np.array([11, 10], dtype=float)
    out = clean_ad_matrix(ad, depth, min_reads=2, min_freq=0.01, protect_ref=False)
    # row0 alt has 1 read (< 2) -> zeroed; row1 both kept
    assert out.tolist() == [[10, 0], [5, 5]]


def test_clean_ad_matrix_protect_ref():
    ad = np.array([[1, 20]], dtype=float)   # ref has only 1 read
    depth = np.array([21], dtype=float)
    protected = clean_ad_matrix(ad, depth, min_reads=2, min_freq=0.01, protect_ref=True)
    assert protected.tolist() == [[1, 20]]   # ref never zeroed
    unprotected = clean_ad_matrix(ad, depth, min_reads=2, min_freq=0.01, protect_ref=False)
    assert unprotected.tolist() == [[0, 20]]  # ref zeroed (1 < 2)


# --- called_alleles restricts the candidates, and nothing else -----------------------
#
# The option promises "a call can lose support and go missing but never gain a new allele".
# It used to do the second half only: the restricted branch returned the two lowest-indexed
# supported alleles as a het whatever their depths, so `het_min_af` never applied there. A
# caller's 0/1 backed by one alternate read in a hundred stayed 0/1 -- the sequencing-error
# het the module exists to suppress.


def test_restricted_call_still_applies_het_min_af():
    # 99 reference reads, 1 alternate read; the caller said 0/1
    assert regenotype_from_ad([99, 1], het_min_af=0.2, called_alleles=(0, 1)) == (0, 0)
    # and a genuinely mixed sample keeps its het
    assert regenotype_from_ad([60, 40], het_min_af=0.2, called_alleles=(0, 1)) == (0, 1)


def test_restricted_call_never_gains_an_allele():
    # ALT2 has reads, but the caller never named it, so it cannot be called
    assert regenotype_from_ad([30, 40, 5], het_min_af=0.2, called_alleles=(0, 1)) == (0, 1)
    assert regenotype_from_ad([0, 40, 70], het_min_af=0.2, called_alleles=(0, 1)) == (1, 1)
    # ...and with the alternate it DID name too thin, narrows to the reference
    assert regenotype_from_ad([30, 2, 70], het_min_af=0.2, called_alleles=(0, 1)) == (0, 0)


def test_restricted_call_ranks_by_depth_not_index():
    # the caller said 1/2; ALT2 is the deeper of the two
    assert regenotype_from_ad([0, 5, 50], het_min_af=0.2, called_alleles=(1, 2)) == (2, 2)
    assert regenotype_from_ad([0, 30, 50], het_min_af=0.2, called_alleles=(1, 2)) == (1, 2)


def test_restricted_call_goes_missing_when_nothing_named_has_reads():
    assert regenotype_from_ad([0, 0, 50], het_min_af=0.2, called_alleles=(0, 1)) is None
    assert regenotype_from_ad([0, 0, 0], het_min_af=0.2, called_alleles=(0, 1)) is None


def test_per_allele_thresholds_match_the_scalar_rule_when_equal():
    rng = np.random.default_rng(3)
    for k in (1, 2, 3, 5):
        ad = rng.integers(0, 12, size=(300, k))
        for t in (0.1, 0.2):
            for got, want in zip(regenotype_matrix(ad, [t] * k), regenotype_matrix(ad, t)):
                assert (got == want).all()


def test_matrix_matches_scalar_with_per_allele_thresholds():
    rng = np.random.default_rng(4)
    ad = rng.integers(0, 12, size=(500, 4))
    th = [0.1, 0.1, 0.2, 0.3]
    ga, gb = regenotype_matrix(ad, th)
    for i, row in enumerate(ad):
        want = regenotype_from_ad([int(x) for x in row], th) or (-1, -1)
        assert (ga[i], gb[i]) == want
