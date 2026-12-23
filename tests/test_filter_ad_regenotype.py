"""Integration test for the cyvcf2-backed filter_ad_regenotype."""

import subprocess

import pytest

pytest.importorskip("cyvcf2")
from plasgenomicsutils.lib.regenotype import filter_ad_regenotype

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=1000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
    '##FORMAT=<ID=ADS,Number=1,Type=Integer,Description="summed AD">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
)


def _query(path, fmt):
    out = subprocess.run(["bcftools", "query", "-f", f"%POS[ {fmt}]\n", path],
                         stdout=subprocess.PIPE, text=True).stdout
    return {r.split()[0]: r.split()[1:] for r in out.splitlines()}


@pytest.mark.skipif(subprocess.run(["bash", "-c", "command -v bcftools"],
                                   stdout=subprocess.DEVNULL).returncode != 0,
                    reason="bcftools not on PATH")
def test_filter_ad_regenotype_cleans_and_regenotypes(tmp_path):
    # S1 100: alt has 1 read (< min_reads 2) -> zeroed -> 0/0, ADS 30->29
    # S2 100: balanced 15,15 -> stays het 0/1
    # S3 100: hom-alt 0,40 -> stays 1/1
    inp = tmp_path / "in.vcf"
    inp.write_text(
        HEADER +
        "chr1\t100\t.\tA\tT\t.\t.\t.\tGT:AD:ADS\t0/1:29,1:30\t0/1:15,15:30\t1/1:0,40:40\n")
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(str(inp), out, min_reads=2, min_freq=0.01, het_min_af=0.2)

    gt = _query(out, "%GT")
    ad = _query(out, "%AD")
    ads = _query(out, "%ADS")
    assert gt["100"] == ["0/0", "0/1", "1/1"]        # S1 artifact allele dropped -> hom-ref
    assert ad["100"] == ["29,0", "15,15", "0,40"]    # S1 alt zeroed
    assert ads["100"] == ["29", "30", "40"]          # S1 ADS recomputed from cleaned AD


# ---- ADS is derived when the callset does not carry it ----------------------------
# The frequency denominator is FORMAT/ADS. Without it the released version raised
# KeyError on the first record, so a callset straight from `bcftools call` could not be
# re-genotyped without running singleton_filter_add_ads first.

def _no_ads_vcf(tmp_path):
    hdr = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=10000>",
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
           '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4"]
    # s2 carries a 15% minor clone the caller called 0/1; s4 is a genuine even mix
    row = ("chr1\t1000\t.\tA\tT\t100\t.\t.\tGT:AD\t"
           "0/0:100,0\t0/1:85,15\t1/1:0,100\t0/1:50,50")
    p = tmp_path / "no_ads.vcf"
    p.write_text("\n".join(hdr + [row]) + "\n")
    return str(p)


def test_ads_is_derived_from_ad_when_absent(tmp_path):
    inp = _no_ads_vcf(tmp_path)
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(inp, out, min_freq=0.20)

    from cyvcf2 import VCF
    v = next(iter(VCF(out)))
    assert "ADS" in VCF(out).raw_header
    # ADS is the sum of the cleaned AD, per sample
    assert [int(x) for x in v.format("ADS")[:, 0]] == [100, 85, 100, 100]
    # the 15% clone is gone and the genotype follows it down to hom-ref
    assert [list(a) for a in v.format("AD")] == [[100, 0], [85, 0], [0, 100], [50, 50]]
    assert [g[:2] for g in v.genotypes] == [[0, 0], [0, 0], [1, 1], [0, 1]]


def test_deriving_ads_matches_having_computed_it_upfront(tmp_path):
    """The derived denominator has to be the one singleton_filter_add_ads would write."""
    from cyvcf2 import VCF

    inp = _no_ads_vcf(tmp_path)
    derived = str(tmp_path / "derived.vcf")
    filter_ad_regenotype(inp, derived, min_freq=0.20)

    # the same input with ADS already present
    text = open(inp).read().replace(
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
        '##FORMAT=<ID=ADS,Number=1,Type=Integer,Description="ADS">')
    text = text.replace("GT:AD\t0/0:100,0\t0/1:85,15\t1/1:0,100\t0/1:50,50",
                        "GT:AD:ADS\t0/0:100,0:100\t0/1:85,15:100\t1/1:0,100:100\t0/1:50,50:100")
    pre = tmp_path / "pre.vcf"
    pre.write_text(text)
    upfront = str(tmp_path / "upfront.vcf")
    filter_ad_regenotype(str(pre), upfront, min_freq=0.20)

    a, b = next(iter(VCF(derived))), next(iter(VCF(upfront)))
    assert [list(x) for x in a.format("AD")] == [list(x) for x in b.format("AD")]
    assert [g[:2] for g in a.genotypes] == [g[:2] for g in b.genotypes]


def test_no_add_ads_passes_records_through_instead_of_raising(tmp_path):
    from cyvcf2 import VCF

    inp = _no_ads_vcf(tmp_path)
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(inp, out, min_freq=0.20, add_ads=False)   # must not raise

    v = next(iter(VCF(out)))
    assert [list(a) for a in v.format("AD")] == [[100, 0], [85, 15], [0, 100], [50, 50]]
    assert [g[:2] for g in v.genotypes] == [[0, 0], [0, 1], [1, 1], [0, 1]]


# ---- a sample with no AD does not exempt the rest of the record ---------------------
# A missing AD in any one sample used to pass the WHOLE record through, so at a joint
# callset's usual missingness a sizeable share of sites kept the caller's genotypes at
# every threshold -- and the more samples in the callset, the more sites.

def _one_missing_vcf(tmp_path, gt_missing="./.", name="miss.vcf", s1="0/1:95,5:100"):
    p = tmp_path / name
    p.write_text(HEADER +
                 "chr1\t100\t.\tA\tT\t.\t.\t.\tGT:AD:ADS\t"
                 f"{s1}\t{gt_missing}:.:.\t0/0:50,50:100\n")
    return str(p)


def test_one_sample_without_ad_does_not_skip_the_record(tmp_path):
    from cyvcf2 import VCF

    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(_one_missing_vcf(tmp_path), out)
    v = next(iter(VCF(out)))
    # S1's 5% allele is narrowed to hom-ref and S3's even mix is called; S2 stays missing
    assert [g[:2] for g in v.genotypes] == [[0, 0], [-1, -1], [0, 1]]


def test_a_sample_without_ad_is_left_exactly_as_it_was(tmp_path):
    from cyvcf2 import VCF

    out = str(tmp_path / "out.vcf")
    # the caller did call this one; with no depths there is nothing to overrule it with
    filter_ad_regenotype(_one_missing_vcf(tmp_path, gt_missing="0/1"), out)
    v = next(iter(VCF(out)))
    assert v.genotypes[1][:2] == [0, 1]
    assert (v.format("AD")[1] < 0).all()          # still missing, not 0,0
    assert (v.format("ADS")[1] < 0).all()
    assert [list(v.format("AD")[i]) for i in (0, 2)] == [[95, 5], [50, 50]]


def test_missing_ad_is_per_sample_when_ads_is_derived(tmp_path):
    from cyvcf2 import VCF

    text = open(_one_missing_vcf(tmp_path)).read()
    text = text.replace('##FORMAT=<ID=ADS,Number=1,Type=Integer,Description="summed AD">\n', "")
    text = text.replace("GT:AD:ADS", "GT:AD").replace("95,5:100", "95,5")
    text = text.replace("./.:.:.", "./.:.").replace("50,50:100", "50,50")
    inp = tmp_path / "noads.vcf"
    inp.write_text(text)
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(str(inp), out)
    v = next(iter(VCF(out)))
    assert [g[:2] for g in v.genotypes] == [[0, 0], [-1, -1], [0, 1]]
    ads = v.format("ADS")[:, 0]
    assert (ads[0], ads[2]) == (100, 100) and ads[1] < 0


def test_missing_ad_sample_is_fitted_to_a_haploid_output(tmp_path):
    from cyvcf2 import VCF

    for gt, want in (("./.", -1), ("1/1", 1), ("0/1", -1)):   # a het has no haploid call
        out = str(tmp_path / "out.vcf")
        filter_ad_regenotype(_one_missing_vcf(tmp_path, gt_missing=gt), out, ploidy=1)
        v = next(iter(VCF(out)))
        assert [g[:-1] for g in v.genotypes] == [[0], [want], [0]]


def test_a_record_with_no_ad_in_any_sample_is_unchanged(tmp_path):
    from cyvcf2 import VCF

    inp = tmp_path / "in.vcf"
    inp.write_text(HEADER + "chr1\t100\t.\tA\tT\t.\t.\t.\tGT:AD:ADS\t0/1:.:.\t1/1:.:.\t./.:.:.\n")
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(str(inp), out)
    v = next(iter(VCF(out)))
    assert [g[:2] for g in v.genotypes] == [[0, 1], [1, 1], [-1, -1]]


# ---- the default het threshold --------------------------------------------------------

def test_default_calls_a_17_percent_minor_allele_and_not_a_9_percent_one(tmp_path):
    """548,118 is a real PfCRT-duplication carrier whose second copy the old 0.2 dropped."""
    from cyvcf2 import VCF

    inp = tmp_path / "in.vcf"
    inp.write_text(HEADER + "chr1\t100\t.\tA\tG\t.\t.\t.\tGT:AD:ADS\t"
                            "0/1:548,118:666\t0/1:91,9:100\t0/1:90,10:100\n")
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(str(inp), out)
    v = next(iter(VCF(out)))
    assert [g[:2] for g in v.genotypes] == [[0, 1], [0, 0], [0, 1]]


def test_function_command_and_pipeline_share_the_default():
    import inspect

    from plasgenomicsutils.scripts.vcf.filter_ad_regenotype import (
        get_parser_filter_ad_regenotype)

    fn = inspect.signature(filter_ad_regenotype).parameters["het_min_af"].default
    cli = get_parser_filter_ad_regenotype().get_default("het_min_af")
    assert fn == cli == 0.1


# ---- indels and `*` keep a stricter het threshold ------------------------------------
# The step exists partly to save a good SNP where a handful of samples carry a low-level
# indel (a common sWGA artifact): one surviving call of it and `biallelic_snp_filter
# --snps-only` drops the record. So a het naming an indel needs more than a SNP het does.

def _snp_and_indel_vcf(tmp_path):
    inp = tmp_path / "in.vcf"
    inp.write_text(HEADER +
                   # a 15% SNP, a 15% indel, a 25% indel
                   "chr1\t100\t.\tA\tG,ATT\t.\t.\t.\tGT:AD:ADS\t"
                   "0/1:85,15,0:100\t0/2:85,0,15:100\t0/2:75,0,25:100\n"
                   # the same with the spanning deletion; S3 is mostly `*` with 15% reference
                   "chr1\t200\t.\tA\tG,*\t.\t.\t.\tGT:AD:ADS\t"
                   "0/1:85,15,0:100\t0/2:85,0,15:100\t0/2:15,0,85:100\n"
                   # S1's 12% SNP is called past a deeper 15% indel that does not qualify
                   "chr1\t300\t.\tAT\tGT,A\t.\t.\t.\tGT:AD:ADS\t"
                   "0/2:73,12,15:100\t0/1:85,15,0:100\t0/0:100,0,0:100\n")
    return str(inp)


def _gts(path):
    from cyvcf2 import VCF
    return {v.POS: [g[:2] for g in v.genotypes] for v in VCF(path)}


def test_indel_hets_need_the_stricter_threshold(tmp_path):
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(_snp_and_indel_vcf(tmp_path), out, singletons=None)
    assert _gts(out) == {100: [[0, 1], [0, 0], [0, 2]],
                         200: [[0, 1], [0, 0], [2, 2]],
                         300: [[0, 1], [0, 1], [0, 0]]}


def test_indel_threshold_can_be_matched_to_the_snp_one(tmp_path):
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(_snp_and_indel_vcf(tmp_path), out, singletons=None,
                         het_min_af_indel=0.1)
    assert _gts(out) == {100: [[0, 1], [0, 2], [0, 2]],
                         200: [[0, 1], [0, 2], [0, 2]],
                         300: [[0, 2], [0, 1], [0, 0]]}


def test_indel_threshold_applies_when_restricted_to_called_alleles(tmp_path):
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(_snp_and_indel_vcf(tmp_path), out, singletons=None,
                         restrict_to_called=True)
    assert _gts(out)[100] == [[0, 1], [0, 0], [0, 2]]


def test_command_indel_default_matches_the_function():
    import inspect

    from plasgenomicsutils.scripts.vcf.filter_ad_regenotype import (
        get_parser_filter_ad_regenotype)

    fn = inspect.signature(filter_ad_regenotype).parameters["het_min_af_indel"].default
    assert fn == get_parser_filter_ad_regenotype().get_default("het_min_af_indel") == 0.2


# ---- read tiers: the lower the fraction, the more reads a SNP het needs ---------------

TIERS = [[0.2, 2], [0.1, 5], [0.05, 20]]


def _tier_vcf(tmp_path, rows):
    inp = tmp_path / "tiers.vcf"
    inp.write_text(HEADER + "".join(
        f"chr1\t{pos}\t.\tA\t{alt}\t.\t.\t.\tGT:AD:ADS\t" +
        "\t".join(f"0/0:{ad}:{sum(int(x) for x in ad.split(','))}" for ad in ads) + "\n"
        for pos, alt, ads in rows))
    return str(inp)


def test_tiers_scale_the_reads_needed_to_the_fraction(tmp_path):
    inp = _tier_vcf(tmp_path, [
        (100, "G", ("8,2", "18,2", "45,5")),          # 20%/2 yes, 10%/2 no, 10%/5 yes
        (200, "G", ("380,20", "361,19", "970,30")),   # 5%/20 yes, 5%/19 no, 3%/30 no
        (300, "G", ("20,380", "2,18", "548,118")),    # the minor allele can be the reference
    ])
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(inp, out, het_tiers=TIERS)
    assert _gts(out) == {100: [[0, 1], [0, 0], [0, 1]],
                         200: [[0, 1], [0, 0], [0, 0]],
                         300: [[0, 1], [1, 1], [0, 1]]}


def test_tiers_are_off_by_default(tmp_path):
    inp = _tier_vcf(tmp_path, [(100, "G", ("18,2", "380,20", "45,5"))])
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(inp, out)
    assert _gts(out) == {100: [[0, 1], [0, 0], [0, 1]]}


def test_tiers_leave_the_indel_threshold_alone(tmp_path):
    inp = _tier_vcf(tmp_path, [
        # 15% indel on 150 reads no; 25% indel yes; a 6% SNP is called past a 10% indel
        (100, "G,ATT", ("850,0,150", "75,0,25", "840,60,100")),
        # mostly `*`, 15% reference: still a het naming `*`, so still held to 20%
        (200, "G,*", ("150,0,850", "940,60,0", "100,0,0")),
    ])
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(inp, out, het_tiers=TIERS, singletons=None)
    assert _gts(out) == {100: [[0, 0], [0, 2], [0, 1]],
                         200: [[2, 2], [0, 1], [0, 0]]}


def test_tiers_apply_when_restricted_to_called_alleles(tmp_path):
    text = open(_tier_vcf(tmp_path, [(100, "G", ("380,20", "18,2", "380,20"))])).read()
    inp = tmp_path / "called.vcf"
    inp.write_text(text.replace("0/0:380,20:400\t0/0:18,2", "0/1:380,20:400\t0/1:18,2"))
    out = str(tmp_path / "out.vcf")
    filter_ad_regenotype(str(inp), out, het_tiers=TIERS, restrict_to_called=True)
    assert _gts(out) == {100: [[0, 1], [0, 0], [0, 0]]}     # S3 was called 0/0: not promoted


def test_tiers_read_the_same_from_the_command_line_and_a_config():
    from plasgenomicsutils.lib.regenotype import parse_het_tiers
    from plasgenomicsutils.scripts.vcf.filter_ad_regenotype import (
        get_parser_filter_ad_regenotype)

    want = [(0.2, 2), (0.1, 5), (0.05, 20)]
    assert parse_het_tiers("0.05:20, 0.2:2,0.1:5") == want     # any order
    assert parse_het_tiers(TIERS) == want
    assert parse_het_tiers(None) is None
    assert get_parser_filter_ad_regenotype().get_default("het_tiers") is None


@pytest.mark.parametrize("bad, says", [
    ("0.1", "MIN_AF:MIN_READS"),
    ("0.1:x", "MIN_AF:MIN_READS"),
    ("", "MIN_AF:MIN_READS"),
    ("0.6:2", "between 0 and 0.5"),
    ("0.1:0", "at least 1 read"),
    ("0.1:5,0.1:9", "more than once"),
    ("0.2:10,0.1:5", "more reads"),         # the 0.2 tier could never matter
])
def test_tiers_that_cannot_be_meant_are_refused(bad, says):
    from plasgenomicsutils.lib.regenotype import parse_het_tiers

    with pytest.raises(SystemExit, match=says):
        parse_het_tiers(bad)


def test_a_tier_below_the_cleaning_frequency_is_refused(tmp_path):
    """AD cleaning zeroes the allele first, so the tier would silently never fire."""
    inp = _tier_vcf(tmp_path, [(100, "G", ("95,5", "95,5", "95,5"))])
    with pytest.raises(SystemExit, match="min_freq"):
        filter_ad_regenotype(inp, str(tmp_path / "out.vcf"), min_freq=0.06, het_tiers=TIERS)


def test_tiers_run_from_a_pipeline_config(tmp_path):
    from plasgenomicsutils.lib.filter_pipeline import run_pipeline

    inp = _tier_vcf(tmp_path, [(100, "G", ("380,20", "18,2", "45,5"))])
    cfg = {"steps": [{"name": "filter_ad_regenotype", "ext": "vcf",
                      "params": {"het_tiers": TIERS}}]}
    run_pipeline(inp, str(tmp_path / "o"), cfg, emit_snp_bed=False)
    out = next((tmp_path / "o").glob("*filter_ad_regenotype.vcf"))
    assert _gts(str(out)) == {100: [[0, 1], [0, 0], [0, 1]]}
