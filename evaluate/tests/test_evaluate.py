import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import calls as C
import metrics as M

CAT = {
    'chr1-100-130': C.Locus('chr1', 100, 130, 'CAG'),         # 30 bp, STR
    'chr1-200-260': C.Locus('chr1', 200, 260, 'CAGCAGCAGCAGCAG'),   # VNTR
    'chr2-50-60': C.Locus('chr2', 50, 60, 'A'),               # homopolymer, mahi-mahi cannot take it
}


CATX = dict(CAT, **{'chrX-500-530': C.Locus('chrX', 500, 530, 'CAG')})


def vcf(tmp_path, lines, name='x.vcf'):
    p = tmp_path / name
    p.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n' + '\n'.join(lines) + '\n')
    return str(p)


def test_inquistr_haploid_nan_second_value_is_a_valid_call_on_chrx_only(tmp_path):
    p = vcf(tmp_path, ['chrX\t501\t.\tN\t<STR>\t.\t.\tEND=530\tGT:RB:FRB\t1|2:3,NaN:33,NaN',
                       'chr1\t101\t.\tN\t<STR>\t.\t.\tEND=130\tGT:RB:FRB\t1|2:3,NaN:33,NaN'])
    c = C.read_calls('inquistr', p, CATX)
    assert c['chrX-500-530'].lengths == [33]                      # haploid: only the first value counts
    assert c['chr1-100-130'].lengths is None                      # diploid with a missing allele: no call
    assert C.read_calls('inquistr', p, CATX, karyotype='XX')['chrX-500-530'].lengths is None


def test_two_allele_tool_is_truncated_to_one_allele_on_chrx(tmp_path):
    p = vcf(tmp_path, ['chrX\t501\t.\t' + 'A' * 30 + '\t' + 'A' * 33 + '\t.\t.\tEND=530\tGT\t0/1'])
    assert C.read_calls('longtr', p, CATX)['chrX-500-530'].lengths == [30]


def test_deleted_repeat_array_is_an_empty_allele(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\tchr1-100-130\t' + 'A' * 30 + '\t<DEL>\t.\t.\tEND=130\tGT\t0/1'])
    assert C.read_calls('longtr', p, CAT)['chr1-100-130'].lengths == [30, 0]


def test_straglr_gt_forms(tmp_path):
    p = vcf(tmp_path, ['chr1\t100\t.\tA\t<CNV:TR>\t.\tPASS\tEND=130;RB=45\tGT\t1',        # homozygous, one index
                       'chr1\t200\t.\tA\t\t.\tPASS\tEND=260\tGT\t0'])                       # reference, no RB
    c = C.read_calls('straglr', p, CAT)
    assert c['chr1-100-130'].lengths == [45, 45] and c['chr1-200-260'].lengths == [60, 60]


def test_wrong_key_scheme_is_an_error_not_zero_calls(tmp_path):
    p = vcf(tmp_path, ['chr1\t999\tx\tA\tT\t.\t.\tEND=1000\tGT:FRB\t0/1:1,2'] * 3)
    try:
        C.read_calls('inquistr', p, CAT)
    except ValueError:
        return
    raise AssertionError('expected a ValueError')


def test_replicate_file_names_with_underscored_tools():
    import replicate_agreement as R
    m = R.NAME.search('calls_2026-11-22_13-28_3_inquistr_unphased_0.28.2_rep2.tsv.gz')
    assert (m['tool'], m['version'], m['rep']) == ('inquistr_unphased', '0.28.2', '2')
    assert R.NAME.search('calls_s_1_vamos_old_2.1.7_rep1.tsv.gz')['tool'] == 'vamos_old'


def test_status():
    assert [M.status(d, 3) for d in (0, 1, -1, 2, 3, -3, 4)] == ['MATCH', 'ONE-OFF', 'ONE-OFF', 'MOTIF-OFF', 'MOTIF-OFF', 'MOTIF-OFF', 'MISMATCH']


def test_pairing_ignores_haplotype_order():
    assert M.pair_alleles([30, 45], [45, 30]) == [(30, 30), (45, 45)] or sorted(M.pair_alleles([30, 45], [45, 30])) == [(30, 30), (45, 45)]
    assert M.pair_alleles([40], [30, 50]) == [(40, 30), (40, 50)]       # one called allele vs two truth alleles
    assert M.pair_alleles([30, 60], [31]) == [(30, 31)]                   # haploid truth: closest called allele


def test_strdust_uses_frb(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\tchr1-100-130\tA\tT\t.\t.\tEND=130\tGT:RB:FRB\t0/1:0,3:30,33'])
    c = C.read_calls('strdust', p, CAT)['chr1-100-130']
    assert c.lengths == [30, 33] and c.flags == ''      # the sequences (here the one-base REF/ALT) are not used for the length


def test_strdust_quickref_record_without_lengths_is_reference(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\t.\t' + 'A' * 30 + '\t.\t.\t.\tQUICKREF;END=130\tGT:SUP\t0|0:.,.'])
    assert C.read_calls('strdust', p, CAT)['chr1-100-130'].lengths == [30, 30]


def test_vcf_without_genotype_is_a_no_call(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\tchr1-100-130\tA\t.\t.\t.\tEND=130\tGT:RB:FRB\t./.:.:.'])
    assert C.read_calls('strdust', p, CAT)['chr1-100-130'].lengths is None


def test_ref_alt_length_is_independent_of_padding(tmp_path):
    # strkit anchors one base before the locus: REF 31 bp, ALT 3 bp longer than REF -> 33 bp allele
    p = vcf(tmp_path, ['chr1\t100\tlocus1\t' + 'A' * 31 + '\t' + 'A' * 34 + '\t.\t.\tBED_START=100;BED_END=130\tGT\t1/0'])
    assert C.read_calls('strkit', p, CAT)['chr1-100-130'].lengths == [34 - 31 + 30, 30]


def test_mahimahi_homozygous_has_one_value_and_homopolymers_are_not_supported(tmp_path):
    p = vcf(tmp_path, ['chr1\t100\t.\tA\t<STR3>\t.\tMotifBias\tEND=130;REPID=chr1-100-130\tGT:BPCN\t1/1:30'])
    c = C.read_calls('mahimahi', p, CAT)['chr1-100-130']
    assert c.lengths == [30, 30] and c.flags == 'MotifBias'
    assert C.not_supported('mahimahi', CAT) == ['chr2-50-60']
    assert C.not_supported('strdust', CAT) == []


def test_concordance_all_loci_counts_unsupported_as_not_called_and_homopolymer_free_analysis():
    calls = {'chr1-100-130': C.Call([30, 33]), 'chr1-200-260': C.Call(None)}
    truth = {'chr1-100-130': [33, 30], 'chr1-200-260': [60, 60], 'chr2-50-60': [10, 10]}
    r = M.concordance(calls, truth, CAT, not_supported=['chr2-50-60'])                 # main analysis: every locus
    assert r['STR']['n_loci'] == 2 and r['STR']['n_not_supported'] == 1                  # the homopolymer stays in
    assert r['STR']['call_rate'] == 0.5 and r['STR']['MATCH'] == 1.0 and r['STR']['exact_genotype'] == 1.0
    assert r['STR']['n_truth'] == 2 and r['STR']['exact_of_truth_loci'] == 0.5           # the unsupported locus counts as wrong
    assert r['VNTR']['n_record'] == 1 and r['VNTR']['n_called'] == 0 and r['VNTR']['call_rate'] == 0.0
    assert r['VNTR']['MATCH'] is None                                                    # nothing to compare
    assert r['all']['n_loci'] == 3 and r['all']['n_called'] == 1
    h = M.concordance(calls, truth, CAT, not_supported=['chr2-50-60'], analysis='no_homopolymers')
    assert h['STR']['n_loci'] == 1 and h['STR']['n_not_supported'] == 0 and h['STR']['call_rate'] == 1.0
    assert h['all']['n_loci'] == 2 and h['all']['exact_of_truth_loci'] == 0.5

def test_edit_distance_matches_a_reference_implementation():
    import random

    def dp(a, b):
        prev = list(range(len(b) + 1))
        for i, x in enumerate(a, 1):
            cur = [i]
            for j, y in enumerate(b, 1):
                cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y)))
            prev = cur
        return prev[-1]
    rnd = random.Random(1)
    for _ in range(500):
        al = rnd.choice(['AC', 'ACGT', 'A'])
        a = ''.join(rnd.choice(al) for _ in range(rnd.randint(0, 30)))
        b = ''.join(rnd.choice(al) for _ in range(rnd.randint(0, 30)))
        assert M.edit_distance(a, b) == dp(a, b)


def test_allele_sequence_is_cut_to_the_catalog_interval(tmp_path):
    # catalog chr1:100-130 (30 bp). The record has 5 flank bases on both sides in REF and ALT (LongTR style)
    flank_l, flank_r = 'TTTTT', 'GGGGG'
    ref = 'CAG' * 10
    alt = 'CAG' * 12
    p = vcf(tmp_path, [f'chr1\t96\tchr1-100-130\t{flank_l}{ref}{flank_r}\t{flank_l}{alt}{flank_r}\t.\t.\tEND=130\tGT\t1|0'])
    c = C.read_calls('longtr', p, CAT)['chr1-100-130']
    assert c.lengths == [36, 30] and c.seqs == [alt, ref]


def test_length_only_tool_has_no_sequences_and_vamos_alt_is_taken_whole(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\t.\tN\t<STR>\t.\t.\tEND=130\tGT:RB:FRB\t1|1:3,3:33,33'])
    assert C.read_calls('inquistr', p, CAT)['chr1-100-130'].seqs is None
    alt = 'CAG' * 11
    p = vcf(tmp_path, [f'chr1\t101\t.\tA\t{alt}\t.\t.\tEND=130\tGT\t1/1'], 'v.vcf')
    c = C.read_calls('vamos', p, CAT)['chr1-100-130']
    assert c.seqs == [alt, alt]


def test_sequence_concordance_counts_a_missing_call_as_wrong_and_pairs_by_edit_distance():
    ref = 'CAG' * 10
    other = 'CAG' * 9 + 'CAA'
    cat = {'chr1-100-130': C.Locus('chr1', 100, 130, 'CAG'), 'chr1-200-260': C.Locus('chr1', 200, 260, 'CAGCAGCAGCAGCAG')}
    calls = {'chr1-100-130': C.Call([30, 30], '', [other, ref])}               # haplotype order swapped
    truth = {'chr1-100-130': [ref, other], 'chr1-200-260': ['A' * 60, 'A' * 60]}
    r = M.sequence_concordance(calls, truth, cat)
    assert r['all']['n_truth_seq'] == 2 and r['all']['n_seq_eval'] == 1
    assert r['all']['seq_exact_genotype'] == 1.0 and r['all']['seq_exact_of_truth_loci'] == 0.5
    assert M.sequence_concordance({'x': C.Call([1], '', None)}, truth, cat) is None


def test_sequence_edit_distance_is_reported():
    cat = {'chr1-100-130': C.Locus('chr1', 100, 130, 'CAG')}
    ref = 'CAG' * 10
    calls = {'chr1-100-130': C.Call([33, 30], '', [ref + 'CAG', ref])}
    r = M.sequence_concordance(calls, {'chr1-100-130': [ref, ref]}, cat)
    assert r['STR']['mean_edit_distance'] == 1.5 and r['STR']['seq_exact_alleles'] == 0.5


def test_command_line_evaluates_one_output_with_sequences(tmp_path):
    import json
    import subprocess
    ref = 'CAG' * 10
    cat = tmp_path / 'cat.bed'
    cat.write_text('chr1\t100\t130\tCAG\n')
    (tmp_path / 't.tsv').write_text('chr1-100-130\t30\t30\n')
    (tmp_path / 'ts.tsv').write_text(f'chr1-100-130\t{ref}\t{ref}\n')
    v = vcf(tmp_path, [f'chr1\t101\tchr1-100-130\t{ref}\t{ref}A\t.\t.\tEND=130\tGT:FRB\t1|0:31,30'], 'S.strdust.sorted.vcf')
    ev = os.path.join(os.path.dirname(__file__), '..', 'evaluate.py')
    out = subprocess.run([sys.executable, ev, '--catalog', str(cat), '--tool', 'strdust', '--version', 'x', '--vcf', v, '--sample', 'S',
                          '--karyotype', 'XY', '--truth', str(tmp_path / 't.tsv'), '--truth-seq', str(tmp_path / 'ts.tsv'),
                          '--json', str(tmp_path / 'o.json')], capture_output=True, text=True, check=True).stdout
    r = json.load(open(tmp_path / 'o.json'))['strdust x']['all_loci']['all']
    assert r['n_called'] == 1 and r['n_seq_eval'] == 1 and r['mean_edit_distance'] == 0.5 and 'seq_exact_alleles' in out


def test_partial_genotype_gives_no_sequence_and_no_crash(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\tchr1-100-130\t' + 'CAG' * 10 + '\t' + 'CAG' * 11 + '\t.\t.\tEND=130\tGT\t./1'])
    c = C.read_calls('longtr', p, CAT)['chr1-100-130']
    assert c.seqs is None


def test_vamos_305_writes_the_zero_based_start_as_pos(tmp_path):
    alt = 'CAG' * 10
    p = vcf(tmp_path, [f'chr1\t100\t.\tA\t{alt}\t.\t.\tEND=130\tGT\t1/1'])           # POS = 0-based start (3.0.5)
    assert C.read_calls('vamos', p, CAT)['chr1-100-130'].lengths == [30, 30]


def test_flank_that_differs_from_ref_gives_no_sequence_and_is_counted(tmp_path):
    ref = 'CAG' * 10
    good = 'TTTTT' + 'CAG' * 12 + 'GGGGG'
    bad = 'TTATT' + 'CAG' * 12 + 'GGGGG'                      # the tool changed a flank base
    p = vcf(tmp_path, [f'chr1\t96\tchr1-100-130\tTTTTT{ref}GGGGG\t{good},{bad}\t.\t.\tEND=130\tGT\t1/2'])
    c = C.read_calls('longtr', p, CAT)['chr1-100-130']
    assert c.lengths == [36, 36] and c.seqs is None
    r = M.sequence_concordance({'chr1-100-130': c}, {'chr1-100-130': [ref, ref]}, {'chr1-100-130': CAT['chr1-100-130']}, has_sequences=True)
    assert r['all']['n_seq_unavailable'] == 1 and r['all']['seq_exact_of_truth_loci'] == 0.0


def test_vamos_reference_allele_takes_its_sequence_from_ref_when_ref_is_the_catalog_interval(tmp_path):
    ref, alt = 'CAG' * 10, 'CAG' * 11
    p = vcf(tmp_path, [f'chr1\t101\t.\t{ref}\t{alt}\t.\t.\tEND=130\tGT\t0/1'])
    c = C.read_calls('vamos', p, CAT)['chr1-100-130']
    assert c.seqs == [ref, alt]


def test_vamos_old_reads_like_vamos_and_vamos_reference_allele_has_no_sequence(tmp_path):
    alt = 'CAG' * 11
    p = vcf(tmp_path, [f'chr1\t101\t.\t{"C" * 29}\t{alt}\t.\t.\tEND=130\tGT\t0/1'])
    c = C.read_calls('vamos_old', p, CAT)['chr1-100-130']
    assert c.lengths == [29, 33] and c.seqs is None      # the reference allele is the REF string, whatever its length


def test_negative_length_is_not_a_call_and_partial_haploid_genotype_is_consistent(tmp_path):
    p = vcf(tmp_path, ['chr1\t101\tchr1-100-130\t' + 'G' * 40 + 'TTT\tGGT\t.\t.\tEND=130\tGT\t1/1'])
    assert C.read_calls('longtr', p, CAT)['chr1-100-130'].lengths is None
    p = vcf(tmp_path, ['chrX\t501\tchrX-500-530\t' + 'CAG' * 10 + '\t' + 'CAG' * 11 + '\t.\t.\tEND=530\tGT\t1/.'], 'x.vcf')
    c = C.read_calls('longtr', p, CATX)['chrX-500-530']
    assert c.lengths == [33] and c.seqs == ['CAG' * 11]


def test_sequence_close_allows_five_percent_edit_distance_per_allele():
    cat = {'chr1-100-160': C.Locus('chr1', 100, 160, 'CAG'), 'chr1-200-260': C.Locus('chr1', 200, 260, 'CAG')}
    ref = 'CAG' * 20                                                         # 60 bp
    one_error = 'CAG' * 19 + 'CAA'                                          # 1 edit: 1.7 %
    four_errors = 'CAA' * 4 + 'CAG' * 16                                    # 4 edits: 6.7 %
    calls = {'chr1-100-160': C.Call([60, 60], '', [one_error, ref]), 'chr1-200-260': C.Call([60, 60], '', [four_errors, ref])}
    truth = {'chr1-100-160': [ref, ref], 'chr1-200-260': [ref, ref]}
    r = M.sequence_concordance(calls, truth, cat)['all']
    assert r['seq_exact_of_truth_loci'] == 0.0 and r['seq_close_of_truth_loci'] == 0.5


def test_abacus_lengths_and_sequences_come_from_the_consensus_per_alt_allele(tmp_path):
    ref, alt = 'CAG' * 10, 'CAG' * 11
    het = f'chr1\t100\tAbacus.chr1-100-130.1\tC\t<CNV:TR>,<CNV:TR>\t.\tPASS\tSVLEN=30,30;CONS={ref},{alt};LOCUSID=chr1-100-130;REPID=chr1-100-130\tGT:PS\t1|2:100'
    hom = f'chr1\t200\tAbacus.chr1-200-260.1\tC\t<CNV:TR>\t.\tPASS\tSVLEN=60;CONS={ref + ref};LOCUSID=chr1-200-260;REPID=chr1-200-260\tGT:PS\t1/1:.'
    nocall = 'chr1\t300\tAbacus.chr1-300-330.1\tC\t.\t.\tNoReads\tLOCUSID=chr1-300-330\tGT\t./.'
    cat = {'chr1-100-130': C.Locus('chr1', 100, 130, 'CAG'), 'chr1-200-260': C.Locus('chr1', 200, 260, 'CAG'), 'chr1-300-330': C.Locus('chr1', 300, 330, 'CAG')}
    p = vcf(tmp_path, [het, hom, nocall])
    r = C.read_calls('abacus', p, cat)
    assert r['chr1-100-130'].lengths == [30, 33] and r['chr1-100-130'].seqs == [ref, alt]
    assert r['chr1-200-260'].lengths == [60, 60] and r['chr1-200-260'].seqs == [ref + ref] * 2
    assert r['chr1-300-330'].lengths is None


def test_pathogenic_lengths_abacus():
    """extract_pathogenic_lengths.py: abacus allele lengths are the lengths of INFO/CONS, indexed by GT."""
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', 'scripts'))
    import extract_pathogenic_lengths as e
    f = 'chr1 100 id T <CNV:TR>,<CNV:TR> . PASS SVLEN=5;CONS=ACGTA,ACGTACGT GT:DP 1|2:10'.split()
    assert e.lengths_of(f, 'abacus') == [5, 8]
    f[9] = '1/1:10'
    assert e.lengths_of(f, 'abacus') == [5, 5]
    f[9] = '1:10'                      # haploid
    assert e.lengths_of(f, 'abacus') == [5]
    f[9] = './.:0'
    assert e.lengths_of(f, 'abacus') is None


def test_inquistr_haploid_gt(tmp_path):
    """inquiSTR >= 0.32 writes a haploid GT ('1') with one FRB value for chrX of a male sample; the call has one allele."""
    cat_bed = tmp_path / 'cat.bed'
    cat_bed.write_text('chrX\t100\t160\tCGG\tchrX-100-160\n')
    vcf = tmp_path / 's.vcf'
    vcf.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
                   'chrX\t101\t.\tN\t<STR>\t.\t.\tEND=160;SVTYPE=STR;SVLEN=1282\tGT:RB:FRB:SUPPORT:DP\t1:1282:1344:4:4\n')
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
    import calls as C
    cat = C.read_catalog(str(cat_bed))
    c = C.read_calls('inquistr', str(vcf), cat, 'XY')
    assert c['chrX-100-160'].lengths == [1344]


def test_within_bp_of_truth_loci():
    """within_1bp / within_3bp of truth loci: every allele within the tolerance; a locus without a call counts as wrong."""
    import os
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
    import calls as C
    import metrics as M
    loci = [C.Locus('chr1', 100 * i, 100 * i + 30, 'CAG') for i in range(1, 6)]
    cat = {l.id: l for l in loci}
    truth = {l.id: [30, 30] for l in loci}
    ids = [l.id for l in loci]
    calls = {ids[0]: C.Call([30, 30]), ids[1]: C.Call([31, 30]), ids[2]: C.Call([33, 30]), ids[3]: C.Call([40, 30])}   # the fifth has no record
    r = M.concordance(calls, truth, cat)['all']
    assert r['n_truth'] == 5
    assert abs(r['exact_of_truth_loci'] - 1 / 5) < 1e-9
    assert abs(r['within_1bp_of_truth_loci'] - 2 / 5) < 1e-9
    assert abs(r['within_3bp_of_truth_loci'] - 3 / 5) < 1e-9


def test_treat_standard_vcf(tmp_path):
    """TREAT branch fix-vcf-format-and-coordinates: POS = BED start (anchor base), ALT = assembled alleles, GT indexes REF + ALT, GT_LEN without anchor."""
    ref = 'T' + 'CAG' * 10                     # anchor + 30 bp
    alt = 'T' + 'CAG' * 8                      # anchor + 24 bp
    p = tmp_path / 'sample.vcf'
    p.write_text('##fileformat=VCFv4.2\n##source=TREAT (assembly-based)\n##TREAT_coordinates="POS is the BED start"\n'
                 '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
                 f'chr1\t100\tchr1:100-130\t{ref}\t{alt}\t.\t.\tEND=130;REF_LEN=30\tGT:QC:GT_LEN\t0|1:PASS:30,24\n'
                 f'chr1\t200\tchr1:200-260\t{"A" * 61}\t.\t.\t.\tEND=260;REF_LEN=60\tGT:QC:GT_LEN\t0|0:NO_ASSEMBLY:60,60\n'
                 f'chr2\t50\tchr2:50-60\t{"A" * 11}\t.\t.\t.\tEND=60;REF_LEN=10\tGT:QC:GT_LEN\t0|0:PASS:10,10\n')
    r = C.read_calls('treat', str(p), CAT, 'XY')
    assert r['chr1-100-130'].lengths == [30, 24] and r['chr1-100-130'].seqs == ['CAG' * 10, 'CAG' * 8]
    assert r['chr1-200-260'].lengths is None
    assert r['chr2-50-60'].lengths == [10, 10]


def test_tandemtwister_vcf(tmp_path):
    cat = {'chr1-100-106': C.Locus('chr1', 100, 106, 'CAG'), 'chr1-200-206': C.Locus('chr1', 200, 206, 'CAG'),
           'chr1-300-306': C.Locus('chr1', 300, 306, 'CAG'), 'chrX-50-56': C.Locus('chrX', 50, 56, 'CAG')}
    hdr = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
    rows = [
        'chr1\t100\tchr1:100-106\tACAGCAG\tACAGCAGCAG\t.\tPASS\t.\tGT\t0/1',       # het: reference + 3 bp longer
        'chr1\t200\tchr1:200-206\tACAGCAG\t.\t.\tPASS\t.\tGT\t0/0',                # homozygous reference
        'chr1\t300\tchr1:300-306\tACAGCAG\tACAGCAGCAG\t.\tLOWQUAL\t.\tGT\t1/1',   # filtered
        'chrX\t50\tchrX:50-56\tACAGCAG\tACAG,ACAGCAGCAGCAG\t.\tPASS\t.\tGT\t2/1']  # haploid on XY: first allele only
    v = tmp_path / 's.vcf'
    v.write_text(hdr + '\n'.join(rows) + '\n')
    calls = C.read_calls('tandemtwister', str(v), cat, 'XY')
    assert calls['chr1-100-106'].lengths == [6, 9] and calls['chr1-100-106'].seqs == ['CAGCAG', 'CAGCAGCAG']
    assert calls['chr1-200-206'].lengths == [6, 6]
    assert calls['chr1-300-306'].lengths is None
    assert calls['chrX-50-56'].lengths == [12]


def test_long_homopolymer_catalog_and_analyses(tmp_path):
    """read_catalog(ref=) flags loci with a run of >= HP_MIN identical bases; the two analyses split the loci and leave nothing out."""
    fa = tmp_path / 'ref.fa'
    chr1 = 'ACGT' * 30 + 'A' * 12 + 'ACGT' * 30          # 12 bp homopolymer at 120-132
    fa.write_text('>chr1\n' + '\n'.join(chr1[i:i + 60] for i in range(0, len(chr1), 60)) + '\n')
    (tmp_path / 'ref.fa.fai').write_text(f'chr1\t{len(chr1)}\t6\t60\t61\n')
    bed = tmp_path / 'c.bed'
    bed.write_text('chr1\t100\t140\tCAG\tchr1-100-140\nchr1\t0\t60\tACGT\tchr1-0-60\nchr1\t118\t145\tA\tchr1-118-145\nchr1\t125\t145\tA\tchr1-125-145\n')
    cat = C.read_catalog(str(bed), str(fa))
    assert cat['chr1-100-140'].long_hp and cat['chr1-118-145'].long_hp and not cat['chr1-0-60'].long_hp
    assert not cat['chr1-125-145'].long_hp            # only 7 bp of the run lie inside this interval
    assert C.read_catalog(str(bed))['chr1-100-140'].long_hp is False          # without the reference nothing is flagged
    n = {an: sum(M.ANALYSES[an](l) for l in cat.values()) for an in ('all_loci', 'with_long_homopolymer', 'without_long_homopolymer')}
    assert n['with_long_homopolymer'] + n['without_long_homopolymer'] == n['all_loci'] == 4
    assert C.longest_homopolymer('ACGGGGT') == 4 and C.longest_homopolymer('') == 0


if __name__ == '__main__':      # runs without pytest: python3 tests/test_evaluate.py
    import inspect
    import pathlib
    import tempfile
    n = 0
    for name, fn in sorted(globals().items()):
        if name.startswith('test_') and callable(fn):
            with tempfile.TemporaryDirectory() as d:
                fn(pathlib.Path(d)) if inspect.signature(fn).parameters else fn()
            n += 1
    print(f'{n} tests passed')
