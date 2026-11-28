"""Without pysam on the test machine: python3 tests/test_fix_vcf.py. The fasta is replaced by a small fake (fix-vcf.py imports pysam at the top, so a stub module is used)."""
import importlib.util
import os
import sys
import types

sys.modules.setdefault('pysam', types.SimpleNamespace(FastaFile=object))
spec = importlib.util.spec_from_file_location('fixvcf', os.path.join(os.path.dirname(__file__), '..', 'scripts', 'fix-vcf.py'))
fixvcf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixvcf)

SEQ = 'N' * 100 + 'ACGTACGTAC' + 'N' * 20           # chr1 0-based 100..109 is ACGTACGTAC


class Fasta:
    def fetch(self, chrom, start0, end0):
        return SEQ[start0:end0]


def row(pos):
    # catalog interval chr1 100..110 (0-based start 100, 10 bp); one sample allele equal to the reference interval, one longer
    return f'chr1\t{pos}\t.\tN\t<VNTR>\t.\tPASS\tEND=110;RU=AC;SVTYPE=VNTR;ALTANNO_H1=0;LEN_H1=1;ALTANNO_H2=0;LEN_H2=1;\tGT:RS\t1/2:ACGTACGTAC,ACGTACGTACAC'


def test_pos_base_0_vamos_305_ref_is_the_catalog_interval_and_the_matching_allele_becomes_0():
    f = fixvcf.fix_row(row(100), Fasta(), 0).split('\t')
    assert f[3] == 'ACGTACGTAC' and f[9].split(':')[0] == '0/1'


def test_pos_base_1_vamos_311_ref_is_the_catalog_interval_too():
    f = fixvcf.fix_row(row(101), Fasta(), 1).split('\t')
    assert f[3] == 'ACGTACGTAC' and f[9].split(':')[0] == '0/1'


def test_wrong_pos_base_gives_a_ref_one_base_short():
    f = fixvcf.fix_row(row(101), Fasta(), 0).split('\t')
    assert len(f[3]) == 9


if __name__ == '__main__':
    test_pos_base_0_vamos_305_ref_is_the_catalog_interval_and_the_matching_allele_becomes_0()
    test_pos_base_1_vamos_311_ref_is_the_catalog_interval_too()
    test_wrong_pos_base_gives_a_ref_one_base_short()
    print('3 tests passed')
