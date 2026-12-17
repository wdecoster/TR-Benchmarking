"""Read the VCF of any benchmarked tool into one common, length-only form.

A *call* is the pair (or single value, on haploid chrX/chrY of XY samples) of allele lengths of one catalog locus:
the length in bp of the repeat allele over the catalog interval, which is the number that every tool can give and
that is comparable between tools. Sequences are optional (`Call.seqs`, used by the sequence-level metrics in metrics.py): the tools that
write REF/ALT sequences (SEQ_TOOLS) give the sequence of each called allele over the catalog interval; inquiSTR,
mahi-mahi and straglr report lengths only and have no sequences.

Per tool, the length comes from the most direct field of its VCF, not from REF/ALT, wherever the tool has one:
  strdust, inquistr   FORMAT/FRB  (full allele length)
  atarva              FORMAT/AL   (allele length)
  straglr             INFO/RB     (allele sizes; GT indexes [reference, RB...])
  mahimahi            FORMAT/BPCN (allele length in bp per haplotype); filtered records (FILTER not PASS) are
                      kept and marked in `flags`
For the others the length is the catalog length plus len(ALT) - len(REF) of the called allele: this does not depend
on how much flanking sequence a tool puts in REF (strkit and vamos shift the anchor by one base):
  longtr, medaka, strkit
  vamos (the `.fixed.vcf` with sequence alleles) uses len(ALT), see read_calls

Records without a usable genotype are returned as `None` (a record exists, the tool made no call). Loci without a
record are simply absent from the result.
"""
import glob
import gzip
import os
from typing import Dict, List, NamedTuple, Optional

import registry

HP_MIN = 9      # homopolymer length from which a locus counts as 'with a long homopolymer' (the GIAB second set: 1-2 % of the loci below 9 bp have no tool consensus, 21-74 % above)
SEQ_TOOLS = tuple(t for t in registry.names(sequences=True) if not registry.tools()[t].get('alias_of'))     # tools whose VCF carries the allele sequences (tools.json; aliases such as vamos_old are mapped in writes_sequences)
TOOLS = ('abacus', 'atarva', 'inquistr', 'inquistr_unphased', 'longtr', 'mahimahi', 'medaka', 'straglr', 'strdust', 'strkit', 'tandemtwister', 'treat', 'vamos', 'vamos_old')


class Locus(NamedTuple):
    chrom: str
    start: int      # 0-based, as in the catalog
    end: int
    motif: str
    long_hp: bool = False     # the reference interval contains a homopolymer of >= HP_MIN bp (needs the reference: read_catalog(..., ref=))

    @property
    def id(self) -> str:
        return f'{self.chrom}-{self.start}-{self.end}'

    @property
    def length(self) -> int:
        return self.end - self.start

    @property
    def motif_class(self) -> str:
        """'STR' for motifs of 1-6 bp, 'VNTR' for longer ones (the split the paper's catalog design asks for)."""
        return 'STR' if 1 <= len(self.motif) <= 6 else 'VNTR'


def writes_sequences(tool: str) -> bool:
    return {'inquistr_unphased': 'inquistr', 'vamos_old': 'vamos'}.get(tool, tool) in SEQ_TOOLS


# Loci a tool cannot take at all. They are reported as "not supported", not as failed calls or zeros.
def not_supported(tool: str, catalog: Dict[str, Locus]) -> List[str]:
    if tool == 'mahimahi':                       # refuses single-base motifs (see docs/ADAPTATIONS.md, A-mahimahi-3)
        return [k for k, l in catalog.items() if len(l.motif) == 1]
    return []


class Call(NamedTuple):
    lengths: Optional[List[int]]    # one value per haplotype; None = the tool made no call at this locus
    flags: str = ''                 # tool-specific remarks (for example STRdust's CLUSTERFAILURE), not interpreted
    seqs: Optional[List[str]] = None    # allele sequences over the catalog interval, one per length; None for length-only tools


def longest_homopolymer(seq: str) -> int:
    best = run = 0
    prev = ''
    for ch in seq.upper():
        run = run + 1 if ch == prev else 1
        prev = ch
        if run > best:
            best = run
    return best


def _fasta_index(ref: str) -> Dict[str, tuple]:
    idx = {}
    with open(ref + '.fai') as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))      # length, offset, bases per line, bytes per line
    return idx


def read_catalog(path: str, ref: Optional[str] = None) -> Dict[str, Locus]:
    """chrom, start (0-based), end, motif, ... as in benchmark-catalog-v2.strdust.bed. With `ref` (an indexed FASTA, the catalog's
    reference), `Locus.long_hp` is set for the loci whose reference interval holds a homopolymer of HP_MIN bp or more (any base; the
    longest run inside the catalog interval itself, none from the flanks)."""
    loci = {}
    idx = _fasta_index(ref) if ref else None
    fa = open(ref, 'rb') if ref else None
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith('#') or not line.strip():
                    continue
                f = line.rstrip('\n').split('\t')
                start, end = int(f[1]), int(f[2])
                hp = False
                if idx is not None:
                    length, off, lb, lw = idx[f[0]]
                    if end > length:
                        raise ValueError(f'{path}: {f[0]}:{start}-{end} is outside the reference ({length} bp)')
                    first = off + (start // lb) * lw + start % lb
                    last = off + ((end - 1) // lb) * lw + (end - 1) % lb
                    fa.seek(first)
                    seq = fa.read(last - first + 1).replace(b'\n', b'').replace(b'\r', b'').decode()
                    hp = longest_homopolymer(seq) >= HP_MIN
                locus = Locus(f[0], start, end, f[3], hp)
                loci[locus.id] = locus
    finally:
        if fa:
            fa.close()
    return loci


def _open(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def _info(field: str) -> Dict[str, str]:
    out = {}
    for item in field.split(';'):
        k, _, v = item.partition('=')
        out[k] = v
    return out


def _gt(gt: str) -> Optional[List[Optional[int]]]:
    """Allele indices of a GT string; None for a record without genotype at all."""
    if gt in ('.', './.', '.|.', ''):
        return None
    return [None if a == '.' else int(a) for a in gt.replace('|', '/').split('/')]


def _ints(text: str) -> List[Optional[int]]:
    """Integers of a comma-separated field; anything else ('NaN', '.') is None."""
    out = []
    for x in text.split(','):
        try:
            out.append(int(x))
        except ValueError:
            out.append(None)
    return out


def _prefix3(rec, info):
    id_ = rec[2]
    return '-'.join(id_.split('-')[:3]) if id_.count('-') == 2 else None


# how a record is matched to its catalog locus (chrom-start0-end); the rule of a tool is its "locus_key" in tools.json.
# A rule that returns None (strdust/longtr records without a catalog ID) falls back to pos1_end.
KEY_RULES = {
    'id_prefix3': _prefix3,
    'locusid': lambda rec, info: info['LOCUSID'],       # abacus: the LocusId of its JSON catalog = our ID
    'repid': lambda rec, info: info['REPID'],           # mahi-mahi: the catalog's own locus ID
    'medaka_id': lambda rec, info: '_'.join(rec[2].split('_')[:3]).replace('_', '-'),
    'atarva_info': lambda rec, info: f'{rec[0]}-{info["START"]}-{info["END"]}',
    'strkit_info': lambda rec, info: f'{rec[0]}-{info["BED_START"]}-{info["BED_END"]}',
    'pos0_end': lambda rec, info: f'{rec[0]}-{int(rec[1])}-{info["END"]}',      # straglr and TREAT write the 0-based catalog start as POS
    'pos1_end': lambda rec, info: f'{rec[0]}-{int(rec[1]) - 1}-{info["END"]}',  # inquiSTR, vamos: 1-based POS, END as in the catalog
}


def _key(tool: str, rec, info: Dict[str, str]) -> str:
    """Catalog locus ID (chrom-start0-end) of a record."""
    rule = registry.tools().get(tool, {}).get('locus_key', 'pos1_end')
    return KEY_RULES[rule](rec, info) or KEY_RULES['pos1_end'](rec, info)


def _from_alleles(rec, gt, cat_len, alt_is_full=False) -> List[Optional[int]]:
    """Catalog length + (len(ALT) - len(REF)) of each called allele; other symbolic or missing alleles give None; <DEL> and * give 0.
    With alt_is_full the ALT sequence length is the allele length (vamos, see read_calls)."""
    ref, alts = rec[3], rec[4].split(',') if rec[4] not in ('.', '') else []
    lengths = []
    for a in gt:
        if a is None:
            lengths.append(None)
        elif a == 0:
            # vamos (alt_is_full): the REF string itself is the allele (its length is the catalog length in 3.0.x; the 3.1.1 VCFs made before
            # A-vamos-4 have a REF one base short, and an allele equal to it is that long). Other tools: the catalog length.
            lengths.append(len(rec[3]) if alt_is_full else cat_len)
        elif a <= len(alts) and alts[a - 1] in ('<DEL>', '*'):
            lengths.append(0)                       # deletion of the whole repeat array: an empty allele, as in the paper
        elif a <= len(alts) and not alts[a - 1].startswith('<') and alts[a - 1] != '.':
            n = len(alts[a - 1]) if alt_is_full else cat_len + len(alts[a - 1]) - len(ref)
            lengths.append(n if n >= 0 else None)     # a negative length is not a call
        else:
            lengths.append(None)
    return lengths


def _allele_seq(rec, a, locus, full=False) -> Optional[str]:
    """Sequence of allele `a` (0 = REF) over the catalog interval, or None if it cannot be given reliably.

    The record's REF may reach beyond the catalog interval (flanking bases: LongTR, STRkit, ATaRVa and medaka write
    different amounts). The same number of bases is cut from both ends of the ALT sequence, so that the allele covers
    the catalog interval exactly. This is only done when it can be checked: REF must span the interval, and the ALT must
    carry the same flank bases as REF (a tool that trims or changes its flanks gives None, never a silently shifted
    sequence). With `full` (vamos) the ALT sequence is the allele, and the reference allele is REF itself, but only when
    the (fixed) REF has the length of the catalog interval (fix-vcf.py fetches exactly that interval, whatever POS convention the vamos version uses); otherwise it has none."""
    ref, alts = rec[3], rec[4].split(',') if rec[4] not in ('.', '') else []
    if a is None:                      # a missing allele of a partial call (./1): no sequence
        return None
    if a == 0:
        s = ref
    elif a <= len(alts) and alts[a - 1] in ('<DEL>', '*'):
        return ''
    elif a <= len(alts) and not alts[a - 1].startswith('<') and alts[a - 1] != '.':
        s = alts[a - 1]
    else:
        return None
    if full:
        if a == 0 and len(ref) != locus.end - locus.start:      # fix-vcf.py fetches REF = the catalog interval; POS is 0- or 1-based by vamos version
            return None
        return s.upper()
    pos = int(rec[1])
    left, right = locus.start + 1 - pos, pos + len(ref) - 1 - locus.end
    if left < 0 or right < 0 or len(s) < left + right:
        return None                                    # REF does not span the catalog interval, or ALT shorter than the flanks
    if a != 0 and (s[:left].upper() != ref[:left].upper() or (right and s[len(s) - right:].upper() != ref[len(ref) - right:].upper())):
        return None                                    # the tool changed its flanks: the positional cut would be wrong
    return s[left:len(s) - right].upper()


HAPLOID_XY = ('chrX', 'chrY')


TREAT_WINDOW = 20      # TREAT assembly mode (otter) pads every region by -wAss (default 20) on both sides in its FASTA


def _read_treat(path: str, catalog: Dict[str, Locus], karyotype: str) -> Dict[str, Call]:
    """TREAT (assembly mode). Its VCF is not a standard VCF (FORMAT keys and values are separated by ';', not ':'; genotypes are
    written as 0|0 whatever the alleles; `GT_LEN` is the catalog length + 1 because TREAT reads the BED start as 1-based), so the calls
    are taken from the assembled sequences that otter writes next to the VCF (`otter_local_asm/<chrom>.fa`, header
    `<chrom>.fa#<region>#<allele index>#...`): the sequence over the catalog interval is the assembled sequence without the
    TREAT_WINDOW bases of padding on both sides. A region with one assembled allele is a homozygous call (the same sequence twice);
    the VCF supplies the region (ID column, `chr:start-end` = the catalog locus) and the QC status (PASS or NO_ASSEMBLY).
    Needs the run's `-wAss` to equal TREAT_WINDOW (the default). See docs/ADAPTATIONS.md (A-treat-1).
    """
    with _open(path) as fh:
        for line in fh:       # the VCF of v2.0.0 has the ##TREAT_coordinates header; the header-less records that timing.nf keeps are recognised by FORMAT (':' separated, not ';')
            if line.startswith('##TREAT_coordinates') or (not line.startswith('#') and line.split('\t')[8].startswith('GT:')):
                return _read_treat_standard(path, catalog, karyotype)
            if not line.startswith('#'):
                break
    asm: Dict[str, Dict[int, str]] = {}
    for fa in glob.glob(os.path.join(os.path.dirname(os.path.abspath(path)), 'otter_local_asm', '*.fa')):
        region = None
        with open(fa) as fh:
            for line in fh:
                line = line.rstrip('\n')
                if line.startswith('>'):
                    parts = line[1:].split('#')
                    region = parts[1]
                    asm.setdefault(region, {})[int(parts[2])] = ''
                    idx = int(parts[2])
                elif region:
                    asm[region][idx] += line.upper()
    calls: Dict[str, Call] = {}
    n_rec = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            n_rec += 1
            rec = line.rstrip('\n').split('\t')
            chrom, region = rec[0], rec[2]
            start, end = region.split(':')[1].split('-')
            key = f'{chrom}-{start}-{end}'
            if key not in catalog:
                continue
            fmt = dict(zip(rec[8].split(';'), rec[9].split(';')))
            alleles = asm.get(region, {})
            if fmt.get('QC') != 'PASS' or not alleles:
                calls[key] = Call(None, fmt.get('QC', ''))
                continue
            trimmed = [alleles[i][TREAT_WINDOW:len(alleles[i]) - TREAT_WINDOW] for i in sorted(alleles)]
            if len(trimmed) == 1:
                trimmed = trimmed * 2
            if karyotype == 'XY' and catalog[key].chrom in HAPLOID_XY:
                trimmed = trimmed[:1]
            calls[key] = Call([len(x) for x in trimmed], '', trimmed)
    if n_rec and len(calls) < n_rec / 2:
        raise ValueError(f'{path}: only {len(calls)} of {n_rec} records are catalog loci for treat')
    return calls


def _read_treat_standard(path: str, catalog: Dict[str, Locus], karyotype: str) -> Dict[str, Call]:
    """TREAT assembly mode, branch fix-vcf-format-and-coordinates (commit 220ef5b, issues #7 and #9): a standard VCF. POS is the BED start (the
    1-based position of the anchor base before the BED interval), END the BED end, REF and ALT start with the anchor base, GT indexes
    [REF] + ALT per haplotype, and GT_LEN excludes the anchor. The call of a haplotype is its sequence without the anchor base (so its
    length is the length over the catalog interval, as for every other tool); ID is `chr:POS-END`, the catalog locus is `chr-POS-END`.
    Records whose QC is not PASS are no-calls (reads mode, ALT '.' with GT '.|.', is not supported here). See docs/ADAPTATIONS.md (A-treat-2).
    """
    calls: Dict[str, Call] = {}
    n_rec = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            n_rec += 1
            rec = line.rstrip('\n').split('\t')
            chrom, pos, ref, alt = rec[0], rec[1], rec[3], rec[4]
            end = next((x[4:] for x in rec[7].split(';') if x.startswith('END=')), None)
            if end is None:
                raise ValueError(f'{path}: TREAT record {chrom}:{pos} has no INFO/END')
            key = f'{chrom}-{pos}-{end}'
            if key not in catalog:
                continue
            fmt = dict(zip(rec[8].split(':'), rec[9].split(':')))
            if fmt.get('QC') != 'PASS':
                calls[key] = Call(None, fmt.get('QC', ''))
                continue
            alleles = [ref] + ([] if alt == '.' else alt.split(','))
            gt = fmt['GT'].replace('/', '|').split('|')
            if '.' in gt or any(int(i) >= len(alleles) for i in gt):
                calls[key] = Call(None, 'NO_GENOTYPE')
                continue
            seqs = [alleles[int(i)][1:].upper() for i in gt]
            if karyotype == 'XY' and catalog[key].chrom in HAPLOID_XY:
                seqs = seqs[:1]
            calls[key] = Call([len(x) for x in seqs], '', seqs)
    if n_rec and len(calls) < n_rec / 2:
        raise ValueError(f'{path}: only {len(calls)} of {n_rec} records are catalog loci for treat')
    return calls


def _read_tandemtwister(path: str, catalog: Dict[str, Locus], karyotype: str) -> Dict[str, Call]:
    """TandemTwister 0.3.0 (`germline`, VCF). ID is `chr:start-end` of the catalog interval (0-based start, so the catalog locus is `chr-start-end`).
    REF is the reference over [start-1, end) (one anchor base before the interval); ALT lists only the alleles that differ from REF, each once
    (`.` for a homozygous reference call), and GT points into REF + ALT, so allele i of the call is that sequence without the anchor base.
    This is the 0.3.0 convention: in 0.1.0 and 0.2.0 ALT listed the two haplotypes and a heterozygous call with one reference allele pointed
    to the wrong ALT (author's release notes), so VCFs of those versions are not read correctly here. FILTER other than PASS or a missing GT is a
    no-call; loci without a record are not called. See docs/ADAPTATIONS.md (A-tandemtwister-1).
    """
    calls: Dict[str, Call] = {}
    n_rec = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            n_rec += 1
            rec = line.rstrip('\n').split('\t')
            key = rec[2].replace(':', '-')
            if key not in catalog:
                continue
            gt = _gt(dict(zip(rec[8].split(':'), rec[9].split(':'))).get('GT', '.')) if len(rec) > 9 else None
            if rec[6] != 'PASS' or gt is None:
                calls[key] = Call(None, rec[6] if rec[6] != 'PASS' else 'NO_GT')
                continue
            alleles = [rec[3]] + ([] if rec[4] in ('.', '') else rec[4].split(','))
            if karyotype == 'XY' and catalog[key].chrom in HAPLOID_XY:
                gt = gt[:1]
            if any(g is None or g >= len(alleles) for g in gt):
                calls[key] = Call(None, 'BAD_GT')
                continue
            seqs = [alleles[g][1:].upper() for g in gt]
            calls[key] = Call([len(x) for x in seqs], '', seqs)
    if n_rec and len(calls) < n_rec / 2:
        raise ValueError(f'{path}: only {len(calls)} of {n_rec} records are catalog loci for tandemtwister')
    return calls


def read_calls(tool: str, path: str, catalog: Dict[str, Locus], karyotype: str = 'XY') -> Dict[str, Call]:
    """Calls of one VCF, keyed by catalog locus ID. Records of loci that are not in the catalog are ignored, but
    at least half of the records must be in it (a different key scheme would otherwise read as "no calls").

    On chrX and chrY of an XY sample only the first allele counts, for every tool, as in the paper's script
    (`v.genotypes[0][:ploidy]`): tools that write two alleles there get no second chance. A call is a no-call when
    a value that counts is missing (so inquiSTR's `200,NaN` is a valid haploid call, `NaN,NaN` and `200,NaN` on an
    autosome are not).
    """
    if tool not in TOOLS:
        raise ValueError(f'unknown tool {tool}')
    if tool == 'tandemtwister':
        return _read_tandemtwister(path, catalog, karyotype)
    if tool == 'treat':
        return _read_treat(path, catalog, karyotype)
    tool = {'inquistr_unphased': 'inquistr', 'vamos_old': 'vamos'}.get(tool, tool)      # same output format (vamos 2.1.7 next to 3.x)
    calls: Dict[str, Call] = {}
    n_rec = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            n_rec += 1
            rec = line.rstrip('\n').split('\t')
            info = _info(rec[7])
            key = _key(tool, rec, info)
            locus = catalog.get(key)
            if locus is None and tool == 'vamos':
                # vamos 3.0.5 writes the 0-based catalog start as POS, 3.1.1 the 1-based one
                key = f'{rec[0]}-{int(rec[1])}-{info["END"]}'
                locus = catalog.get(key)
            if locus is None:
                continue
            fmt = dict(zip(rec[8].split(':'), rec[9].split(':')))
            gt = _gt(fmt.get('GT', '.'))
            flags = []
            if 'CLUSTERFAILURE' in rec[7].split(';'):       # QUICKREF is not a flag: it is a shortcut to a 0/0 call
                flags.append('CLUSTERFAILURE')
            if tool == 'mahimahi' and rec[6] not in ('PASS', '.'):
                flags.append(rec[6])
            flags = ','.join(flags)
            if gt is None:
                calls[key] = Call(None, flags)
                continue
            if tool == 'abacus':
                # one <CNV:TR> ALT per haplotype; INFO/CONS (--add-consensus-to-vcf) holds the consensus of each ALT allele over the
                # catalog interval, in the order of the ALT alleles (GT 1/1: one consensus used twice; 1|2: two)
                cons = [c.upper() for c in info.get('CONS', '').split(',')] if info.get('CONS') else []
                if not cons or any(a is None or a < 1 or a > len(cons) for a in gt):
                    calls[key] = Call(None, flags)
                    continue
                seqs_a = [cons[a - 1] for a in gt]
                if karyotype == 'XY' and locus.chrom in HAPLOID_XY:
                    seqs_a = seqs_a[:1]
                calls[key] = Call([len(s) for s in seqs_a], flags, seqs_a)
                continue
            lengths: Optional[List[Optional[int]]]
            field = {'strdust': 'FRB', 'inquistr': 'FRB', 'atarva': 'AL', 'mahimahi': 'BPCN'}.get(tool)
            if field and field in fmt:
                lengths = _ints(fmt[field])
            elif field:
                # no length field: STRdust 0.16 writes QUICKREF records (INFO flag) as `GT:SUP` with GT 0|0, i.e. the
                # reference allele, for loci it did not genotype in detail
                lengths = _from_alleles(rec, gt, locus.length)
            elif tool == 'straglr':
                rb = [x for x in _ints(info['RB']) if x is not None] if 'RB' in info else []
                table = [locus.length] + rb
                idx = gt * 2 if len(gt) == 1 else gt        # straglr writes a single index for a homozygous call
                lengths = [table[i] if i is not None and i < len(table) else None for i in idx]
            else:
                # vamos' REF is always one base shorter than the catalog interval, and its ALT sequences are in the
                # frame of the catalog interval: 96% of its lengths equal inquiSTR's with len(ALT), and none with
                # the REF-relative length. To be confirmed against the assembly truth (a constant +-1 would show).
                lengths = _from_alleles(rec, gt, locus.length, alt_is_full=(tool == 'vamos'))
            if tool == 'mahimahi' and len(lengths) == 1 and len(gt) == 2:
                lengths = lengths * 2                   # mahi-mahi writes one value for a homozygous call
            haploid = karyotype == 'XY' and locus.chrom in HAPLOID_XY
            seqs = None
            if tool in SEQ_TOOLS:
                seqs = [_allele_seq(rec, a, locus, full=(tool == 'vamos')) for a in (gt[:1] if haploid else gt)]
                if any(x is None for x in seqs):
                    seqs = None
            if haploid:
                lengths = lengths[:1]
            if not lengths or any(x is None for x in lengths):
                calls[key] = Call(None, flags)
            else:
                calls[key] = Call(list(lengths), flags, seqs)
    if n_rec and len(calls) < n_rec / 2:
        raise ValueError(f'{path}: only {len(calls)} of {n_rec} records are catalog loci for {tool}: wrong catalog or key scheme?')
    return calls
