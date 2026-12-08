#!/usr/bin/env python3
"""Sintetik NA12878 test verisi üreteci (sabit random seed).

Tüm varyant pozisyonları ORİJINAL referans (test/reference.fa) koordinatlarında
tutulur. İndel'ler VCF standardına uygun yazılır: POS, indel'den önceki bazın
1-tabanlı konumudur (yani indelin başlangıcından bir önceki baz).

Çıktılar:
  test/truth.vcf        ground-truth varyantları (sıkıştırılmamış)
  test/clinvar.vcf      ClinVar benzeri anotasyonlar (sıkıştırılmamış)
  test/reads_1.fq.gz    sentezlenmiş paired-end okumalar (R1)
  test/reads_2.fq.gz    sentezlenmiş paired-end okumalar (R2)

Not: test/truth.vcf.gz, test/truth.vcf.gz.tbi, test/clinvar.vcf.gz ve
test/clinvar.vcf.gz.tbi içeriği değişmediği için mevcut halleriyle
birlikte bırakılır (bunları yeniden üretmek bgzip/tabix gerektirir).

Kullanım: python test/make_test_data.py
"""

import gzip
import os
import random

SEED = 20261208
random.seed(SEED)

BASE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(BASE, "reference.fa")
TRUTH_VCF = os.path.join(BASE, "truth.vcf")
CLINVAR_VCF = os.path.join(BASE, "clinvar.vcf")
READS1 = os.path.join(BASE, "reads_1.fq.gz")
READS2 = os.path.join(BASE, "reads_2.fq.gz")

READ_LEN = 150
COVERAGE = 40          # yaklaşık ortalama derinlik (x)
INSERT_SIZE = 300      # parça (insert) boyutu, ortalama

# ---------------------------------------------------------------------------
# Ground-truth varyantları.
# (chrom, pos, ref, alt, gt)
#   pos:     1-tabanlı, ORİJINAL referans koordinatı.
#   ref/alt: VCF standarı. İndel'lerde POS indelin önceki bazını gösterir.
#   gt:      0/1 heterozigot, 1/1 homozigot alternatif.
# ---------------------------------------------------------------------------
VARIANTS = [
    # chr17 (BRCA1 bölgesi)
    ("17", 8680,   "A",   "AAC",   "1/1"),     # insertion
    ("17", 30364,  "G",   "A",     "1/1"),
    ("17", 3063,   "A",   "G",     "0/1"),
    ("17", 11953,  "ACCT","A",     "0/1"),     # deletion
    ("17", 16330,  "G",   "C",     "0/1"),
    ("17", 24904,  "G",   "T",     "1/1"),
    ("17", 36107,  "C",   "G",     "0/1"),
    ("17", 34491,  "T",   "C",     "1/1"),
    ("17", 21736,  "G",   "C",     "0/1"),
    ("17", 34956,  "C",   "G",     "1/1"),
    # chr13 (BRCA2 bölgesi)
    ("13", 32892,  "T",   "A",     "0/1"),
    ("13", 17737,  "A",   "C",     "0/1"),
    ("13", 2197,   "A",   "C",     "1/1"),
    ("13", 25587,  "T",   "A",     "1/1"),
    ("13", 21540,  "A",   "C",     "0/1"),
    ("13", 10513,  "G",   "C",     "1/1"),
    ("13", 4959,   "ACCG","A",     "0/1"),     # deletion
    ("13", 14353,  "C",   "G",     "0/1"),
    ("13", 19299,  "T",   "A",     "1/1"),
    ("13", 5916,   "CTT", "C",     "1/1"),     # deletion
    # chr7 (EGFR bölgesi)
    ("7",  21970,  "CG",  "C",     "0/1"),     # deletion
    ("7",  13018,  "G",   "A",     "1/1"),
    ("7",  19667,  "A",   "T",     "0/1"),
    ("7",  34715,  "C",   "G",     "0/1"),
    ("7",  29552,  "G",   "C",     "1/1"),
    ("7",  10319,  "T",   "A",     "1/1"),
    ("7",  24296,  "A",   "C",     "1/1"),
    ("7",  11309,  "A",   "C",     "1/1"),
    ("7",  27587,  "A",   "G",     "0/1"),
    ("7",  8746,   "C",   "CCGGG", "0/1"),     # insertion
]

# ClinVar benzeri anotasyonlar (bazıları truth ile çakışmaz -> kontrol amaçlı)
CLINVAR = [
    ("7",   34715, "C", "G", "Benign", "TestCondition1", "criteria_provided,single_submitter"),
    ("17",  21736, "G", "C", "Pathogenic", "TestCondition2", "criteria_provided,single_submitter"),
    ("17",  30364, "G", "A", "Uncertain_significance", "TestCondition3", "criteria_provided,single_submitter"),
    ("13",  17737, "A", "C", "Benign", "TestCondition4", "criteria_provided,single_submitter"),
    ("7",   21970, "CG", "C", "Pathogenic", "TestCondition5", "criteria_provided,single_submitter"),
    ("7",   27587, "A", "G", "Uncertain_significance", "TestCondition6", "criteria_provided,single_submitter"),
    ("7",   30824, "T", "A", "Pathogenic", "NoMatchCondition", "no_assertion_criteria_provided"),
    ("13",  25881, "C", "G", "Pathogenic", "NoMatchCondition", "no_assertion_criteria_provided"),
]


def read_fasta(path):
    chroms = {}
    name = None
    seq = []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    chroms[name] = "".join(seq)
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip())
    if name is not None:
        chroms[name] = "".join(seq)
    return chroms


def snp_or_indel_type(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    return "INDEL"


def write_vcf(path, contigs, records, header_lines=None):
    lines = [
        "##fileformat=VCFv4.2",
        '##INFO=<ID=CLNSIG,Number=1,Type=String,Description="Clinical significance">',
        '##INFO=<ID=CLNDN,Number=.,Type=String,Description="Condition name">',
        '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="Review status">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    ]
    for cid, length in contigs:
        lines.append(f"##contig=<ID={cid},length={length}>")
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878")
    if header_lines:
        lines = header_lines + lines
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
        for rec in records:
            f.write("\t".join(rec) + "\n")


def allele_seq(ref, alt, gt):
    """gt'ye göre okunmaya yazılacak dizi."""
    if gt == "1/1":
        return alt
    # 0/1: rastgele bir allel (deterministik)
    return ref if random.random() < 0.5 else alt


def extract_read(seq, s, length, variants):
    """[s, s+length) aralığındaki read'i, üzerindeki varyantları uygulayarak üretir."""
    seg = list(seq[s:s + length])
    for (vstart, vend, allele) in sorted(variants):
        if vend <= s or vstart >= s + length:
            continue
        vs = max(vstart, s)
        ve = min(vend, s + length)
        seg = seg[:vs - s] + list(allele) + seg[ve - s:]
    read = "".join(seg)[:length]
    if len(read) < length:
        read = read + "N" * (length - len(read))
    return read


def simulate_reads(chroms, variants_by_chrom, n_pairs_per_contig):
    """Paired-end okumalar üretir: (isim1, seq1, isim2, seq2) iterator'ı."""
    read_counter = 0
    for chrom in ("17", "13", "7"):
        seq = chroms[chrom]
        max_start = len(seq) - INSERT_SIZE - READ_LEN
        if max_start < 0:
            max_start = 0
        variants = variants_by_chrom.get(chrom, [])
        for _ in range(n_pairs_per_contig):
            read_counter += 1
            s = random.randint(0, max_start)
            # read üzerindeki varyantlar (0-tabanlı referans aralığı)
            def overlapping(seq, s, variants):
                out = []
                for (chrom_v, pos, ref, alt, gt) in variants:
                    vstart = pos - 1                      # 0-tabanlı indel başı (POS=önceki baz)
                    vend = vstart + len(ref)
                    if vend <= s or vstart >= s + INSERT_SIZE + READ_LEN:
                        continue
                    out.append((vstart, vend, allele_seq(ref, alt, gt)))
                return out
            v1 = overlapping(seq, s, variants)
            v2 = overlapping(seq, s + INSERT_SIZE, variants)
            r1 = extract_read(seq, s, READ_LEN, v1)
            r2 = extract_read(seq, s + INSERT_SIZE, READ_LEN, v2)
            qual = "I" * READ_LEN  # phred ~40, yüksek kalite
            yield (f"@read{read_counter}/1\n{r1}\n+\n{qual}\n",
                   f"@read{read_counter}/2\n{r2}\n+\n{qual}\n")


def main():
    chroms = read_fasta(REF)
    contigs = [(cid, len(seq)) for cid, seq in chroms.items()]

    # Varyantları kontige göre grupla
    variants_by_chrom = {cid: [] for cid in chroms}
    for (chrom, pos, ref, alt, gt) in VARIANTS:
        variants_by_chrom[chrom].append((chrom, pos, ref, alt, gt))

    # ---------- truth.vcf ----------
    truth_records = []
    n_snp = n_indel = 0
    for (chrom, pos, ref, alt, gt) in VARIANTS:
        t = snp_or_indel_type(ref, alt)
        if t == "SNP":
            n_snp += 1
        else:
            n_indel += 1
        truth_records.append((chrom, str(pos), ".", ref, alt, "100", "PASS", ".", "GT", gt))
    write_vcf(TRUTH_VCF, contigs, truth_records)
    print(f"truth.vcf yazildi: {len(truth_records)} kayit (SNP={n_snp}, INDEL={n_indel})")

    # ---------- clinvar.vcf ----------
    clinvar_records = []
    for (chrom, pos, ref, alt, clnsig, clndn, revstat) in CLINVAR:
        info = (f"CLNSIG={clnsig};CLNDN={clndn};CLNREVSTAT={revstat}")
        clinvar_records.append((chrom, str(pos), ".", ref, alt, "100", "PASS", info, "GT", "0/1"))
    write_vcf(CLINVAR_VCF, contigs, clinvar_records)
    print(f"clinvar.vcf yazildi: {len(clinvar_records)} kayit")

    # ---------- reads ----------
    n_pairs = int(round(sum(len(s) for s in chroms.values()) * COVERAGE /
                          (2 * READ_LEN)))
    n_pairs_per_contig = max(1, n_pairs // len(chroms))
    written = 0
    with gzip.open(READS1, "wt") as f1, gzip.open(READS2, "wt") as f2:
        for r1, r2 in simulate_reads(chroms, variants_by_chrom, n_pairs_per_contig):
            f1.write(r1)
            f2.write(r2)
            written += 1
    print(f"reads yazildi: {written} cift ({2 * written} okuma), hedef ~{COVERAGE}x")

    # ---------- dogrulama: truth REF'leri referansla eslesmeli ----------
    mismatches = []
    with open(TRUTH_VCF) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            chrom, pos, ref = parts[0], int(parts[1]), parts[3]
            refseq = chroms.get(chrom, "")
            got = refseq[pos - 1:pos - 1 + len(ref)]
            if got != ref:
                mismatches.append((chrom, pos, ref, got))
    print(f"dogrulama: uyusmayan REF kayit sayisi = {len(mismatches)}")
    for m in mismatches:
        print("  UYUMSUZ:", m)
    assert len(mismatches) == 0, "truth REF'leri referansla eslesmiyor!"

    # Contig adlari: "chr13" degil "13" olmali
    for cid, _ in contigs:
        assert not cid.startswith("chr"), f"contig 'chr' on ekine sahib: {cid}"
    print(f"contig adlari: {[c for c, _ in contigs]} (chr on eki yok)")


if __name__ == "__main__":
    main()
