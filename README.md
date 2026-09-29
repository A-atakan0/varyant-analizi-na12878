# NA12878 Egzom Verisiyle Varyant Analizi ve Klinik Yorumlama

## Amac
Bu proje, halka acik NA12878 (GIAB/HG001) egzom verisini kullanarak uctan
uca bir varyant analizi pipeline'i (hizalama, varyant cagirma, filtreleme,
klinik anotasyon) kurmayi ve BRCA1, BRCA2, EGFR gibi klinik onemi yuksek
genlerdeki varyantlari ClinVar veritabaniyla yorumlamayi amaclamaktadir.

## Veri Kaynagi
- NA12878 (GIAB/HG001), Garvan Enstitusu HiSeq Egzom verisi
- NIST7035 kutuphanesi, L001, cift uclu (paired-end) okuma
- Kaynak: NCBI/GIAB FTP (ftp-trace.ncbi.nih.gov)
- Referans genom: GRCh38 (Ensembl, primary assembly)

## Yontem
1. Ham FASTQ verisi (R1+R2, ~3.6 GB) NCBI/GIAB FTP'den indirildi
2. FastQC ile kalite kontrolu yapildi
3. BWA-MEM ile GRCh38 referans genomuna hizalama yapildi (BWA indeksi
   ayrica olusturuldu, insan genomu icin tek seferlik bir islem)
4. Hizalama ciktisi samtools ile siralanip (sort) indekslendi
5. GATK MarkDuplicates ile PCR kaynakli tekrar okumalar isaretlendi
6. GATK HaplotypeCaller ile varyant cagirma yapildi
7. bcftools ile QUAL>30 esigine gore kalite filtrelemesi yapildi
8. BRCA1 (chr17), BRCA2 (chr13) ve EGFR (chr7) gen bolgelerindeki
   varyantlar ayri ayri cikartildi
9. ClinVar veritabani (GRCh38) ile klinik anlam (CLNSIG), iliskili
   hastalik (CLNDN) ve degerlendirme durumu (CLNREVSTAT) anotasyonu
   eklendi

## Kullanilan Araclar
SRA/FTP indirme (wget), FastQC, BWA-MEM, samtools, GATK4
(MarkDuplicates, HaplotypeCaller), bcftools, ClinVar (NCBI)

## Sonuclar

### Hizalama Kalitesi
- Toplam okuma: 40.4 milyon (20.2 milyon cift)
- Eslesme orani: %99.85 (mapped)
- Dogru eslesmis cift orani: %99.08 (properly paired)
- Tekil (singleton) okuma orani: %0.12

Bu degerler, egzom verisi icin beklenen yuksek kalite araliginda olup
hizalamanin saglikli oldugunu gostermektedir.

### Varyant Cagirma
- Ham varyant sayisi (genom genelinde): 280.970
- QUAL>30 filtresinden sonra: 280.970 (GATK'in kendi ic guven esigi
  zaten yuksek oldugu icin filtre orani dusuk cikmistir)

### Gen Bazli Varyant Sayilari ve Klinik Anlam
| Gen   | Varyant Sayisi | ClinVar Sonucu |
|-------|----------------|----------------|
| BRCA1 | 25             | Tamami Benign  |
| BRCA2 | 24             | Tamami Benign  |
| EGFR  | 21             | Buyuk cogunlugu Benign, bir kismi ClinVar'da kayitli degil |

### Yorum
BRCA1 ve BRCA2'deki tum varyantlarin "Benign" (zararsiz) olarak
siniflandirilmasi, NA12878'in literaturde bilinen profiliyle tam
uyumludur; NA12878'in bilinen hicbir patojenik BRCA1/BRCA2 mutasyonu
tasimadigi onceden bilinmektedir. Bu ortusme, kurulan pipeline'in dogru
calistigina dair bagimsiz bir dogrulama saglamaktadir (tipki RNA-seq
projesinde orijinal yayinla ortusen sonuc gibi).

EGFR'de birkac varyant "EGFR-related_lung_cancer" hastalik etiketiyle
iliskilendirilmis olsa da klinik siniflandirmalari yine "Benign"dir;
bu, soz konusu pozisyonlarin akciger kanseriyle iliskili olarak
calisilmis ancak kendisi zararsiz olan yaygin popülasyon varyantlari
oldugunu gostermektedir.

## Sinirliliklar
- Egzom verisi tek bir kutuphaneden (NIST7035, tek lane) kullanilmistir;
  GIAB veri setinde birden fazla kutuphane/lane mevcuttur, bunlarin
  birlestirilmesi kapsama derinligini ve guvenilirligi artirabilir
- Varyant cagirma tek ornekli (single-sample) modda yapilmistir; joint
  genotyping (coklu ornek) yaklasimi kullanilmamistir
- ClinVar'da kayitli olmayan ("." olarak gorunen) varyantlarin klinik
  onemi bu analizde degerlendirilememistir
- Yapisal varyantlar (buyuk delesyon/duplikasyon) bu pipeline ile tespit
  edilmemistir, sadece SNP ve kucuk indeller cagirilmistir
- Bu bir portfoy/ogrenme projesidir, klinik tani veya karar alma icin
  kullanilamaz

## Proje Yapisi
varyant-analizi-na12878/
- data/      : Ham FASTQ dosyalari
- ref/       : Referans genom, BWA indeksi, ClinVar veritabani
- results/   : BAM dosyalari, VCF dosyalari (ham, filtreli, gen bazli, anotasyonlu)
- scripts/   : (bu projede komutlar dogrudan terminalden calistirilmistir)
- README.md

## Sonraki Adim
Yol haritasindaki bir sonraki proje olan "mikrobiyom analizi" veya
"ilac hedefi / docking" projelerine gecilecektir. EGFR kinaz domaini
icin onceki projede uretilen 3D yapi model, gelecekte docking
projesinde bu varyant analiziyle birlikte degerlendirilebilir.

## Yazar
Atakan Aslan - Molekuler Biyoloji ve Genetik, Sivas Cumhuriyet Universitesi
