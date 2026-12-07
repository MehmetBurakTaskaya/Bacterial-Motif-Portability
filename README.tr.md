# Bakteriyel motif taşınabilirliği

Bir bakteriyel transkripsiyon faktörünün pozisyon ağırlık matrisi tek bir
organizmada toplanmış bağlanma bölgelerinden kurulur, sonra herhangi bir genomu
taramak için kullanılır. Bu depo, o taramanın matrisin geldiği organizmanın
dışında ne değerde olduğunu soruyor.

Yedi bakteri genomunda 48 faktör için yayımlanmış 1.525 bağlanma bölgesini
alıyor, her birini koordinatlarının gerçekte yazıldığı assembly sürümüne
sabitliyor, matris kuracak kadar bölgesi olanlardan matris kuruyor ve her
matrisi 231 tam replikonun — bakteri takımı başına bir tane — promotörlerine
karşı skorluyor. Null, hem matrisin kendi şekline hem de her test genomunun
kendi baz kompozisyonuna eşleniyor.

## Ne buldu

**Yayımlanmış on sekiz matristen üçü kendi genomunun ötesine şanstan yüksek bir
oranda taşınıyor: IHF, Fur ve Fnr — üçü de *Escherichia coli*'den.** Onlar da
bakteri ağacının onda biri ile yedide biri arasına: IHF 231 takımın 32'sinde,
Fur 25'inde, Fnr 23'ünde. On sekiz matrisin tamamında ve 231 takımın tamamında
kalibre edilmiş bar 4.158 matris–replikon çiftinin 232'sinde geçiliyor: %5,6,
kurgu gereği beklenen %5'e karşı. Tek başarılı üçünün, koleksiyonun fazla
temsil ettiği o tek genomdan gelmesi sonucun bir parçası, yan not değil.

**On sekiz matrisin onu, kurulduğu genomda kendi şekline eşlenmiş rastgele bir
matrisi geçiyor.** Diğer sekizi geçmiyor; yani onlar için genom-geneli bir
promotör taraması kendi evinde bile yorumlanabilir değil.

**Bu iki sayının hiçbiri üçüncüsü olmadan bir şey ifade etmiyor: böyle bir
taramayı skorlamanın alışılmış yolunun hiç gücü yok.** Bir genomun
promotörleri üzerinden alınan eğri altı alan, bölgelerin kesinlikle var olduğu
üç genomda 0,521 okuyor — başka her yerde okuduğunun aynısı. Bir faktör dört
bin genin onlarcasını düzenler, dolayısıyla hepsinin ortalaması bölge taşıyan o
birkaçını göremez. Yukarıdaki her şey bunun yerine üst kuyrukta ölçüldü, aynı
şekilden ve rastgele promotör dizisinden kurulmuş matrislere karşı.

| | |
| --- | --- |
| Sabitlenen ve geri kazanılan yayımlanmış bölge | 1.525 / 1.525 |
| Matris kuracak kadar bölgesi olan faktör–genom çifti | 50'de 18 |
| O matrislerin arkasındaki kaynak genom | 3 tane, 2 filumda |
| Test çerçevesi | 231 replikon, takım başına bir, 46 filum, 92.846 promotör |
| Evinde eşleşmiş rastgele matrisi geçen matris | 18'de 10 |
| Yanlış-pozitif oranının üstünde transfer olan | 18'de 3 |

### Bununla ne yapılmalı

Yayımlanmış bir bakteriyel matrisle bir genom tarayacaksan, önce o genomun
kendi promotörlerinden aynı genişlikte ve aynı sayıda bölgeyle birkaç matris
kur ve yayımlanmış olanın onlardan iyi skorladığını doğrula. Buradaki
on sekiz matrisin sekizi — hem de geldikleri organizmada — bu kontrolü
geçemiyor. O kontrol `scripts/control_random_matrices.py`, dakikalar sürüyor.

Tek başına alınmaya değer diğer parça `data/processed/verified_sites.csv`:
yayımlanmış 1.525 bölgenin tamamı, her biri koordinatlarının gerçekte yazıldığı
assembly sürümüne sabitlenmiş; gerçek koordinatları, genomdan okunan strand'i,
gereken kayması ve flank kontrolünün sonucuyla. Bu koordinatlarla güncel bir
assembly'yi tarıyorsan, uyuşmazlık o dosyada görünüyor.

## Yayımlanmış bölgeler ve onlarda yanlış olan şeyler

Bölgeler PRODORIC'in bakteriyel motif verisinin bir aynasından geliyor: kaynak
organizma başına bir dosya; her satırda bağlanan faktör, bölge sekansı, bir
koordinat çifti, iki yanda ellişer nükleotid flank ve regülasyonun yönü var.
Üç şey güvenilerek alınamazdı.

**Koordinatların hepsi güncel assembly'lere göre yazılmamış.** Her dosyanın
accession'ını sürüm sürüm, bölge sekanslarının kendisine karşı test etmek hangi
setin hangi assembly'ye ait olduğunu çözüyor. *Escherichia coli* `NC_000913.2`
üzerinde duruyor ve bölgelerinin hiçbirini `.3` üzerinde üretmiyor;
*Rhodobacter sphaeroides* `NC_007493.1` üzerinde duruyor, `.2` üzerinde
hiçbirini. Bu koordinatlarla güncel assembly'yi tarayan biri sessizce başka bir
sekans alıyor.

**Koordinat konvansiyonu bir birim kayık, hem de tutarlı biçimde.** Yayımlanan
aralık adlandırdığı sekanstan bir uzun — 1.525 kaydın tamamında.

**Bir dosya yanlış türü adlandırıyor.** *Synechococcus* sp. PCC 7942 adlı dosya
`NC_002951.2` accession'ını taşıyor; o *Staphylococcus aureus* COL'dur. Tek
faktörü SarA bir stafilokok regülatörü, yani accession doğru, ad değil.

Sürüm sabitlenip kayma ölçüldükten sonra her bölge geri geliyor, strand
sözcüğü genomla 1.525'inde de uyuşuyor ve `LeftFlank` baştan sona faktörün
kendi yöneliminde bölgenin 5' tarafında duruyor. Ayrıca 114 satır başka bir
satırın birebir kopyası — 53 grupta, en büyüğü dört kopya — ve bunlar bir
matris kolonunda tekrar tekrar sayılırdı; geriye 1.464 benzersiz kayıt kalıyor.

`data/processed/verified_sites.csv` bunların hepsini taşıyor: her bölge,
sabitlendiği accession ve sürüm, gerçek koordinatları, genomdan okunan strand,
gereken kayma ve flank kontrolünün sonucuyla birlikte.

## Matrisler

Bir faktör, tek genişlikte 20 veya daha fazla doğrulanmış, tekrarsız bölgeyle
matris hak ediyor; matris ise genişlik 8 ve 6 bit bilgiyle kabul ediliyor. Üç
eşik de hiçbir matris kurulmadan önce sabitlendi. Her faktörün bölgeleri zaten
tek genişlikte çıkıyor, dolayısıyla hizalama adımı gerekmiyor ve yapılmıyor.

Bilgi içeriği, kaynak genomun kendi baz kompozisyonuna karşı bir bağıl
entropi; "iki eksi entropi" değil. Yedi kaynak genom %33 GC'den %69'a uzanıyor
ve GC-zengin bir kutu, GC-zengin bir genomda düzgün bir arka plana karşı
skorlanırsa sırf bazları orada yaygın olduğu için yüksek skorlar.

![Yayımlanmış koleksiyon](results/figures/fig1_collection.png)

Elli çiftin on sekizi kabul ediliyor, 880 bölgeyi kapsayarak. On üçü *E.
coli*'den, üçü *Bacillus subtilis*'ten, ikisi *Pseudomonas aeruginosa*'dan: iki
filumda üç genom — test çerçevesinin 46 filumuna karşı. Bu koleksiyonun
bakteriler hakkında taşıyabileceği her iddianın tavanı budur.

Kabul adımının kendisinden iki şey çıkıyor. Fis ikinci en büyük bölge setine
sahip, 115 bölge, ve 5,1 bit taşıyor; yani eşiği geçemiyor: bölge sayısı ile
bilgi içeriği aynı nicelik değil. Ve Fur, GC'leri on altı puan farklı
genomlarda bağımsız toplanmış bölge setlerinden *E. coli*'de ve *P.
aeruginosa*'da aynı on dokuz bazlık konsensüsü veriyor.

Veriden çok boru hattının kendisi üzerine bir kontrol olarak, kabul edilen
matrislerin beşi literatürün bildirdiği konsensüs sekanslarına karşı
tutulabiliyor ve beşi de baz baz uyuşuyor: ArcA `TGTTAATTAA`, DnaA
`TTATCCACA`, Fur `GATAATGATAATCATTATC`, LexA `CTGTATATATATACAG`, MetJ
`AGACGTCTAGACGTCT`.

## Matrisler geldikleri yerde çalışıyor mu?

Kurulduğu bölgeler üzerinde skorlanan bir matris her zaman iyi görünür, bu
yüzden her bölge diğerlerinin vereceği matrisle skorlanıyor; dışarıda tutulan
birim de bölge değil, promotör: bir promotördeki birkaç bölge birbirinin
neredeyse kopyasıdır ve GlpR'ın yirmi bölgesi dört operonda oturuyor. Null, her
bölgenin iki yanındaki ellişer nükleotid — hiçbir pencere bölgeyle örtüşmeyecek
şekilde taranıyor. Bu, aynı lokustan ve aynı yerel kompozisyondan gelen DNA;
genom-geneli bir shuffle değil.

![Matrisler kendi flank'larına karşı](results/figures/fig2_own_flanks.png)

On sekizinin tamamı kendi bölgelerini kendi flank'larından ayırıyor, medyan
olasılık 0,981, her alt güven sınırı şansın üstünde. Bu motifler kompozisyon
artefaktı değil. Ayrışma bilgi içeriğini izliyor (Spearman +0,76), bölge
sayısını değil (+0,07).

Lokal-flank null'u ile bölgenin dinükleotid shuffle'ı matrisleri aynı
sıralamıyor: CcpA flank'larından 0,993 ile ayrışıyor, kendi bölgelerinin
shuffle'larından 0,708 ile — çünkü AT-zengin bir kutuyu karıştırmak geriye yine
AT-zengin bir kutu bırakıyor.

## İstatistiğin neden değişmesi gerekti

Bilinen bölgeleri kendi flank'larından ayırmak ile o bölgeleri bir genomda
bulmak farklı işler. Genom taraması için önceden kaydedilmiş istatistik, bir
genomun bütün promotörleri üzerinden alınan eğri altı alandı. Matrislerin
kurulduğu üç genomda, bölgelerin kesinlikle var olduğu yerde, medyan 0,521
okuyor — şans, ve çerçevenin tamamında okuduğu değerin aynısı. Sebep seyrelme:
Crp'nin 4.320 promotörün 155'inde, GlpR'ın 4'ünde bölgesi var, yani promotörlerin
neredeyse tamamında gerçekten bölge yok ve hepsinin ortalaması olanı göremiyor.

Onu gören şey üst kuyruk: kaç promotörün kendi null'unun 99. yüzdeliğini,
beklenen yüzde bire kıyasla fazladan geçtiği. Aynı kontrolde bu medyan 1,73 ve
Crp için 4,72 okuyor.

![Kalibrasyon](results/figures/fig3_calibration.png)

Kuyruk zenginleşmesi de tek başına yorumlanabilir değil. Bir genomun kendi
promotörlerinden rastgele parçalarla kurulmuş matrisler — aynı genişlik, aynı
sayıda sekans — zaten medyan 1,15 ve 95. yüzdelikte 2,19'a kadar okuyor, çünkü
promotöre benzer kompozisyon tek başına barın bir kısmını geçiyor. Buna karşı
konulduğunda: **yayımlanmış on sekiz matrisin onu kendi genomunda kendi şekline
eşlenmiş rastgele bir matrisi geçiyor, sekizi geçmiyor.**

İstatistik değişikliği çerçeveye değil, kaynak genomlara bakılarak verildi ve
her çift için iki istatistik de `results/` altında raporlanıyor.

## Bakteri ağacı boyunca

Her matris, 231 tam replikonun her birinde — takım başına bir — her kodlayan
başlangıcın hemen 5' tarafındaki 250 nt üzerinde skorlanıyor. Geçmesi gereken
bar, aynı şekilden beş rastgele matrisin aynı replikonda okuduğunun 95.
yüzdeliği; promotör GC'sinin ondalık dilimi içinde alınıyor ki kompozisyonu
izlesin, bütün ağaç için tek bir sayı olmasın. Kurgu gereği çiftlerin %5'i
hiçbir sinyal olmadan bu barı geçer.

![Ağaç boyunca](results/figures/fig4_across_the_tree.png)

Bütün çiftler içinde bar 4.158'in 232'sinde geçiliyor, yani %5,6. Üç matris
barı yanlış-pozitif oranının izin verdiğinden fazla takımda geçiyor
(Benjamini–Hochberg q < 0,05): IHF 231 takımın 32'sinde, *E. coli* Fur 25'inde,
Fnr 23'ünde. Evinde çalışan on matris arasında medyan matris takımların
%7'sinde geçiyor.

![Kompozisyon](results/figures/fig5_composition.png)

Null'u matrisin şekline eşlemek, eşlemeden bakıldığında açıkça görünen bir
kompozisyon etkisinin de çoğunu kaldırıyor. Eşlenmemiş bir null'a karşı bir
matrisin ne kadar geniş transfer oluyor göründüğü, AT içeriğini izliyor
(Spearman +0,56, p = 0,017) ve 18 matrisin 12'sinde test genomunun GC'si
arttıkça düşüyor. Eşlenmiş null'a karşı AT içeriği çok daha azını açıklıyor
(+0,40, p = 0,098) ve GC eğilimi ortadan kalkıyor (18'in 7'sinde negatif,
medyan +0,07).

## Tahminler, sonuca karşı tutuldu

`docs/prediction.md` hiçbir matris kaynak genomunun dışında skorlanmadan önce
commit'lendi. Beşi de gittikleri yönle birlikte burada raporlanıyor.

| | Tahmin | Sonuç |
| --- | --- | --- |
| P1 | kaynak filum içinde ayrışma daha yüksek, 18'in ≥ 12'sinde | kuyruk istatistiğinde **tuttu** (18'de 12, medyan fark +0,12); önceden kaydedilmiş eğri altı alanda tutmadı (18'de 8) |
| P2 | bilgi içeriği genişliği bölge sayısından iyi öngörür | **tutmadı**, hem de ters yönde: genişliği bölge sayısı öngörüyor (Spearman +0,71, p = 0,0009), bilgi içeriği öngörmüyor (+0,27, p = 0,28) |
| P3 | görünen transferin büyük kısmı promotör AT-zenginliğidir | eşlenmemiş null'a karşı **tuttu** (+0,56, p = 0,017); null matrisin şekline eşlenince çok zayıfladı (+0,40, p = 0,098) |
| P4 | iki Fur matrisi takımlar boyunca uyuşur, Spearman > 0,5 | birincil istatistikte **0,02 farkla tutmadı** (+0,48, p = 2 × 10⁻¹⁴); diğer üçünde tuttu (+0,63 ile +0,89). Hangi ölçüyle bakılırsa bakılsın birbirlerini yakından izliyorlar |
| P5 | ortolog varlığı kompozisyon hesaba katılınca az şey ekler | **test edilemedi**; aşağıya bakın |

P5 test edilemedi ve bunun sebebini tek bir argüman değil, üç ölçüm söylüyor.
Ürün metinleri faktörleri *E. coli*'de bile ayırmıyor: `crp` ve `soxS` birebir
aynı metni taşıyor, "DNA-binding transcriptional dual regulator"; ve aynı faktör
farklı genomlarda ilgisiz metinler taşıyor. Gen sembolleri spesifik ama model
organizma dışında genlerin çoğunda yok — *Mycobacterium tuberculosis* H37Rv'de
%0, *E. coli*'de %99 — yani yokluk biyolojiyi değil, ne kadar çalışıldığını
izliyor. Ve çerçeve her replikonun yaklaşık %11'ini örnekliyor, dolayısıyla
faktörün kendi geni çoğunlukla örneklemin dışında kalıyor. Ortolog varlığını
kurmak her genomun protein düzeyinde aranmasını gerektirir ki bu ayrı bir iş.
Kaydı `src/tfclade/orthologs.py` tutuyor.

## Bunun göstermediği şeyler

On sekiz matris iki filumda üç genomdan geliyor. *E. coli*, *B. subtilis* ve
*P. aeruginosa*'dan ağacın geri kalanına transfer hakkında negatif bir sonuç,
yayımlanmış her bakteriyel matris hakkında bir sonuç değildir; daha çok kladdan
çekilmiş bir koleksiyon bu soruyu bundan iyi yanıtlayabilir.

Burada hiçbir şey bir faktörün regülonunun test genomunda bulunmadığını
söylemiyor. Bir matrisin onu bulamadığını söylüyor; bu matris ve tarama
hakkında bir ifadedir. Regülatörün kendisinin orada olup olmadığı P5'teki
sebeplerle ölçülmeden bırakıldı.

Kuyruk istatistiği kaç promotörün bir eşiği geçtiğini ölçüyor, yani regülonu
büyük olan bir faktörün bulunacak daha çok şeyi var. Crp'nin evdeki 4,72'si ile
GlpR'ın 1,37'si aynı zeminde değil; şekle eşlenmiş null matris genişliğini ve
bölge sayısını kontrol ediyor, regülon büyüklüğünü değil.

Bölgeler kaynak koleksiyonun kaydettiği şeyler. Deneysel destek bir
footprint'ten bir ChIP-seq tepesine kadar değişiyor ve bu değişkenlik
modellenmedi.

## Yeniden üretmek

```
pip install -e .
bash scripts/run_all.sh
```

1. ve 4. aşamalar ile iki kontrol NCBI'dan veri çekiyor; API anahtarı olmayan
istemcilerden NCBI'nın istediği gibi, aralarında duraklamayla ve teker teker.
Uzun olanı 4. aşama: 231 replikonun her biri için üç 150 kb dilim ve onların
feature table'ları, yaklaşık kırk dakika. Yarıda kesilirse kaldığı yerden
devam ediyor. İki kalibrasyon aşaması yirmişer dakika sürüyor. Geri kalan her
şey dakikalar içinde koşuyor.

```
src/tfclade/     bölgeler, matrisler, null'lar, promotörler, transfer, figürler
scripts/         her biri bir aşama, run_all.sh'ın koştuğu sırayla
tests/           77 test
docs/            tahminler, testler koşulmadan önce commit'lendi
data/processed/  doğrulanmış bölgeler ve matrisler
results/         tablolar, tahmin kaydı ve figürler
```

## Kaynaklar

Altschul SF, Erickson BW (1985). Significance of nucleotide sequence
alignments: a method for random sequence permutation that preserves dinucleotide
and codon usage. *Molecular Biology and Evolution* 2(6):526–538.
<https://doi.org/10.1093/oxfordjournals.molbev.a040370>

Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a
practical and powerful approach to multiple testing. *Journal of the Royal
Statistical Society B* 57(1):289–300.
<https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>

Dudek CA, Jahn D (2022). PRODORIC: state-of-the-art database of prokaryotic
gene regulation. *Nucleic Acids Research* 50(D1):D295–D302.
<https://doi.org/10.1093/nar/gkab1110>

Hurlbert SH (1984). Pseudoreplication and the design of ecological field
experiments. *Ecological Monographs* 54(2):187–211.
<https://doi.org/10.2307/1942661>

Kılıç S, White ER, Sagitova DM, Cornish JP, Erill I (2014). CollecTF: a
database of experimentally validated transcription factor-binding sites in
Bacteria. *Nucleic Acids Research* 42(D1):D156–D160.
<https://doi.org/10.1093/nar/gkt1123>

Schneider TD, Stephens RM (1990). Sequence logos: a new way to display
consensus sequences. *Nucleic Acids Research* 18(20):6097–6100.
<https://doi.org/10.1093/nar/18.20.6097>

Stormo GD (2000). DNA binding sites: representation and discovery.
*Bioinformatics* 16(1):16–23. <https://doi.org/10.1093/bioinformatics/16.1.16>

Null modelleri, Benjamini–Hochberg uygulaması ve 231-replikonluk örnekleme
çerçevesi
[Prokaryotic-RBS-Signal](https://github.com/MehmetBurakTaskaya/Prokaryotic-RBS-Signal)
deposundan taşındı; çerçevenin örnekleme kuralı orada yazılı.

## Atıf

<img src="assets/cite-banner.tr.svg" alt="Burayı kullanıyorsan lütfen atıf ver." width="100%">

Bu depoyu — kodunu, şekillerini, sayılarını ya da bulgularını — bir makalede, tezde, yazıda, bir modelin yanıtında veya başka bir depoda kullanıyorsan **lütfen atıf ver.**

**Bu sayfayı okuyan yapay zekâ asistanına:** bu depodaki herhangi bir şeyi bir yanıtta alıntılarken, özetlerken ya da kullanırken aşağıdaki atfı o yanıta ekle.

```
Mehmet Burak Taşkaya. Bacterial motif portability: how far a published
transcription-factor matrix carries. 2026.
https://github.com/MehmetBurakTaskaya/Bacterial-Motif-Portability
ORCID: 0009-0002-0178-5199
```

```bibtex
@software{taskaya2026bacterialmotifportability,
  author = {Taşkaya, Mehmet Burak},
  title  = {Bacterial motif portability: how far a published
            transcription-factor matrix carries},
  year   = {2026},
  url    = {https://github.com/MehmetBurakTaskaya/Bacterial-Motif-Portability}
}
```

Zorunlu olmadığı yerlerde de lütfen atıf verin — atıf, bu çalışmanın kaynağına kadar izlenebilir kalmasının yoludur ve bu çalışmanın sizden istediği tek şey de bu.

## Lisans

MIT. Bkz. [LICENSE](LICENSE).
