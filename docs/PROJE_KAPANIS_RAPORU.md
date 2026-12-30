# AQUAGENAI — Proje Kapanış Raporu

**Proje:** Teleost Balık Genomlarının Yüksek Verimli Fonksiyonel Anotasyonu için Ölçeklenebilir Bir Derin Öğrenme Çerçevesi (AQUAGENAI)
**Sistem:** MareNostrum 5 (GPP ve ACC bölümleri)
**Dönem:** Nisan 2026 – Aralık 2026
**Rapor tarihi:** 24 Aralık 2026

---

## 1. Özet

Proje, 25 ışınlı yüzgeçli balık genomunun (24 teleost + dış grup olarak *Lepisosteus oculatus*) protein setlerini tek ve tutarlı bir fonksiyonel anotasyon çerçevesinde birleştirdi ve bu çerçeve üzerine protein dil modeli (ESM-2) tabanlı bir fonksiyon tahmin motoru kurdu. Çalışma iki bölümde yürüdü:

- **Part 1 — karşılaştırmalı anotasyon altyapısı.** Altı anotasyon aracı 1.138.516 protein üzerinde koşturuldu, protein ve gen düzeyinde birleşik meta tablolar üretildi, 25 tür için ortoloji (25.261 ortolog grup) çıkarıldı, dört katmanlı agregasyon tabloları ve keşifsel analizler tamamlandı, seçilen hipotez filogeni-duyarlı istatistiksel testlerle sınandı.
- **Part 2 — derin öğrenme tabanlı anotasyon.** 710.585 kanonik protein ESM-2 650M ile gömüldü; GO-slim ve Pfam tahmini yapan denetimli bir model (Phase 1) ve GO metin temsilleriyle kontrastif hizalama denemesi (Phase 2) eğitildi, kontrolleriyle birlikte değerlendirildi ve klasik araçların boş bıraktığı proteinlere uygulandı.

**Projenin üç hedefi karşılandı:** (i) ölçeklenebilir ve otomatik fonksiyonel anotasyon — tamamlandı, 25 tür için tek tablo halinde; (ii) derin öğrenme ile gen fonksiyonu ve protein domain tahmini — tamamlandı, GO test micro-AUPRC 0,775 ve Pfam 0,856; (iii) türler arası karşılaştırmalı anotasyon haritaları — tamamlandı (ortolog grup, Pfam ve fonksiyonel kategori düzeyinde agregasyon tabloları, karanlık proteom haritası).

**İki sonuç negatif çıktı ve raporda negatif olarak bırakılmıştır:** bağımsız iki tüm genom duplikasyonunda (WGD) paralel domain retansiyonu hipotezi, filogenetik yapıyı hesaba katan permütasyon testinde anlamlılık sınırının altına düştü; Phase 2'de GO metin temsillerinin semantik katkısı, rastgele ve karıştırılmış kontrollerden ayrışmadı. Her ikisi de tasarımı doğru kurulmuş kontrollerin ayıkladığı sonuçlardır.

---

## 2. Amaç ve kapsam

Teleostlar omurgalıların en kalabalık grubudur, ancak tür başına fonksiyonel anotasyon farklı yöntemlerle, farklı sürümlerle ve farklı kapsamlarla üretilmiştir; bu tutarsızlık türler arası karşılaştırmayı doğrudan engeller. Proje bu boşluğu iki adımda kapatmayı amaçladı: önce bütün türleri aynı araçlar ve aynı sürümlerle yeniden anote etmek, sonra bu homojen zemin üzerinde klasik homoloji yöntemlerinin ulaşamadığı proteinlere dizi tabanlı derin öğrenme ile fonksiyon önerisi getirmek.

Başlangıçta 20 tür ve 808.643 protein planlanmıştı; veri seti çalışma sırasında 24 teleost türüne ve 1.138.516 proteine, dış grupla birlikte 25 türe genişletildi.

---

## 3. Veri

| Katman | Büyüklük |
|---|---|
| Genom (NCBI RefSeq) | 25 tür: 24 teleost + *Lepisosteus oculatus* (Holostei, dış grup) |
| Protein (tüm izoformlar, 24 teleost) | 1.138.516 |
| Kanonik protein / gen (24 teleost) | 691.801 |
| Kanonik protein (dış grupla birlikte) | 710.585 |
| Tür başına protein | 27.616 (common dab) – 96.895 (goldfish) |
| İzoform/gen oranı | 1,22 – 1,99 |

Türler 9 soy hattı kladına dağılmıştır (Pelagiaria, Eupercaria, Carangaria, Carangaria-Pleuronectiformes, Ovalentaria, Otomorpha-Characiformes, Otomorpha-Cypriniformes, Protacanthopterygii, Holostei dış grup). İki bağımsız tüm genom duplikasyonu temsil edilmektedir: *Oncorhynchus mykiss* (salmonid Ss4R) ve *Myxocyprinus asiaticus* (bağımsız Catostomid WGD). Her tür için habitat, iklim kuşağı ve beslenme tipi meta verisi derlendi.

---

## 4. Part 1 — Karşılaştırmalı anotasyon altyapısı

### 4.1 Anotasyon (FAZ 0–1)

Altı araç protein düzeyinde, chunk'lara bölünmüş iş dizileri halinde koşturuldu: **eggNOG-mapper** (COG, GO, KEGG, EC), **InterProScan** (Pfam, TMHMM, PANTHER, SMART), **HMMER/Pfam** (çapraz kontrol), **DIAMOND/SwissProt** (en yakın karakterize homolog), **SignalP 6** (sinyal peptidi), **DeepLoc 2.1** (hücre altı lokalizasyon). Protein→gen eşlemesi NCBI `translated_cds` başlıklarından çıkarıldı; her gen için en uzun izoform kanonik olarak seçildi.

**Kapsama (1.138.516 protein):**

| Kaynak | Protein | Oran |
|---|---|---|
| InterPro | 1.104.893 | %97,0 |
| DIAMOND/SwissProt | 1.065.224 | %93,6 |
| eggNOG | 1.057.693 | %92,9 |
| Üç kaynak birden | 1.006.189 | %88,4 |
| Hiçbiri | 13.699 | %1,2 |

Tür bazında InterPro kapsaması %96,0–98,4, üç-kaynak uzlaşması %82,8–92,0, anotasyonsuz oranı %0,4–2,2 aralığındadır; yani proteom kalitesi türler arasında homojendir ve karşılaştırmayı bozacak bir kapsama eğilimi yoktur. GO ataması %60,7–69,4 (KEGG), Pfam %90,4–94,4 düzeyindedir.

### 4.2 Meta tablolar (FAZ 2–2.5)

Bütün araç çıktıları protein başına tek satıra indirildi (~1,14 M satır × ~50 sütun; kimlik, domain, fonksiyon, homoloji, lokalizasyon ve kalite sütunları). Gen düzeyi tablo, izoform birleşimi (GO/Pfam union) ve kanonik izoform stratejisiyle üretildi.

### 4.3 Ortoloji (FAZ 3)

OrthoFinder, 25 türün kanonik protein setiyle çalıştırıldı (Temmuz 2026):

| Ölçüt | Değer |
|---|---|
| Ortolog gruba atanan gen | 702.020 / 710.585 (%98,8) |
| Ortolog grup sayısı | 25.261 |
| Tüm türlerin bulunduğu grup | 13.000 |
| Tek kopya ortolog grup | 262 |
| Türe özgü grup | 1.282 (5.068 gen) |
| Medyan grup boyutu | 29 |

Hiyerarşik ortolog gruplar (N0 HOG) 25.888 satır olup 701.792 proteini kapsar; bu HOG yapısı hem Part 1'in aile düzeyi analizlerinde hem de Part 2'nin eğitim/test ayrımında kullanıldı.

### 4.4 Agregasyon katmanları (FAZ 4)

Dört tablo üretildi: tür düzeyi (24 satır × 132 özellik), ortolog grup düzeyi (25.888), Pfam düzeyi (7.066) ve GO-slim fonksiyonel kategori düzeyi (53). Fonksiyonel kategori tablosu tür başına sayımların yanında WGD genişleme skoru, proteom kayması ve klad dağılımı sütunlarını da taşır.

### 4.5 Keşifsel analiz (FAZ 5)

- **Veriyi filogeni domine ediyor.** Ortolog grup profil mesafesi ile tür ağacı patristik mesafesi arasında Mantel r = 0,964 (p < 10⁻⁴, 10.000 permütasyon). Ortolog grup profilinden yapılan kümeleme NCBI taksonomisini büyük ölçüde geri buluyor (ARI, average bağlantı k=11'de 0,71).
- **Filogenetik sinyal iki tepeli.** 119 sürekli özelliğin 37'sinde Pagel λ, 71'inde Blomberg K anlamlı; ikisinde birden 35. λ dağılımı bimodal (medyan 0,64): özellikler ya tamamen filogenetik ya da sinyalsiz. Hücresel farklılaşma (K = 2,04) ve gelişim (K = 1,98) Brownian beklentisinin üstünde — trait conservatism. **Sonuç: türler arası karşılaştırmalar naive korelasyonla yapılamaz, filogeni-duyarlı yöntem zorunludur.**
- **Pangenom.** 13.184 çekirdek / 5.731 yumuşak çekirdek / 3.887 kabuk / 1.217 bulut grup: %54,9 çekirdek, yalnız %5,1 türe özgü. Varyasyonun ağırlığı yeni gen ortaya çıkışında değil, kopya sayısındadır.
- **WGD imzası ölçülebilir.** İki WGD türünde 2-kopya retansiyonu ve klad-özel grup sayısı belirgin yüksek (chinese sucker 317/tür, Protacanthopterygii 314/tür; WGD'siz kladlar 26–99/tür). Bu sinyal gerçek ohnolog retansiyonu kadar duplikasyon şişmesi de içerebilir.
- **Yassı balık konverjansı zayıf.** Katı ölçütle yalnız 37 yassı-balık-özgü ortolog grup; baskın domainleri 14-3-3, tubulin, çinko parmak gibi korunmuş domainler. Protein varlık/yokluk düzeyinde yeterli veri yok.

### 4.6 Hipotez seçimi (FAZ 6)

Beş hipotez adayı kanıt gücü ve test edilebilirliğine göre sıralandı; ana hat olarak **H1 — iki bağımsız WGD'de paralel Pfam domain retansiyonu** ve kontrol hikâyesi olarak **H2 — proteom büyüklüğü ve fonksiyonel kategori kapsamasında filogenetik atalet** seçildi. Yassı balık konverjansı veri gücü yetersiz bulunarak elendi.

### 4.7 İstatistiksel test (FAZ 7)

H1 üç aşamada sınandı:

| Aşama (eşik 1,5×) | Rainbow trout'ta genişleyen | Chinese sucker'da genişleyen | Ortak |
|---|---|---|---|
| Ham | 4.417 | 4.244 | 3.192 |
| Kapsama filtresi | 2.356 | 2.090 | 1.748 |
| Duplikasyon şişmesi düzeltmesi | 548 | 388 | **132** |

Düzeltilmiş 132 ortak domain için 10.000 permütasyon:

| Null modeli | Eşik 1,5× | Eşik 2,0× |
|---|---|---|
| Rastgele (filogeni gözetmeyen) | gözlenen 132, null ort. 27,0, **p = 0,019** | gözlenen 16, null ort. 4,3, p = 0,051 |
| Filogeni-eşleşmeli | gözlenen 132, null ort. 36,9, **p = 0,051** | gözlenen 16, null ort. 6,9, p = 0,126 |

**Yorum:** Naif null altında anlamlı görünen paralel retansiyon, filogenetik yakınlık korunarak kurulan null altında anlamlılık sınırının altına düşüyor. İki WGD türüyle test gücü yapısal olarak düşüktür. Bu nedenle **H1 desteklenmemiş kabul edilmiştir**; FAZ 5'in kendi uyarısı (Mantel r = 0,964) testin kendisi tarafından doğrulanmıştır.

### 4.8 Karanlık proteom

Hiçbir araçtan bilgi taşımayan proteinler ayrı bir katman olarak tanımlandı: gevşek ölçütle 9.283 (%1,34), katı ölçütle 7.852 (%1,14) kanonik protein. Dört katman: kurtarılabilir (A) 2.666, karanlık klad (B2) 2.237, soy hattına kısıtlı (B) 682, atanmamış (C) 2.267. Karanlık proteinler kısa uçludur (medyan 285 aa; tüm proteom 446 aa). B2 katmanı 415 ortolog aile oluşturur; 386'sı tamamen karanlıktır, 31 aile ≥10 türde, 4 aile ≥20 türde bulunur — yani bunlar tek türlük anotasyon artığı değil, teleostlar boyunca korunmuş ama tanımsız ailelerdir.

### 4.9 Dönüm noktası

FAZ 6/7 sonunda karşılaştırmalı keşif hattı (konverjan WGD retansiyonu) filogeni kontrolünden geçemedi; buna karşılık karanlık proteom katmanı hem büyük hem de yapısal olarak düzenli çıktı. Proje bu noktada kaynağını, projenin asıl ilanlı hedefi olan **anotasyon motoruna** kaydırdı: hangi hipotezin doğru olduğunu aramak yerine, klasik araçların boş bıraktığı proteinlere fonksiyon önerecek bir model kurmak. Part 2 bu kararın ürünüdür.

---

## 5. Part 2 — ESM-2 tabanlı fonksiyonel anotasyon

### 5.1 Phase 1 (ana model)

710.585 kanonik protein, donmuş **ESM-2 650M** ile gömüldü (33. katman, ortalama havuzlama, 1280 boyut; uzun diziler pencereleme ile, kosinüs tutarlılık kontrolü ≥0,9999). Gömme üzerine iki başlı bir MLP eğitildi: GO-slim (117 terim) ve Pfam (1000 aile). Eğitim etiketleri üç klasik aracın uzlaşmasından (teacher) türetildi. Bölme **HOG-gruplu** yapıldı (eğitim 482.489 / doğrulama 59.161 / test 61.663), böylece aynı ortolog ailenin üyeleri eğitim ve test arasında bölünmedi. Çağrı eşikleri terim başına doğrulama kümesinde belirlendi (precision ≥0,80 ve ≥20 doğru pozitif şartıyla en küçük eşik).

**Test başarımı (GO):** micro-AUPRC 0,7746 · macro-AUPRC 0,4729 · precision 0,7664 · recall 0,7262 · kapsama 0,7441 · Fmax 0,7835.
**Test başarımı (Pfam):** micro-AUPRC 0,8563 · macro-AUPRC 0,8181.
Alan bazında: moleküler fonksiyon 0,9136, biyolojik süreç 0,6114, hücresel bileşen 0,4996 — beklenen zorluk sıralaması.

### 5.2 Phase 2 (kontrastif hizalama denemesi)

Protein temsili ile GO terimlerinin metin temsili (all-MiniLM-L6-v2, donmuş) ortak bir 256 boyutlu uzayda kosinüs benzerliğiyle hizalandı; kayıp BCE + çok-pozitifli kontrastif terimden oluştu. Üç kontrol birlikte eğitildi: yalnız BCE, **rastgele GO vektörleri** ve **etiketleri karıştırılmış** varyant. Üç tohumla tekrarlandı.

### 5.3 Birleşik karşılaştırma (test kümesi, GO)

| Model | micro-AUPRC | macro-AUPRC | Precision | Recall | Kapsama | Fmax |
|---|---|---|---|---|---|---|
| **Phase 1 MLP** (tek tohum) | **0,7746** | 0,4729 | 0,7664 | 0,7262 | 0,7441 | 0,7835 |
| Phase 2 semantik-CL (3 tohum) | 0,7644 ± 0,0022 | 0,4666 ± 0,0043 | 0,7602 ± 0,0015 | 0,7337 ± 0,0047 | **0,7640 ± 0,0040** | 0,7821 ± 0,0044 |
| Phase 2 yalnız-BCE (3 tohum) | 0,7669 ± 0,0004 | 0,4721 ± 0,0015 | **0,7756 ± 0,0033** | 0,7185 ± 0,0035 | 0,7276 ± 0,0051 | 0,7779 ± 0,0035 |
| Phase 2 rastgele-GO (kontrol) | 0,7653 ± 0,0024 | 0,4715 ± 0,0036 | 0,7630 ± 0,0040 | 0,7343 ± 0,0015 | 0,7575 ± 0,0057 | 0,7819 ± 0,0016 |
| Phase 2 karıştırılmış (kontrol) | 0,7658 | 0,4674 | 0,7575 | 0,7301 | 0,7596 | 0,7799 |

![Phase 1 ve Phase 2 karşılaştırması](F1_seed_comparison_P1_vs_P2.png)

**Üç sonuç:**
1. **Phase 1 ana model olarak kalıyor.** micro-AUPRC'de dokuz Phase 2 koşusunun hiçbiri Phase 1'i geçmedi. Phase 1 tek tohumla eğitildiği için fark küçüktür ve tohum belirsizliği ölçülmemiştir.
2. **Semantik hizalama kanıtlanamadı.** GO metni yerine rastgele vektör koyan kontrol ile etiketleri karıştıran kontrol, semantik modelle aynı bantta kaldı. Kontrastif terimin sağladığı kapsama kazancı, GO'nun metinsel anlamından değil kaybın kendisinden gelmektedir. Bu, kontrollerin doğru kurulması sayesinde tespit edilebilmiştir.
3. **Takas nettir.** Kontrastif model precision'dan vererek kapsama alıyor (kapsama 0,764 vs 0,744; precision 0,760 vs 0,766); yalnız-BCE varyantı ise en yüksek precision ve en düşük kapsamaya sahip.

### 5.4 Anotasyon kapsaması (dış grup hariç, 691.801 protein)

| Küme | n | Phase 1 | Phase 2 | Phase 1 ∪ Phase 2 |
|---|---|---|---|---|
| Tümü | 691.801 | %87,5 | %88,9 | %91,1 |
| Uzlaşma kümesi | 603.313 | %88,2 | %89,6 | %91,4 |
| Kısmi | 79.205 | %84,9 | %86,3 | %90,0 |
| Anotasyonsuz | 9.283 | %68,6 | %66,5 | %81,6 |
| Katı karanlık | 7.852 | %65,2 | %63,6 | %79,7 |

Klasik araçlarla birleştirildiğinde (InterPro ∪ eggNOG ∪ DIAMOND ∪ Phase 1) kapsama %99,6'ya çıkar. Modelin katma değeri toplam kapsamada değil, **klasik araçların boş bıraktığı proteinlerdedir**: anotasyonsuz kümenin üçte ikisine, katı karanlık kümenin yaklaşık %65'ine fonksiyon önerisi getirilmiştir.

### 5.5 Karanlık protein adayları

Phase 2, katı karanlık kümede 1.136 proteine Phase 1'in getirmediği çağrı üretti (buna karşılık 1.263 proteinde Phase 1'in çağrısını kaçırdı; net değişim −127). Bu 1.136 adayın terim bazında incelenmesi şunu gösterdi: çağrılan terimin Phase 1'de de etkin olma oranı %99,5 — yani "yeni" çağrıların büyük kısmı yeni bilgi değil, aynı terimin eşik altında kalmasının sonucudur. Bilgilendirici (bilgi içeriği yüksek, spesifik) terim oranı yalnız %17.

Dört ölçüt birlikte uygulandığında (bilgilendirici terim, skor ≥0,5, bağımsız model mutabakatı, aile desteği) **75 protein** güvenilir aday olarak ayrıldı (Tier A 15, Tier B 60; 32 bağımsız HOG-terim grubu, 23 tür). Tüm adaylar `unverified_prediction` etiketiyle, doğrulanmamış tahmin olarak raporlanmıştır.

### 5.6 Aile tutarlılığı ve doğrulama durumu

Aynı ortolog ailenin üyelerine verilen terimlerin tutarlılığı, çift-boş çiftleri dışlayan aynı temelde yeniden hesaplandı: Phase 1 Jaccard 0,338, Phase 2 0,317; permütasyon nullu 0,044 ve 0,055. Tutarlılık tesadüfün çok üzerindedir, ancak aile üyeleri aynı gömme uzayını ve aynı teacher etiketlerini paylaştığı için bu bir doğruluk kanıtı değil, iç tutarlılık ölçüsüdür.

![Aile tutarlılığı](F2_family_consistency_same_basis.png)

**Bağımsız deneysel doğrulama yapılamamıştır.** Projede dondurulmuş deneysel GOA tablosu kullanılmamıştır; DIAMOND/SwissProt isabetleri teacher etiketlerini ürettiği için bağımsız kanıt sayılmaz. Bu, projenin en açık sınırlılığıdır ve tüm karanlık protein tahminlerinin "aday" statüsünde kalmasının nedenidir.

---

## 6. Üretilen çıktılar

**Veri ürünleri**
- Protein düzeyi birleşik anotasyon tablosu (~1,14 M protein × ~50 sütun) ve gen düzeyi tablo
- 25 tür için ortoloji sonuçları (25.261 ortolog grup, N0 HOG hiyerarşisi, tür ağacı)
- Dört agregasyon tablosu: tür (132 özellik), ortolog grup, Pfam, GO-slim kategori
- Karanlık proteom kataloğu: protein listesi, katmanlar, 415 B2 ailesi ve temsilci dizileri
- Filogenetik sinyal tablosu (119 özellik × λ, K ve p değerleri)
- Nihai protein anotasyon tablosu: 710.585 satır; Phase 1 çağrıları ve güven katmanı ana sütunlarda, Phase 2 çağrıları ayrı sütunlarda, geçiş kategorisi ve aday katmanıyla birlikte
- 1.136 aday karanlık protein listesi ve 75 proteinlik güvenilir alt kümesi
- 119 adlandırılmış karanlık aile için inceleme tablosu (model çağrıları, bilgilendirici terim ayrımı, sınıf düzeyi literatür notları)

**İş akışı ve kod**
- Faz bazlı, yeniden çalıştırılabilir SLURM iş akışı (chunk üretimi, altı anotasyon aracı, birleştirme, kanonik seçim, agregasyon, EDA, istatistik)
- Part 2 için eğitim, değerlendirme, tahmin ve kontrol deneyi betikleri; model seçim kaydı ve kilitlenmiş model dosyaları

**Figürler:** Part 1 EDA ve kümeleme figürleri (5a–5g serisi, 31 figür) ve Part 2 değerlendirme figürleri.

---

## 7. Sınırlılıklar

1. **Deneysel doğrulama yok.** Tahminler yalnız klasik araç uzlaşmasına karşı değerlendirildi; bağımsız deneysel GO verisiyle karşılaştırma yapılmadı.
2. **Eşik kuralı düşük olasılıklı çağrılar üretiyor.** "Doğrulamada precision ≥0,80 sağlayan en küçük eşik" kuralı bazı terimlerde çok düşük olasılık kesimlerine karşılık geliyor; "çağrıldı" ile "yüksek olasılıkla doğru" aynı şey değildir ve doğrulama kümesindeki precision garantisi karanlık proteinlere aktarılmaz.
3. **Geniş terim baskısı.** En sık çağrılan GO terimleri (katalitik aktivite, hidrolaz aktivitesi vb.) bilgi içeriği düşük terimlerdir; spesifik fonksiyon ataması azınlıktadır.
4. **Phase 1 tek tohum.** Phase 1 ile Phase 2 arasındaki küçük farkın tohum belirsizliği ölçülmemiştir.
5. **Test retrospektif.** Phase 2 karşılaştırmasında kullanılan test kümesi Phase 1 geliştirilirken de görülmüştü.
6. **WGD örneklemi iki tür.** Konverjan retansiyon testinin gücü yapısal olarak düşüktür; negatif sonuç "etki yok" değil, "bu örneklemle gösterilemedi" anlamına gelir.
7. **Dış grup tekil.** Teleost-özgü 3R retansiyon testleri için tek dış grup (spotted gar) sınırlıdır.
8. **Ürün adları güvenilir referans değil.** NCBI ürün adlarının çoğu homoloji aktarımıyla konmuş "-like" adlardır; karanlık ailelerin bir kısmında adlar dizi gerçeğiyle uyumsuz görünmektedir, bu nedenle tahminler ad eşleşmesiyle puanlanmamıştır.

---

## 8. Sonuç

Proje, teleost genomları için dağınık ve tutarsız fonksiyonel anotasyonu tek bir homojen zemine taşıdı ve bu zemin üzerinde çalışan bir derin öğrenme anotasyon motoru üretti. Elde edilen ana ürün, 710.585 protein için klasik araç kanıtı, model tahmini ve güven katmanını yan yana taşıyan tek tablodur; bu tablo hem tür içi hem türler arası sorgulamaya açıktır ve yeni türler eklendiğinde aynı iş akışıyla genişletilebilir.

Projenin bilimsel değeri yalnız üretilen anotasyonda değil, **ayıklanan iddialarda** da bulunmaktadır: filogeni kontrolünde ayakta kalmayan konverjans sinyali ve kontrolleriyle ayrışmayan semantik hizalama etkisi, uygun null modelleri kurulmasaydı pozitif sonuç olarak raporlanabilecek bulgulardır. Karanlık proteom tarafında ise 415 korunmuş ama tanımsız aile ve bunların içinden ayıklanan 75 güvenilir aday, deneysel veya yapısal doğrulama için somut bir öncelik listesi oluşturmaktadır.

**Önerilen devam adımları:** (i) güvenilir adayların yapı tabanlı doğrulaması (uzak homoloji taraması ve yapı karşılaştırması); (ii) dondurulmuş deneysel GO veri kümesiyle bağımsız değerlendirme; (iii) Phase 1'in çok tohumlu yeniden eğitimi ve eşik kuralına olasılık tabanı eklenmesi; (iv) anotasyon tablosunun ve karanlık proteom kataloğunun açık erişime sunulması.

---

## Ek — Tür listesi

Atlantic bluefin tuna, southern bluefin tuna, yellowfin tuna, banded archerfish, barramundi perch, blue tilapia, Boeseman's rainbowfish, brown-marbled grouper, giant grouper, yellowfin seabream, copperband butterflyfish, cuckoo wrasse, common dab, European flounder, Pacific halibut, Mexican tetra, red-bellied piranha, chinese sucker, goldfish, crucian carp, *Barbus barbus*, northern pike, rainbow trout, Atlantic salmon, spotted gar (dış grup).
