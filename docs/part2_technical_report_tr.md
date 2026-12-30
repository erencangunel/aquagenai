# FINAL_REPORT — Teleost protein fonksiyon anotasyonu (Phase 1 + Phase 2)

Bu rapor mevcut dosyalardan (Phase 1/2 results, görev dokümanları) ve bu oturumda yeniden hesaplanan sayılardan üretildi. Yeni model eğitilmedi, mevcut dosyaların üzerine yazılmadı; tüm yeni çıktılar `esm_annot_final/` altında ayrı dosyalardır. Her sayının kaynağı belirtilen tablo/dosyadır.

## 1. Kısa bilimsel sonuç

1. **Phase 1 (ESM-2 650M mean-pool + MLP) ana model olarak kalıyor.** Test micro-AUPRC'de Phase 1 (0.7746) 9 Phase 2 koşusunun hiçbirinden (en yüksek 0.7681) düşük değil. Ancak Phase 1 **tek seed**; bu yüzden fark küçük ve seed varyansı hesaba katılmamış bir karşılaştırmadır. Bootstrap (n=178) micro farkı için CL−P1 = −0.0076 (CI −0.0137, −0.0012).
2. **Phase 2 Phase 1'in yerini almıyor.** Contrastive öğrenme (CL) precision'dan feragat edip kapsama kazandırıyor: coverage 0.7640±0.0040 (P1 0.7441), precision 0.7602±0.0015 (P1 0.7664).
3. **Semantik hizalama etkisi gösterilemedi.** Semantik GO metni yerine rastgele GO vektörleri (random_CL) ve etiketleri karıştırılmış kontrol (shuffled_CL) aynı bantta: micro 0.7653±0.0024 / 0.7658 vs semantik CL 0.7644±0.0022. Phase 2'nin kazancı (kapsama) CL kaybından geliyor, GO metin embedding'inden değil.
4. **Karanlık (dark) proteinlerde net kazanç yok.** Strict dark 7.852 proteinde P1 5.123 (%65.2), P2 4.996 (%63.6) çağrı yapıyor; P2'nin yeni çağırdığı 1.136 protein P1'in çağırdığı ama P2'nin kaçırdığı 1.263 proteini dengelemiyor (net −127). Hibrit (P1 ∪ P2) %79.7'ye çıkıyor, ama bu birleşimdeki çağrıların güvenilirliği ayrıca kanıtlanmadı.
5. **Bağımsız deneysel doğrulama yok** (bkz. §7); tüm dark tahminler `unverified_prediction`.

## 2. Yöntem özeti

- **Phase 1:** donmuş ESM-2 650M (katman 33, mean-pool, 1280-d) → MLP 1280→512→256; iki baş: GO-slim (117 terim) ve Pfam (1000). Eğitim etiketleri: teacher konsensüsü (eggNOG/DIAMOND/InterPro). HOG-gruplu 80/10/10 bölme (train 482.489 / val 59.161 / test 61.663; konsensüs 603.313). Terim bazlı eşik: val'de precision ≥0.80 ve ≥20 TP sağlayan en küçük eşik.
- **Phase 2:** protein izdüşümü ile donmuş all-MiniLM-L6-v2 GO metin embedding'i arasında kosinüs benzerliği; BCE + çoklu-pozitif contrastive kayıp (τ=0.1, λ=0.1, val'de seçildi). Kontroller: semantic_BCE, random_CL, shuffled_CL (yalnız seed 42). Kilitli model: P2_semantic_CL seed 42. Pfam başı Phase 1'den aynen taşınır; "P2 any" = P2 GO ∪ P1 Pfam.
- **Setler:** consensus / partial / none (9.283) / unannotated (spotted_gar 18.784, tahmin-only). Strict dark 7.852 (A_rescuable 2.666, B2_dark_clade 2.237, B_lineage_restricted 682, C_unassigned 2.267).

## 3. Seed 43/44 durumu ve 3-seed ortalama ± SD (görev 1)

Seed 43 ve 44 eğitimleri **tamamlanmıştı** (6 koşunun hepsinde `COMPLETE` ve `best.pt`; SLURM işi 50353585 COMPLETED). Yeniden eğitim yapılmadı. `metrics_test.tsv` içindeki seed 43/44 satırları "missing_checkpoint" olarak **bayat** (değerlendirme seed'lerden önce koşmuş); gerçek değerler `metrics_seed_sensitivity.tsv`'de. SD n=3 ile (ddof=1) hesaplandı (`T1_seed_mean_sd_test_GO.tsv`, `T1b_per_seed_test_GO.tsv`).

## 4. Phase 1 vs Phase 2 — tek tablo (test seti, GO; görev 2)

| Model | micro-AUPRC | macro-AUPRC | Precision | Recall | Coverage | Fmax |
|---|---|---|---|---|---|---|
| P1_MLP (ana, tek seed) | 0.7746 | 0.4729 | 0.7664 | 0.7262 | 0.7441 | 0.7835 |
| P2_semantic_CL (3 seed) | 0.7644±0.0022 | 0.4666±0.0043 | 0.7602±0.0015 | 0.7337±0.0047 | 0.7640±0.0040 | 0.7821±0.0044 |
| P2_semantic_BCE (3 seed) | 0.7669±0.0004 | 0.4721±0.0015 | 0.7756±0.0033 | 0.7185±0.0035 | 0.7276±0.0051 | 0.7779±0.0035 |
| P2_random_CL (3 seed) | 0.7653±0.0024 | 0.4715±0.0036 | 0.7630±0.0040 | 0.7343±0.0015 | 0.7575±0.0057 | 0.7819±0.0016 |
| P2_shuffled_CL (kontrol, seed 42) | 0.7658 | 0.4674 | 0.7575 | 0.7301 | 0.7596 | 0.7799 |

Precision/recall/coverage, terim bazlı val eşikleriyle hesaplanan çağrılardır. Namespace micro-AUPRC (P1 vs P2_CL, seed 42): MF 0.9136 vs 0.9066; BP 0.6114 vs 0.6055; CC 0.4996 vs 0.4869. Partial set (GO): micro 0.8694 vs 0.8465; görülmemiş HOG'larda 0.7717 vs 0.7243 (n=12.837). Bootstrap farkları (CL−P1, n=178 yeniden örnekleme; istenen 1000 idi, log'da uyarı var): macro −0.0052 (−0.0203, 0.0029), precision −0.0048 (−0.0205, 0.0127), recall +0.0074 (−0.0006, 0.0176), coverage +0.0196 (0.0015, 0.0353).

![P1 vs P2 3-seed karşılaştırması](F1_seed_comparison_P1_vs_P2.png)

**Kapsama (gar hariç, n=691.801; `T3_coverage_by_set_P1_P2.tsv`):**

| Set | n | P1 çağrı | P2 çağrı (P2 GO ∪ P1 Pfam) | Hibrit |
|---|---|---|---|---|
| tümü | 691.801 | 605.551 (%87.5) | 615.156 (%88.9) | 630.363 (%91.1) |
| consensus | 603.313 | %88.2 | %89.6 | %91.4 |
| partial | 79.205 | %84.9 | %86.3 | %90.0 |
| none | 9.283 | 6.365 (%68.6) | 6.174 (%66.5) | 7.577 (%81.6) |
| strict dark | 7.852 | 5.123 (%65.2) | 4.996 (%63.6) | 6.259 (%79.7) |

Referans: InterPro tek başına 669.386 (%96.8) protein kapsıyor; üç klasik araç birlikte 603.313 (%87.2); klasik ∪ P1 688.883 (%99.6). Yani P1'in kapsama değeri klasik anotasyonu aşmıyor; katkısı klasik araçların boş bıraktığı proteinlerde.

## 5. Önemli dürüstlük notları (sonuçları süslememek için)

- **Düşük olasılıklı "çağrılar".** "Val precision ≥0.80 sağlayan en küçük eşik" kuralı çok düşük olasılık kesimleri üretiyor: P1 GO'da 73/117 terim aktif (13 terimde eşik <0.05); P1 Pfam'da 534/1000 aktif (246 terimde <0.05, en düşük 0.0009); P2_CL GO'da 73/117 aktif (8'inde <0.05). Dolayısıyla "çağrıldı" ≠ "yüksek olasılık". 710.585 proteinde P1 güven katmanı: GO≥0.5: 448.812; yalnız Pfam: 108.265; GO çağrısı var ama olasılık <0.5: 59.451; çağrı yok: 88.886 (+5.171 top5 dışı). **Val precision ≥0.80 bir PPV garantisi değildir** ve dark/dağılım dışı proteinlere aktarılmaz.
- **Baskın geniş terimler.** En sık GO çağrıları catalytic activity, transferase/hydrolase activity vb.; bu terimler bilgi içeriği düşük.
- **Karşılaştırma retrospektif.** Phase 1 test seti Phase 2'den önce görüldü; Phase 2 seçimi val'de yapıldı ama test hâlâ aynı set.
- **P1 tek seed; P2_shuffled_CL tek seed.** P1–P2 farkındaki seed belirsizliği ölçülemedi.
- **Aile tutarlılığı enflasyonu.** Önceki headline Jaccard (P1 0.580, P2 0.557) iki boş çağrı kümesini 1 sayıyor. Aynı baz (yalnız boş-olmayan çiftler, GO-slim) ile yeniden hesaplandı (`T6_family_consistency_P1_P2_same_basis.tsv`, 415 B2 ailesi): **P1 0.338 (323 aile), P2_CL 0.317 (325 aile)**; permütasyon nullu 0.044 / 0.055 (199 permütasyon, p=0.005 — bu n ile ulaşılabilecek en küçük değer). Tutarlılık tesadüfün çok üstünde ama P1 P2'den düşük değil. Phase 2 dosyasındaki "0.434" boş-olmayan değeri bu hesaplamayla yeniden üretilemedi (farklı hesap tanımı olabilir, doğrulanamadı); rapor yeniden hesaplanan değerleri kullanıyor. Aile tutarlılığı doğruluk kanıtı değil: aynı HOG üyeleri aynı embedding/teacher bilgisini paylaşır.

![Aile tutarlılığı](F2_family_consistency_same_basis.png)

## 6. İncelenmek üzere ayrılan 119 aile (görev 3)

`T4_named119_family_review.tsv`: 119 B2 temsilcisi için NCBI ürün adı, P1 ve P2_CL çağrıları, "bilgilendirici terim" (çağrı sıklığı ≥%10 olan 4 geniş terim hariç) ve sınıf düzeyi literatür notu. **Otomatik "doğru/yanlış" puanı verilmedi.** Bulgular:

- 119'un 72'sinde P1, 80'inde P2 yalnız geniş terim veya hiç çağrı veriyor; **22'sinde ikisi de bilgilendirici** terim veriyor, 15'inde ikisinin bilgilendirici terimi örtüşüyor.
- NCBI ürün adlarının çoğu "-like"/homoloji aktarımı; bazıları dizi gerçeğiyle uyumsuz görünüyor (ör. "vicilin-like seed storage protein At2g18540", "magnetosome-associated protein MamJ-like", "urease accessory protein UreE" gibi bakteri/bitki adları balık proteinlerinde). Bu yüzden "isim ile uyum" zayıf bir referanstır.
- 29 proteine sınıf düzeyinde literatür notu eklendi (mucin, trichohyalin/S100 fused-type, golgin, RNF12). Literatür **yalnızca sınıf düzeyinde** ve çoğu memeli/amniyot odaklı; balık ortologları için doğrudan kanıt değil. PubMed'den alınan ve doğrulanan kaynaklar (According to PubMed): mucin evrimi [Lang 2016](https://doi.org/10.1093/molbev/msw066), [Lang 2007](https://doi.org/10.1073/pnas.0705984104) (balıklarda mucin-benzeri proteinler dahil); S100 fused-type proteinler [Kizawa 2011](https://doi.org/10.1016/j.biochi.2011.05.028), [Wu 2011](https://doi.org/10.1038/jid.2011.71); golgin tethering [Wong 2017](https://doi.org/10.1186/s12915-016-0345-3); RLIM/RNF12 (zebra balığı rlim mutantı dahil) [Frints 2019](https://doi.org/10.1038/s41380-018-0065-x).
- Örnek uyumlu kayıtlar: mucin-2-like → "extracellular region" (P1 ve P2). Örnek zayıf kayıtlar: mucin-2, trichohyalin için yalnız "catalytic activity".
- Kalan ~90 aile için literatür araması yapılmadı veya sonuç alınamadı; manuel inceleme gerektirir.

## 7. 1.136 P2-only strict dark protein (görev 4) ve bağımsız veri (görev 5)

Phase 2 yeni tahmin üretiyor: strict dark'ta both 3.860 / P1-only 1.263 / **P2-only 1.136** / neither 1.593. Aday dosyası ile master kayıtları aynı 1.136 ID'yi içeriyor (doğrulandı). Dağılım: A_rescuable 381, B2 381, C 258 (tümü singleton HOG), B 116.

Güvenilirlik özellikleri (1.528 aday-terim çifti): P2'nin çağırdığı terimin P1'de zaten **aktif** olması %99.5 (yani "P2-only" çoğunlukla P1'in aynı terimi eşik altı bırakmasından doğuyor, yeni bilgi değil); terimin P1 top5'inde olması %32.8; bilgilendirici terim (IC≥3 ve derinlik≥2) %17; P2 skoru ≥0.5 %55.2; semantic_BCE de aynı terimi çağırıyor %21.9; random_CL de çağırıyor %34.0. En sık terimler catalytic activity (521), molecular transducer activity (163), DNA binding (120).

Katmanlar (protein düzeyi, en iyi terim): bilgilendirici + skor ≥0.5 + BCE de çağırıyor + aile desteği (≥2 diğer üye çağırıyor ve ≥%50 aynı terim) = **Tier A: 15**; bilgilendirici + skor ≥0.5 + (BCE veya aile desteği) = **Tier B: 60**; yalnız bilgilendirici çağrı = **Tier C: 163**; yalnız geniş terim = **Tier D: 898**. Tier A/B toplam **75 protein, 32 bağımsız HOG-terim grubu, 23 tür**; ürün adı bilgilendirici olan 41. Listeler: `T5b_reliable_candidates_tierAB_75.tsv` (güvenilir adaylar), `T5_p2_only_strict_dark_1136_candidates.tsv` (tamamı).

Uyarılar: (i) "güvenilir" yalnızca iç tutarlılık ölçütüdür; aile üyeleri ve model karşılaştırmaları aynı embedding ve teacher etiketlerini paylaştığı için bağımsız kanıt değildir. (ii) Bazı Tier A adayları ürün adıyla çelişiyor (ör. "transcription factor HES-7-like" → extracellular region, skor 0.996); bunlar önce sekans/domain kontrolü gerektirir. (iii) Tüm adaylar `unverified_prediction`.

**Bağımsız deneysel veri:** Phase 2 `external_evidence_manifest.json` dondurulmuş bir deneysel GOA tablosu bulmadı (`used_as_independent_evidence=false`) ve bu oturumda dışarıdan bir deneysel kaynak çekilmedi. DIAMOND/SwissProt isabetleri teacher'ı eğittiği için bağımsız değildir. Dolayısıyla tahminler deneysel veriyle **karşılaştırılamadı**; bu projenin açık bir sınırlılığıdır.

## 8. Nihai anotasyon tablosu (görev 6)

`T7_final_protein_annotation_table.tsv.gz`: 710.585 satır (gar dahil), benzersiz (species, protein_id). Sütunlar: kimlik/tür/uzunluk/HOG/ürün; set ve dark etiketi; teacher GO/Pfam; **Phase 1 (ana)**: GO/Pfam çağrıları, max olasılıklar, en iyi çağrı olasılığı, güven katmanı, top5; **Phase 2 CL (ayrı sütunlar)**: GO çağrıları, skorlar, top5; P1↔P2 geçiş kategorisi (both/P1_only/P2_only/neither); aday katmanı/terimi/skoru ve `validation_status`. spotted_gar için referans etiket yoktur (yalnız tahmin). Çağrı toplamları doğrulandı: P1 605.551 (gar hariç) / 621.699 (dahil); P2 any 615.156.

## 9. Figürler (görev 7)

Mevcut figürler iu33'te listelendi (Phase 1: 9 PNG; Phase 2: 10 PNG+PDF) ancak bu oturumda **görsel olarak açılıp denetlenemedi** (iu33'te analiz hücresi çalışmıyor). Dosya listesi ve dayandıkları tablolara göre iki figürün sayısal temeli bayat olduğundan yeni dosya olarak yeniden çizildi (eskilerin üzerine yazılmadı): `F1_seed_comparison_P1_vs_P2.png` (Phase 2 `01_test_model_comparison` yalnız seed 42 gösteriyordu), `F2_family_consistency_same_basis.png` (Phase 2 `06_dark_family_consistency` ve Phase 1 aile figürü çift-boş çiftleri 1 sayan tabanı kullanıyordu). Diğer figürler (precision–coverage, UMAP, eğitim eğrileri, per-term, partial) değiştirilmedi; bayat olduklarına dair bir bulgu yok ama göz kontrolü yapılmadı.

## 10. Sınırlılıklar (özet)

P1 ve shuffled kontrol tek seed; test retrospektif; bootstrap 178/1000; eşikler düşük olasılıkta; geniş terim baskısı; bağımsız deneysel doğrulama yok; 119 ailenin manuel incelemesi kısmi ve literatür sınıf düzeyinde; aday katmanları iç ölçütlerdir; permütasyon p değerleri 199 permütasyonla sınırlı; `metrics_test.tsv` seed 43/44 satırları bayat.

## 11. Önerilen sonraki adım (yeni analiz başlatmadan)

Tier A/B adaylarından seçilenlerin (ör. 32 HOG-terim grubunun temsilcileri) InterProScan/Foldseek ile domain ve yapı kontrolü; P1'in ikinci/üçüncü seed'inin koşulması (P1–P2 karşılaştırmasını simetrik yapmak için); eşik kuralına olasılık tabanı (ör. ≥0.2) konarak yeniden precision–coverage raporu.
