# Phase 2 sonuçları

Bu karşılaştırma retrospective bir shared benchmark'tır. Phase 1 test etiketleri Phase 2 başlamadan görülmüştü. Test, eşik veya lambda seçiminde kullanılmadı.

## Karar

On this shared retrospective test, P1_MLP remains the stronger GO annotator. Phase 2 does not replace it.

Seçilen model P2_semantic_CL, seed 42, lambda 0.1. Seçim metriği validation GO micro-AUPRC, yakın eşitlikte macro-AUPRC. Validation micro 0.758264, macro 0.465610.

## Test

P1_MLP micro 0.774571, macro 0.472913, precision 0.766427, recall 0.726214, coverage 0.744110.
P2_semantic_BCE micro 0.767019, macro 0.470705, precision 0.773947, recall 0.717963, coverage 0.728479.
P2_semantic_CL micro 0.766971, macro 0.467717, precision 0.761588, recall 0.733655, coverage 0.763746.
P2_random_CL micro 0.768074. P2_shuffled_CL micro 0.765835.

CL - P1 micro delta -0.0076 (95% CI -0.0137, -0.0012, n=178).
CL - P1 macro delta -0.0052 (95% CI -0.0203, 0.0029, n=178).
CL - P1 precision delta -0.0048 (95% CI -0.0205, 0.0127, n=178).
CL - P1 recall delta 0.0074 (95% CI -0.0006, 0.0176, n=178).
CL - P1 coverage delta 0.0196 (95% CI 0.0015, 0.0353, n=178).

Fmax eşiği yalnız o splitin eğrisinden hesaplanan betimsel bir sayıdır. Çağrılar validation eşiğini kullanır. Val hedefi P>=0.80 testte garanti değildir.

## Dark proteome

Strict dark: both 3860, P1-only 1263, P2-only 1136, neither 1593. Net P2-only eksi P1-only = -127.
None: both 4962, P1-only 1403, P2-only 1212, neither 1706.

Yeni bir GO çağrısı doğrulanmış kurtarma değildir. Dosyalardaki adayların validation_status alanı unverified_prediction.

No frozen experimental GOA evidence table with EXP/IDA/IPI/IMP/IGI/IEP codes was found under Phase 1 data. DIAMOND/SwissProt hits that trained the teacher labels are not independent evidence. Dark calls stay unverified_prediction.

## Metin encoder

sentence-transformers/all-MiniLM-L6-v2 revision 1110a243fdf4706b3f48f1d95db1a4f5529b4d41, license apache-2.0, output dim 384, weights sha256 53aa51172d142c89d9012cce15ae4d6cc0ca6895895114379cacb4fab128d9db.

## Phase 1 QC

QC satırı 78. Mismatch sayısı 0.

Phase 1 Pfam çağrıları değişmeden taşındı. Phase 2 bir Pfam iyileştirmesi iddia etmez.

## Seed duyarlılığı

P2_semantic_CL seed_43: micro 0.763310, macro 0.470219, precision 0.758638, recall 0.738421, coverage 0.768154.
P2_semantic_BCE seed_43: micro 0.767262, macro 0.473695, precision 0.779456, recall 0.715246, coverage 0.722190.
P2_random_CL seed_43: micro 0.764299, macro 0.472174, precision 0.764840, recall 0.733323, coverage 0.754525.
P2_semantic_CL seed_44: micro 0.762966, macro 0.461885, precision 0.760363, recall 0.729112, coverage 0.760187.
P2_semantic_BCE seed_44: micro 0.766545, macro 0.471854, precision 0.773476, recall 0.722285, coverage 0.732280.
P2_random_CL seed_44: micro 0.763538, macro 0.467671, precision 0.765801, recall 0.733592, coverage 0.753878.
