"""FAZ 7 H1 (convergent WGD retention) testleri."""
import pandas as pd
import pytest

from faz7_h1 import (
    apply_inflation_correction,
    classify_expansion,
    convergence_permutation_test,
    expansion_scores_for_pair,
    genome_inflation_factors,
    observed_convergence,
    pair_convergence_count,
    reliable_pfams,
)


def _pfam(rows: list) -> pd.DataFrame:
    """4c_pfam_level.tsv'nin H1 icin gereken minimal hali."""
    cols = ["pfam_id", "wgd_expansion_score_rt", "wgd_expansion_score_cs"]
    return pd.DataFrame(rows, columns=cols)


def _species_genes(rows: list) -> pd.DataFrame:
    """4a_species_level.tsv'nin inflation faktoru icin gereken minimal hali."""
    return pd.DataFrame(rows, columns=["species", "n_genes"])


def test_classify_expansion_calls_pfam_above_threshold() -> None:
    """Esigi asan Pfam o lineage'de expanded; convergent = kesisim."""
    pfam = _pfam(
        [
            ["PF00001", 3.0, 4.0],  # hem RT hem CS
            ["PF00002", 2.5, 1.0],  # sadece RT
            ["PF00003", 1.0, 1.0],  # hicbiri
        ]
    )

    calls = classify_expansion(pfam, threshold=2.0)

    assert calls.expanded_rt == frozenset({"PF00001", "PF00002"})
    assert calls.expanded_cs == frozenset({"PF00001"})
    assert calls.convergent == frozenset({"PF00001"})


def test_classify_expansion_ignores_nan_scores() -> None:
    """NaN expansion skoru (orn. mean_count_non_wgd=0) expanded sayilmaz."""
    pfam = _pfam(
        [
            ["PF00001", float("nan"), 5.0],
            ["PF00002", 5.0, float("nan")],
        ]
    )

    calls = classify_expansion(pfam, threshold=2.0)

    assert calls.expanded_rt == frozenset({"PF00002"})
    assert calls.expanded_cs == frozenset({"PF00001"})


def test_observed_convergence_reports_counts_and_correlation() -> None:
    """observed_convergence kume sayilarini ve Spearman korelasyonu verir."""
    pfam = _pfam(
        [
            ["PF1", 1.0, 1.0],
            ["PF2", 2.0, 3.0],
            ["PF3", 3.0, 5.0],
        ]
    )

    stats = observed_convergence(pfam, threshold=2.0)

    assert stats.n_expanded_rt == 1  # PF3
    assert stats.n_expanded_cs == 2  # PF2, PF3
    assert stats.n_convergent == 1  # PF3
    assert stats.score_correlation == 1.0  # mukemmel rank uyumu


def test_reliable_pfams_keeps_only_well_covered_pfams() -> None:
    """Kapsam filtresi: n_species_present>10 VE mean_count_non_wgd>3.

    5c-04 figuru de bu filtreyi kullandi: dusuk kopyali Pfam'larda
    expansion orani (count/mean) kararsiz oldugu icin elenir.
    """
    pfam = pd.DataFrame(
        [
            ["PF_keep", 15, 8.0],        # ikisi de gecer        -> kalir
            ["PF_few_species", 9, 8.0],  # 9 tur (10'dan buyuk degil) -> elenir
            ["PF_low_count", 15, 2.0],   # mean kopya 2 (3'ten buyuk degil) -> elenir
        ],
        columns=["pfam_id", "n_species_present", "mean_count_non_wgd"],
    )

    kept = reliable_pfams(pfam)

    assert list(kept["pfam_id"]) == ["PF_keep"]


def test_genome_inflation_factors_relative_to_non_wgd_mean() -> None:
    """Inflation faktoru = n_genes[WGD] / non-WGD n_genes ortalamasi."""
    species = _species_genes(
        [
            ["rainbow_trout", 40000],
            ["chinese_sucker", 30000],
            ["sp_x", 20000],
            ["sp_y", 20000],
        ]
    )

    factors = genome_inflation_factors(
        species,
        wgd_species=["rainbow_trout", "chinese_sucker"],
        non_wgd_species=["sp_x", "sp_y"],
    )

    assert factors == {"rainbow_trout": 2.0, "chinese_sucker": 1.5}


def test_apply_inflation_correction_divides_scores_by_factor() -> None:
    """Duzeltilmis skor = ham expansion skoru / genom inflation faktoru."""
    pfam = _pfam([["PF1", 4.0, 3.0]])

    corrected = apply_inflation_correction(
        pfam, inflation_rt=2.0, inflation_cs=1.5
    )

    assert corrected.loc[0, "wgd_expansion_score_rt"] == 2.0
    assert corrected.loc[0, "wgd_expansion_score_cs"] == 2.0


def test_expansion_scores_for_pair_relative_to_baseline_mean() -> None:
    """Cift expansion skoru = turun count'u / baseline ortalama count."""
    counts = pd.DataFrame(
        [["PF1", 10, 8, 2, 2]],
        columns=["pfam_id", "count_a", "count_b", "count_x", "count_y"],
    )

    scores = expansion_scores_for_pair(
        counts, "a", "b", baseline_species=["x", "y"]
    )

    assert scores.loc[0, "score_a"] == 5.0  # 10 / mean(2, 2)
    assert scores.loc[0, "score_b"] == 4.0  # 8 / mean(2, 2)


def test_pair_convergence_count_counts_pfams_expanded_in_both() -> None:
    """Iki turde de esigi asan Pfam'lar convergent sayilir."""
    counts = pd.DataFrame(
        [
            ["PF1", 10, 8, 2, 2],  # skor 5, 4 -> ikisi de >2 -> convergent
            ["PF2", 2, 2, 2, 2],   # skor 1, 1 -> degil
        ],
        columns=["pfam_id", "count_a", "count_b", "count_x", "count_y"],
    )
    gene_counts = pd.Series({"a": 1, "b": 1, "x": 1, "y": 1})  # inflation = 1

    n = pair_convergence_count(
        counts, gene_counts, "a", "b",
        baseline_species=["x", "y"], threshold=2.0,
    )

    assert n == 1


def test_pair_convergence_count_applies_inflation_correction() -> None:
    """Inflation duzeltmesi sismis genomun ham expansion'ini zayiflatir."""
    counts = pd.DataFrame(
        [["PF1", 6, 8, 2, 2]],  # ham score_a=3, score_b=4
        columns=["pfam_id", "count_a", "count_b", "count_x", "count_y"],
    )
    # a'nin genomu 2x sismis -> duzeltilmis score_a = 3 / 2 = 1.5 < 2 esik
    gene_counts = pd.Series({"a": 40000, "b": 20000, "x": 20000, "y": 20000})

    n = pair_convergence_count(
        counts, gene_counts, "a", "b",
        baseline_species=["x", "y"], threshold=2.0,
    )

    assert n == 0  # corrected_a=1.5 esigi gecemiyor


def test_convergence_permutation_test_observed_beats_random_pairs() -> None:
    """Gozlenen convergence rastgele ciftlerin null'unu asinca p kucuk olur."""
    counts = pd.DataFrame(
        [["PF1", 20, 20, 2, 2, 2]],
        columns=[
            "pfam_id", "count_w1", "count_w2",
            "count_n1", "count_n2", "count_n3",
        ],
    )
    gene_counts = pd.Series({"w1": 1, "w2": 1, "n1": 1, "n2": 1, "n3": 1})

    result = convergence_permutation_test(
        counts, gene_counts,
        wgd_pair=("w1", "w2"),
        non_wgd_species=["n1", "n2", "n3"],
        threshold=2.0,
        n_permutations=100,
        seed=0,
    )

    assert result.observed == 1         # PF1 her iki WGD turunde de >2x
    assert result.null_mean == 0.0      # rastgele ciftler convergent uretmiyor
    assert result.p_value == pytest.approx(1 / 101)


def test_convergence_permutation_test_restricts_to_candidate_pairs() -> None:
    """candidate_pairs verilince null yalnizca o ciftlerden ornekler."""
    counts = pd.DataFrame(
        [["PF1", 100, 100, 100, 100, 10, 10]],
        columns=[
            "pfam_id", "count_w1", "count_w2",
            "count_n1", "count_n2", "count_n3", "count_n4",
        ],
    )
    gene_counts = pd.Series(
        {"w1": 1, "w2": 1, "n1": 1, "n2": 1, "n3": 1, "n4": 1}
    )

    result = convergence_permutation_test(
        counts, gene_counts,
        wgd_pair=("w1", "w2"),
        non_wgd_species=["n1", "n2", "n3", "n4"],
        threshold=2.0,
        n_permutations=50,
        seed=0,
        candidate_pairs=[("n1", "n2")],
    )

    # her permutasyon (n1,n2)'yi kullanir: baseline [n3,n4] ort=10,
    # skor 100/10=10 > 2 -> her permutasyonda 1 convergent
    assert result.null_mean == 1.0
