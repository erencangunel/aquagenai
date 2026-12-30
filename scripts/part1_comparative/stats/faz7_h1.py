"""FAZ 7 — H1 (convergent WGD retention).

H1: rainbow_trout (Ss4R) ve chinese_sucker (bagimsiz WGD) — iki bagimsiz
genom katlanmasi — ayni Pfam domain'lerini paralel olarak fazladan tutmus mu?

Bu modul siniflandirma + GOZLENEN istatistikleri uretir. Istatistiksel
cikarim (permutation null) FAZ 7.4'te yapilir: n=2 bagimsiz WGD olayi
oldugu icin per-Pfam p-degeri uretilemez, guc convergence testindedir.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

# 4c_pfam_level.tsv'de WGD lineage'lerin onceden hesaplanmis expansion skorlari
# (skor = count_lineage / mean_count_non_wgd)
EXPANSION_SCORE_RT = "wgd_expansion_score_rt"
EXPANSION_SCORE_CS = "wgd_expansion_score_cs"


@dataclass(frozen=True)
class ExpansionCalls:
    """Bir esik degerinde RT/CS expanded Pfam kume cagrilari."""

    threshold: float
    expanded_rt: frozenset[str]
    expanded_cs: frozenset[str]

    @property
    def convergent(self) -> frozenset[str]:
        """Hem RT hem CS'de expanded — convergent retention adaylari."""
        return self.expanded_rt & self.expanded_cs


@dataclass(frozen=True)
class ConvergenceStats:
    """Bir esik degerinde gozlenen convergence istatistikleri."""

    threshold: float
    n_expanded_rt: int
    n_expanded_cs: int
    n_convergent: int
    score_correlation: float


@dataclass(frozen=True)
class PermutationResult:
    """Convergence permutasyon testinin sonucu."""

    threshold: float
    observed: int
    n_permutations: int
    null_mean: float
    p_value: float


def reliable_pfams(
    pfam: pd.DataFrame,
    min_species_present: int = 10,
    min_mean_count_non_wgd: float = 3.0,
) -> pd.DataFrame:
    """Kapsam filtresi — guvenilir expansion skoru olan Pfam'lari dondurur.

    Bir Pfam gecer: min_species_present'ten fazla turde bulunur VE non-WGD
    ortalama kopya sayisi min_mean_count_non_wgd'den buyuktur. Dusuk kopyali
    Pfam'larda expansion orani (count / mean) kararsizdir — mean=1 iken
    count=4 olmasi "4x" gibi gorunur ama gurultu. 5c-04 figuru de ayni
    filtreyi kullandi (n_species_present>10 & mean_count_non_wgd>3).
    """
    keep = (pfam["n_species_present"] > min_species_present) & (
        pfam["mean_count_non_wgd"] > min_mean_count_non_wgd
    )
    return pfam.loc[keep].copy()


def genome_inflation_factors(
    species_table: pd.DataFrame,
    wgd_species: Sequence[str],
    non_wgd_species: Sequence[str],
    gene_count_col: str = "n_genes",
) -> dict[str, float]:
    """Her WGD turu icin genom inflation faktoru.

    inflation = n_genes[WGD turu] / non-WGD turlerin n_genes ortalamasi.
    Bir WGD genomu kabaca 2x buyur; bu faktor o buyumeyi nicelestirir.
    """
    gene_counts = species_table.set_index("species")[gene_count_col]
    baseline = gene_counts.loc[list(non_wgd_species)].mean()
    return {
        species: float(gene_counts.loc[species] / baseline)
        for species in wgd_species
    }


def apply_inflation_correction(
    pfam: pd.DataFrame, inflation_rt: float, inflation_cs: float
) -> pd.DataFrame:
    """Expansion skorlarini WGD genom inflation faktorune bolerek duzeltir.

    Duzeltilmis skor > esik => Pfam genomun genelinden FAZLA buyumus
    (gercek ohnolog retention) demektir; sadece genom katlanmasi degil.
    Yeni bir DataFrame dondurur, girdiyi degistirmez.
    """
    corrected = pfam.copy()
    corrected[EXPANSION_SCORE_RT] = pfam[EXPANSION_SCORE_RT] / inflation_rt
    corrected[EXPANSION_SCORE_CS] = pfam[EXPANSION_SCORE_CS] / inflation_cs
    return corrected


def classify_expansion(pfam: pd.DataFrame, threshold: float) -> ExpansionCalls:
    """Her Pfam'i RT ve CS icin expanded/degil olarak siniflandirir.

    Bir Pfam, expansion skoru threshold'u asiyorsa o lineage'de 'expanded'.
    NaN skor (orn. mean_count_non_wgd=0) esik karsilastirmasinda False verir,
    yani expanded sayilmaz.
    """
    expanded_rt = pfam.loc[pfam[EXPANSION_SCORE_RT] > threshold, "pfam_id"]
    expanded_cs = pfam.loc[pfam[EXPANSION_SCORE_CS] > threshold, "pfam_id"]
    return ExpansionCalls(
        threshold=threshold,
        expanded_rt=frozenset(expanded_rt),
        expanded_cs=frozenset(expanded_cs),
    )


def observed_convergence(pfam: pd.DataFrame, threshold: float) -> ConvergenceStats:
    """Esikteki gozlenen convergence istatistiklerini hesaplar.

    - kume sayilari: RT / CS / convergent expanded Pfam adetleri
    - score_correlation: RT ve CS expansion skorlari arasinda Spearman rho
      (rank-tabanli; expansion skoru dagilimi carpik oldugu icin Pearson degil)
    """
    calls = classify_expansion(pfam, threshold)
    paired = pfam[[EXPANSION_SCORE_RT, EXPANSION_SCORE_CS]].dropna()
    rho = paired[EXPANSION_SCORE_RT].corr(
        paired[EXPANSION_SCORE_CS], method="spearman"
    )
    return ConvergenceStats(
        threshold=threshold,
        n_expanded_rt=len(calls.expanded_rt),
        n_expanded_cs=len(calls.expanded_cs),
        n_convergent=len(calls.convergent),
        score_correlation=float(rho),
    )


def expansion_scores_for_pair(
    counts: pd.DataFrame,
    species_a: str,
    species_b: str,
    baseline_species: Sequence[str],
) -> pd.DataFrame:
    """Bir tur cifti icin Pfam expansion skorlari.

    Her skor = turun Pfam count'u / baseline turlerin ortalama count'u.
    counts tablosu per-tur 'count_<species>' kolonlari icermelidir.
    Donen tablo: pfam_id, score_a, score_b. Onceden hesaplanmis
    wgd_expansion_score_rt/cs kolonlari yalnizca RT/CS'e ozel oldugu icin
    permutasyon (sahte WGD ciftleri) skorlari buradan yeniden hesaplanir.
    """
    baseline_cols = [f"count_{species}" for species in baseline_species]
    baseline_mean = counts[baseline_cols].mean(axis=1).to_numpy()
    return pd.DataFrame(
        {
            "pfam_id": counts["pfam_id"].to_numpy(),
            "score_a": counts[f"count_{species_a}"].to_numpy() / baseline_mean,
            "score_b": counts[f"count_{species_b}"].to_numpy() / baseline_mean,
        }
    )


def pair_convergence_count(
    counts: pd.DataFrame,
    gene_counts: pd.Series,
    species_a: str,
    species_b: str,
    baseline_species: Sequence[str],
    threshold: float,
) -> int:
    """Bir tur cifti icin inflation-duzeltilmis convergent Pfam sayisi.

    Her turun expansion skoru kendi genom inflation faktorune bolunur
    (faktor = n_genes[tur] / baseline turlerin n_genes ortalamasi); iki
    turde de duzeltilmis skor threshold'u asan Pfam'lar sayilir.
    """
    scores = expansion_scores_for_pair(
        counts, species_a, species_b, baseline_species
    )
    baseline_genes = gene_counts.loc[list(baseline_species)].mean()
    inflation_a = gene_counts.loc[species_a] / baseline_genes
    inflation_b = gene_counts.loc[species_b] / baseline_genes
    corrected_a = scores["score_a"] / inflation_a
    corrected_b = scores["score_b"] / inflation_b
    convergent = (corrected_a > threshold) & (corrected_b > threshold)
    return int(convergent.sum())


def convergence_permutation_test(
    counts: pd.DataFrame,
    gene_counts: pd.Series,
    wgd_pair: tuple[str, str],
    non_wgd_species: Sequence[str],
    threshold: float,
    n_permutations: int = 10_000,
    seed: int = 42,
    candidate_pairs: Sequence[tuple[str, str]] | None = None,
) -> PermutationResult:
    """Gozlenen WGD convergence'ini rastgele tur ciftleriyle test eder.

    Null model: her permutasyonda bir 'sahte WGD cifti' secilir ve ayni
    inflation-duzeltilmis convergence hesabi uygulanir. p-degeri, null'da
    gozlenen degere ulasan/asan permutasyon oranidir (+1 duzeltmeli).

    candidate_pairs verilirse null yalnizca bu ciftlerden ornekler (orn.
    RT-CS kadar filogenetik olarak uzak ciftlerle eslesmeli adil null).
    None ise non-WGD havuzdan rastgele 2 tur secilir.
    """
    observed = pair_convergence_count(
        counts, gene_counts, wgd_pair[0], wgd_pair[1],
        non_wgd_species, threshold,
    )
    pool = list(non_wgd_species)
    rng = np.random.default_rng(seed)
    null = np.empty(n_permutations, dtype=int)
    for i in range(n_permutations):
        if candidate_pairs is None:
            picked = rng.choice(pool, size=2, replace=False)
            species_a, species_b = str(picked[0]), str(picked[1])
        else:
            species_a, species_b = candidate_pairs[
                rng.integers(len(candidate_pairs))
            ]
        baseline = [s for s in pool if s != species_a and s != species_b]
        null[i] = pair_convergence_count(
            counts, gene_counts, species_a, species_b, baseline, threshold
        )
    p_value = (int(np.sum(null >= observed)) + 1) / (n_permutations + 1)
    return PermutationResult(
        threshold=threshold,
        observed=observed,
        n_permutations=n_permutations,
        null_mean=float(null.mean()),
        p_value=p_value,
    )
