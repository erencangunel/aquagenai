"""FAZ 7 ortak modulu testleri."""
from io import StringIO

from Bio import Phylo
import pandas as pd
import pytest

from faz7_common import (
    define_groups,
    group_assignment_table,
    load_species_metadata,
    load_species_tree,
    patristic_distance,
)


def _metadata(rows: list) -> pd.DataFrame:
    """species_metadata.tsv semasinin minimal hali."""
    cols = ["species", "has_4R_WGD", "has_independent_WGD", "is_outgroup"]
    return pd.DataFrame(rows, columns=cols)


def test_define_groups_partitions_species_by_wgd_status() -> None:
    """define_groups turleri WGD durumuna gore uc gruba ayirir."""
    meta = _metadata(
        [
            ["rainbow_trout", True, False, False],
            ["chinese_sucker", False, True, False],
            ["northern_pike", False, False, False],
            ["spotted_gar", False, False, True],
        ]
    )

    groups = define_groups(meta)

    assert groups.wgd == ("rainbow_trout", "chinese_sucker")
    assert groups.non_wgd == ("northern_pike",)
    assert groups.outgroup == ("spotted_gar",)


def test_real_metadata_yields_expected_21_species_partition() -> None:
    """Gercek species_metadata.tsv 2 WGD / 18 non-WGD / 1 outgroup verir."""
    meta = load_species_metadata()
    groups = define_groups(meta)

    assert set(groups.wgd) == {"rainbow_trout", "chinese_sucker"}
    assert set(groups.outgroup) == {"spotted_gar"}
    assert len(groups.non_wgd) == 18
    total = len(groups.wgd) + len(groups.non_wgd) + len(groups.outgroup)
    assert total == 21


def test_group_assignment_table_labels_every_species() -> None:
    """group_assignment_table her ture bir grup etiketi verir."""
    meta = _metadata(
        [
            ["rainbow_trout", True, False, False],
            ["northern_pike", False, False, False],
            ["spotted_gar", False, False, True],
        ]
    )

    table = group_assignment_table(meta)

    labels = dict(zip(table["species"], table["group"]))
    assert labels == {
        "rainbow_trout": "wgd",
        "northern_pike": "non_wgd",
        "spotted_gar": "outgroup",
    }


def test_load_species_metadata_missing_file_raises_clear_error() -> None:
    """Dosya yoksa net bir FileNotFoundError firlatir."""
    with pytest.raises(FileNotFoundError, match="bulunamadi"):
        load_species_metadata("yok_boyle_bir_dosya.tsv")


def test_load_species_metadata_missing_column_raises_clear_error(tmp_path) -> None:
    """Beklenen kolon eksikse net bir ValueError firlatir."""
    bad = tmp_path / "bad_metadata.tsv"
    bad.write_text("species\tis_outgroup\nrainbow_trout\tFalse\n")
    with pytest.raises(ValueError, match="eksik kolon"):
        load_species_metadata(bad)


def test_define_groups_rejects_species_marked_both_wgd_and_outgroup() -> None:
    """Bir tur hem WGD hem outgroup isaretliyse ValueError firlatir."""
    meta = _metadata([["weird_species", True, False, True]])

    with pytest.raises(ValueError, match="hem WGD hem outgroup"):
        define_groups(meta)


def test_patristic_distance_sums_branch_lengths() -> None:
    """Patristik mesafe = iki yaprak arasindaki dal uzunluklari toplami."""
    tree = Phylo.read(StringIO("((A:1.0,B:1.0):1.0,C:3.0);"), "newick")

    assert patristic_distance(tree, "A", "B") == 2.0  # 1.0 + 1.0
    assert patristic_distance(tree, "A", "C") == 5.0  # 1.0 + 1.0 + 3.0


def test_load_species_tree_has_all_21_species() -> None:
    """Gercek tur agaci 21 yaprak (20 teleost + outgroup) icerir."""
    tree = load_species_tree()

    leaves = [leaf.name for leaf in tree.get_terminals()]
    assert len(leaves) == 21
