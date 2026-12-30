"""FAZ 7 — Istatistiksel test ortak yardimcilari.

Tur gruplandirmasi, metadata yukleme ve (ileride) filogenetik altyapi.
H1 (convergent WGD retention) ve H2 (phylogenetic inertia) testleri
bu moduldeki ortak tanimlari paylasir.
"""
from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from Bio import Phylo
import pandas as pd

WORK_ROOT = Path(os.environ.get("WORK_ROOT", "."))

# define_groups'un calismasi icin metadata'da bulunmasi zorunlu kolonlar
REQUIRED_METADATA_COLUMNS = (
    "species",
    "has_4R_WGD",
    "has_independent_WGD",
    "is_outgroup",
)


def load_species_metadata(path: Path | str | None = None) -> pd.DataFrame:
    """species_metadata.tsv'yi yukler ve dogrular.

    path verilmezse WORK_ROOT (varsayilan: proje koku) altinda arar.
    Dosya yoksa FileNotFoundError, beklenen kolon eksikse ValueError firlatir.
    """
    if path is None:
        path = WORK_ROOT / "species_metadata.tsv"
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"species metadata bulunamadi: {path}")

    metadata = pd.read_csv(path, sep="\t")
    missing = [c for c in REQUIRED_METADATA_COLUMNS if c not in metadata.columns]
    if missing:
        raise ValueError(
            f"species metadata eksik kolon(lar): {missing} — {path}"
        )
    return metadata


def load_species_tree(path: Path | str | None = None) -> Phylo.BaseTree.Tree:
    """OrthoFinder tur agacini (newick) yukler.

    path verilmezse WORK_ROOT/results/SpeciesTree_rooted.txt'den okur.
    """
    if path is None:
        path = WORK_ROOT / "results" / "SpeciesTree_rooted.txt"
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"tur agaci bulunamadi: {path}")
    return Phylo.read(str(path), "newick")


def patristic_distance(
    tree: Phylo.BaseTree.Tree, species_a: str, species_b: str
) -> float:
    """Iki tur (yaprak) arasindaki patristik mesafe.

    Patristik mesafe = iki yapragi birlestiren yol uzerindeki dal
    uzunluklarinin toplami.
    """
    leaves = {leaf.name: leaf for leaf in tree.get_terminals()}
    return float(tree.distance(leaves[species_a], leaves[species_b]))


@dataclass(frozen=True)
class SpeciesGroups:
    """WGD / non-WGD teleost / outgroup tur partisyonu (immutable)."""

    wgd: tuple[str, ...]
    non_wgd: tuple[str, ...]
    outgroup: tuple[str, ...]


def define_groups(metadata: pd.DataFrame) -> SpeciesGroups:
    """species_metadata tablosunu WGD durumuna gore uc gruba ayirir.

    - wgd: has_4R_WGD veya has_independent_WGD True olan turler
    - outgroup: is_outgroup True olan turler
    - non_wgd: kalan teleostlar

    Bir tur hem WGD hem outgroup isaretliyse ValueError firlatir.
    """
    is_wgd = metadata["has_4R_WGD"] | metadata["has_independent_WGD"]
    is_out = metadata["is_outgroup"]

    conflict = list(metadata.loc[is_wgd & is_out, "species"])
    if conflict:
        raise ValueError(f"tur hem WGD hem outgroup isaretli: {conflict}")

    wgd = tuple(metadata.loc[is_wgd, "species"])
    outgroup = tuple(metadata.loc[is_out, "species"])
    non_wgd = tuple(metadata.loc[~is_wgd & ~is_out, "species"])

    return SpeciesGroups(wgd=wgd, non_wgd=non_wgd, outgroup=outgroup)


def group_assignment_table(metadata: pd.DataFrame) -> pd.DataFrame:
    """Her tur icin grup etiketi (wgd/non_wgd/outgroup) iceren tidy tablo.

    metadata satir sirasini korur.
    """
    groups = define_groups(metadata)
    label_of: dict[str, str] = {}
    for group_name, members in (
        ("wgd", groups.wgd),
        ("non_wgd", groups.non_wgd),
        ("outgroup", groups.outgroup),
    ):
        for species in members:
            label_of[species] = group_name

    out = metadata[["species"]].copy()
    out["group"] = out["species"].map(label_of)
    return out
