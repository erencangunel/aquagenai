"""Shared IO, parsing, and config for the ESM-2 annotation pipeline.

Assumptions (AÇIK SORU — safest choice, logged by 00_inspect):
1. Project root is the directory that contains config.yaml. All paths in the
   config are relative to that directory.
2. Protein length and seq_hash use the FASTA sequence with trailing '*' removed.
   seq_hash is MD5 of that string. Embedding uses clean_sequence() afterwards.
3. Any residue that is not one of the 20 standard amino acids is written to X
   after trailing stops are stripped. The spec names *, U, O, B, Z, J; other
   nonstandard characters follow the same rule so the tokenizer cannot crash.
4. An 80/10/10 protein split is two GroupShuffleSplit steps (20% holdout, then
   half of that holdout). Fractions are of groups, so protein counts are logged.
5. ReduceLROnPlateau watches validation loss. Early stopping watches the mean
   of validation micro-AUPRC (GO and Pfam), as the spec states for stopping.
6. An empty product is not a "named" dark family.
7. Jaccard of two empty GO-slim sets is 1 (both predict nothing).
8. k-NN neighbours for a head are drawn only from train rows with that head's
   mask on. Weights are max(cosine, 0).
9. The global Fmax threshold is one number applied to both heads. Masked heads
   are left out of that protein's truth and prediction sets.
10. Per-term P>=0.80 thresholds for k-NN are fit on validation only and stored
    in models/thresholds_knn.json. The MLP thresholds stay in thresholds.json.
11. proteins.parquet keeps the required columns plus tool flags needed by the
    partial-set breakdown (has_eggnog, has_diamond, has_interpro, n_tools).
12. Full probabilities are recomputed from the saved model at evaluation time.
    Thresholded call lists cannot support AUPRC.
13. AÇIK SORU: fair-esm==0.4.0 does not provide esm2_t33_650M_UR50D. The run
    uses fair-esm 2.0.0 from the existing project environment, which does.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import time
from pathlib import Path
from typing import Iterable, Iterator

import numpy as np
import pandas as pd
import yaml

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
NONSTANDARD = set("*UOBZJ")
PFAM_RE = re.compile(r"PF\d{5}")
GO_RE = re.compile(r"GO:\d{7}")
REQUIRED_META_COLUMNS = [
    "protein_id",
    "species",
    "has_eggnog",
    "has_diamond",
    "has_interpro",
    "pfam_ids",
    "panther_ids",
    "smart_ids",
    "cdd_ids",
    "gene3d_ids",
    "superfamily_ids",
    "prosite_ids",
    "go_combined",
    "product",
]
MEMBER_DB_COLUMNS = [
    "pfam_ids",
    "panther_ids",
    "smart_ids",
    "cdd_ids",
    "gene3d_ids",
    "superfamily_ids",
    "prosite_ids",
]
COLORS = {
    "interpro": "#4C78A8",
    "eggnog": "#F58518",
    "diamond": "#54A24B",
    "all_three": "#B279A2",
    "none": "#9D755D",
    "mlp": "#E45756",
    "knn": "#72B7B2",
    "prior": "#BAB0AC",
    "composition": "#FF9DA6",
    "union": "#4C78A8",
    "dark": "#E45756",
    "consensus": "#4C78A8",
    "A_rescuable": "#54A24B",
    "B2_dark_clade": "#E45756",
    "B_lineage_restricted": "#F58518",
    "C_unassigned": "#9D755D",
}


def project_root() -> Path:
    return Path(__file__).resolve().parents[1]


def load_config(path: str | Path | None = None) -> dict:
    cfg_path = Path(path) if path else project_root() / "config.yaml"
    cfg_path = cfg_path.resolve()
    with cfg_path.open() as handle:
        cfg = yaml.safe_load(handle)
    root = cfg_path.parent
    cfg["_root"] = root
    cfg["_config_path"] = cfg_path
    paths = {}
    for key, value in cfg["paths"].items():
        candidate = Path(value)
        paths[key] = candidate if candidate.is_absolute() else (root / candidate)
    cfg["paths"] = paths
    return cfg


def ensure_dirs(cfg: dict) -> None:
    for key in ("work", "results", "logs"):
        cfg["paths"][key].mkdir(parents=True, exist_ok=True)
    for sub in (
        "index",
        "emb",
        "labels",
        "split",
        "models",
        "preds",
    ):
        (cfg["paths"]["work"] / sub).mkdir(parents=True, exist_ok=True)
    (cfg["paths"]["results"] / "figures").mkdir(parents=True, exist_ok=True)


def get_logger(name: str, log_file: Path) -> logging.Logger:
    logger = logging.getLogger(name)
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    stream = logging.StreamHandler()
    stream.setFormatter(formatter)
    logger.addHandler(stream)
    log_file.parent.mkdir(parents=True, exist_ok=True)
    file_handler = logging.FileHandler(log_file)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    return logger


def set_seeds(seed: int) -> None:
    os.environ["PYTHONHASHSEED"] = str(seed)
    np.random.seed(seed)
    try:
        import torch

        torch.manual_seed(seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(seed)
    except ImportError:
        pass


class StepTimer:
    def __init__(self, logger: logging.Logger, label: str):
        self.logger = logger
        self.label = label
        self.seconds = 0.0

    def __enter__(self) -> "StepTimer":
        self._t0 = time.perf_counter()
        return self

    def __exit__(self, *exc) -> None:
        self.seconds = time.perf_counter() - self._t0
        self.logger.info("%s finished in %.1f s", self.label, self.seconds)


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")


def read_json(path: Path) -> dict:
    return json.loads(path.read_text())


def species_from_fasta(data_dir: Path) -> list[str]:
    names = sorted(path.stem for path in (data_dir / "proteins_canonical").glob("*.fa"))
    if len(names) != 25:
        raise RuntimeError(f"Expected 25 FASTA files, found {len(names)} in {data_dir}")
    return names


def iter_fasta(path: Path) -> Iterator[tuple[str, str]]:
    header = None
    chunks: list[str] = []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if header is not None:
            yield header, "".join(chunks)


def load_species_fasta(path: Path) -> tuple[list[str], list[str]]:
    ids: list[str] = []
    seqs: list[str] = []
    seen: set[str] = set()
    duplicates = 0
    for protein_id, seq in iter_fasta(path):
        if protein_id in seen:
            duplicates += 1
            continue
        seen.add(protein_id)
        ids.append(protein_id)
        seqs.append(seq)
    if duplicates:
        logging.getLogger("fasta").warning("%s skipped %d duplicate ids", path.name, duplicates)
    return ids, seqs


def protein_length(seq: str) -> int:
    return len(seq.rstrip("*"))


def seq_hash(seq: str) -> str:
    body = seq.rstrip("*")
    return hashlib.md5(body.encode("ascii")).hexdigest()


def clean_sequence(seq: str) -> str:
    body = seq.upper().rstrip("*")
    out = []
    for char in body:
        if char in AA20:
            out.append(char)
        else:
            out.append("X")
    return "".join(out)


def n_replaced_residues(seq: str) -> int:
    body = seq.upper().rstrip("*")
    return sum(char not in AA20 for char in body)


def windows(length: int, size: int = 1022, stride: int = 511) -> list[tuple[int, int]]:
    if length <= 0:
        return []
    if length <= size:
        return [(0, length)]
    starts = list(range(0, length - size + 1, stride))
    last = length - size
    if starts[-1] != last:
        starts.append(last)
    return [(start, start + size) for start in starts]


def uniq(items: Iterable[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def parse_ids(value, pattern: re.Pattern[str]) -> list[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    text = str(value).strip()
    if text == "" or text.lower() in {"nan", "none", "-"}:
        return []
    return uniq(pattern.findall(text))


def parse_bool_series(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series.fillna(False)
    text = series.astype(str).str.strip().str.lower()
    return text.isin({"true", "1", "t", "yes", "y"})


def nonempty_member(value) -> bool:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return False
    text = str(value).strip()
    return text not in {"", "-", "nan", "none", "None", "NaN"}


def read_meta(path: Path, columns: list[str] | None = None) -> pd.DataFrame:
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    usecols = None
    if columns is not None:
        missing = [col for col in columns if col not in header]
        if missing:
            raise SystemExit(f"Meta table is missing columns: {missing}")
        usecols = columns
    frame = pd.read_csv(
        path,
        sep="\t",
        usecols=usecols,
        dtype=str,
        keep_default_na=False,
        na_values=[""],
    )
    return frame


def read_pfam_names(path: Path) -> dict[str, str]:
    frame = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["pfam_id", "name"],
        dtype=str,
    )
    return dict(zip(frame["pfam_id"], frame["name"]))


def read_term_list(path: Path) -> list[str]:
    if not path.exists():
        raise FileNotFoundError(path)
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def cosine(a: np.ndarray, b: np.ndarray) -> float:
    denom = float(np.linalg.norm(a) * np.linalg.norm(b))
    if denom == 0.0:
        return 0.0
    return float(np.dot(a, b) / denom)


def jaccard(left: set[str], right: set[str]) -> float:
    if not left and not right:
        return 1.0
    union = len(left | right)
    if union == 0:
        return 1.0
    return len(left & right) / union


def is_named_product(product: str | None, pattern: re.Pattern[str]) -> bool:
    if product is None:
        return False
    text = str(product).strip()
    if text == "" or text == "-" or text.lower() == "nan":
        return False
    return pattern.search(text) is None


def package_versions() -> dict[str, str]:
    import importlib.metadata as metadata

    names = [
        "torch",
        "fair-esm",
        "scikit-learn",
        "goatools",
        "numpy",
        "pandas",
        "pyarrow",
        "scipy",
        "matplotlib",
        "umap-learn",
        "faiss-cpu",
        "PyYAML",
    ]
    found = {}
    for name in names:
        try:
            found[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            found[name] = "not-installed"
    return found


def record_step(cfg: dict, step: str, payload: dict) -> None:
    path = cfg["paths"]["results"] / "step_records.json"
    current = read_json(path) if path.exists() else {}
    current[step] = payload
    write_json(path, current)


def load_hog_map(path: Path) -> dict[str, str]:
    """Map protein id -> HOG. First HOG wins if an id is repeated."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    skip = {"HOG", "OG", "Gene Tree Parent Clade"}
    species_cols = [col for col in frame.columns if col not in skip]
    mapping: dict[str, str] = {}
    duplicates = 0
    for hog, row in zip(frame["HOG"], frame[species_cols].itertuples(index=False, name=None)):
        for cell in row:
            if not cell:
                continue
            for token in str(cell).split(","):
                protein_id = token.strip()
                if not protein_id:
                    continue
                if protein_id in mapping:
                    duplicates += 1
                    continue
                mapping[protein_id] = str(hog)
    if duplicates:
        logging.getLogger("n0").warning("N0 contained %d repeated protein ids; kept the first HOG", duplicates)
    return mapping


def assert_hogs_disjoint(frames: dict[str, pd.Series]) -> None:
    sets = {name: set(series.astype(str)) for name, series in frames.items()}
    names = list(sets)
    for i, left in enumerate(names):
        for right in names[i + 1 :]:
            overlap = sets[left] & sets[right]
            if overlap:
                example = next(iter(overlap))
                raise AssertionError(
                    f"HOG overlap between {left} and {right}: {len(overlap)} (e.g. {example})"
                )
