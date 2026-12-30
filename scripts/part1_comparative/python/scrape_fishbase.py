#!/usr/bin/env python3
"""
FishBase scraper — 21 tur icin ekolojik metadata.

KENDI PC'NDE CALISTIR (HPC'de internet yok).

Cikti: species_metadata_enriched.tsv
    Mevcut species_metadata.tsv'ye sunlari ekler:
        - habitat_fishbase     (marine/freshwater/brackish)
        - climate_zone         (tropical/temperate/subtropical/polar/boreal)
        - depth_min_m, depth_max_m
        - migration            (oceanodromous/anadromous/catadromous/...)
        - trophic_level        (sayisal, FishBase'den)
        - max_length_cm
        - body_shape_fishbase  (varsa, fishbase tag'inden)
        - source_url           (verify icin)
        - scrape_status        (OK/PARTIAL/FAIL — kendi verify'in icin)

Kullanim:
    pip install requests beautifulsoup4 lxml pandas
    python scrape_fishbase.py species_metadata.tsv

Notlar:
    - FishBase HTML yapisi degisebilir → boş kolon görürsen verify et
    - 2 sn aralikla istek (rate-limit, FishBase sunucusunu zorlamamak icin)
    - Bulunamayan tur icin scrape_status=FAIL
"""

from __future__ import annotations
import sys
import re
import time
import json
from pathlib import Path
from urllib.parse import quote
import requests
from bs4 import BeautifulSoup
import pandas as pd


SLEEP_BETWEEN = 2.0
TIMEOUT       = 30
HEADERS = {
    "User-Agent": "Mozilla/5.0 (academic research scraper; teleost comparative genomics)"
}

# --- Yardimci regex'ler ---
TROPHIC_RE = re.compile(r"Trophic[ \xa0]Level[^0-9]*(\d+\.\d+)", re.I)
DEPTH_RE   = re.compile(r"depth range\s*(\d+)\s*-?\s*(\d+)?\s*m", re.I)
MAX_LEN_RE = re.compile(r"Max length\s*[:\-]?\s*(\d+\.?\d*)\s*cm", re.I)


def build_url(scientific_name: str) -> str:
    """Thunnus thynnus → https://www.fishbase.se/summary/Thunnus-thynnus.html"""
    parts = scientific_name.strip().split()
    if len(parts) < 2:
        return ""
    genus, species = parts[0], parts[1]
    return f"https://www.fishbase.se/summary/{quote(genus)}-{quote(species)}.html"


def fetch(url: str) -> str | None:
    try:
        r = requests.get(url, headers=HEADERS, timeout=TIMEOUT)
        if r.status_code != 200:
            return None
        return r.text
    except Exception as e:
        print(f"   FETCH ERR: {e}")
        return None


def parse_environment(text: str) -> dict:
    """'Environment / Climate / Range' bolumunden veri cek."""
    out = {}
    text_lower = text.lower()

    # Habitat
    if "marine; brackish" in text_lower or "marine, brackish" in text_lower:
        out["habitat_fishbase"] = "marine_brackish"
    elif "freshwater; brackish" in text_lower or "freshwater, brackish" in text_lower:
        out["habitat_fishbase"] = "freshwater_brackish"
    elif "marine" in text_lower and "freshwater" not in text_lower[:500]:
        out["habitat_fishbase"] = "marine"
    elif "freshwater" in text_lower and "marine" not in text_lower[:500]:
        out["habitat_fishbase"] = "freshwater"
    elif "brackish" in text_lower:
        out["habitat_fishbase"] = "brackish"

    # Climate zone
    for kw in ["tropical", "subtropical", "temperate", "polar", "boreal", "deep-water"]:
        if kw in text_lower[:1500]:
            out["climate_zone"] = kw
            break

    # Migration
    for w in ["oceanodromous", "anadromous", "catadromous",
              "amphidromous", "potamodromous", "non-migratory"]:
        if w in text_lower[:1500]:
            out["migration"] = w
            break

    return out


def parse_trophic(text: str) -> dict:
    out = {}
    m = TROPHIC_RE.search(text)
    if m:
        out["trophic_level"] = float(m.group(1))
    return out


def parse_depth(text: str) -> dict:
    out = {}
    m = DEPTH_RE.search(text)
    if m:
        out["depth_min_m"] = int(m.group(1))
        if m.group(2):
            out["depth_max_m"] = int(m.group(2))
    return out


def parse_max_length(text: str) -> dict:
    out = {}
    m = MAX_LEN_RE.search(text)
    if m:
        out["max_length_cm"] = float(m.group(1))
    return out


def parse_body_shape(soup: BeautifulSoup) -> dict:
    """FishBase'in 'Body shape' tagini yakala (varsa)."""
    out = {}
    # body shape: <span> ... Body shape: fusiform/normal ...
    text = soup.get_text(" ", strip=True)
    for shape in ["fusiform", "elongated", "compressed", "depressed",
                  "globular", "eel-like", "ribbon-like"]:
        if f"Body shape: {shape}" in text or f"body shape, {shape}" in text.lower():
            out["body_shape_fishbase"] = shape
            return out
    return out


def scrape_species(scientific_name: str) -> dict:
    """21 turden biri icin tek bir scrape — tum data."""
    url = build_url(scientific_name)
    if not url:
        return {"scrape_status": "FAIL_NO_NAME", "source_url": ""}

    html = fetch(url)
    if html is None:
        return {"scrape_status": "FAIL_404", "source_url": url}

    soup = BeautifulSoup(html, "lxml")
    # Tum gorunur metni cikar
    full_text = soup.get_text(" ", strip=True)

    data = {"source_url": url}
    data.update(parse_environment(full_text))
    data.update(parse_trophic(full_text))
    data.update(parse_depth(full_text))
    data.update(parse_max_length(full_text))
    data.update(parse_body_shape(soup))

    # Status
    n_filled = sum(1 for k in ["habitat_fishbase", "climate_zone",
                                "trophic_level", "depth_min_m"]
                   if k in data and data[k] is not None)
    if n_filled >= 3:
        data["scrape_status"] = "OK"
    elif n_filled >= 1:
        data["scrape_status"] = "PARTIAL"
    else:
        data["scrape_status"] = "FAIL_PARSE"

    return data


def main():
    if len(sys.argv) < 2:
        print("Kullanim: python scrape_fishbase.py species_metadata.tsv")
        sys.exit(1)

    in_path  = Path(sys.argv[1])
    out_path = in_path.with_name("species_metadata_enriched.tsv")
    cache_path = in_path.with_name("fishbase_cache.json")

    df = pd.read_csv(in_path, sep="\t")
    print(f"Yuklendi: {len(df)} tur", flush=True)

    # Cache (yeniden calistirma optimizasyonu)
    cache = {}
    if cache_path.exists():
        cache = json.loads(cache_path.read_text())
        print(f"Cache: {len(cache)} kayit", flush=True)

    # Yeni kolonlar
    new_cols = ["habitat_fishbase","climate_zone","migration",
                "trophic_level","depth_min_m","depth_max_m",
                "max_length_cm","body_shape_fishbase",
                "source_url","scrape_status"]
    for c in new_cols:
        if c not in df.columns:
            df[c] = None

    for i, row in df.iterrows():
        sci = row["scientific_name"]
        if sci in cache:
            data = cache[sci]
            print(f"[{i+1:2d}/{len(df)}] {sci:35s}  CACHE", flush=True)
        else:
            print(f"[{i+1:2d}/{len(df)}] {sci:35s}  fetching...",
                  flush=True, end=" ")
            data = scrape_species(sci)
            print(f"-> {data.get('scrape_status', '?')}", flush=True)
            cache[sci] = data
            cache_path.write_text(json.dumps(cache, indent=2))
            time.sleep(SLEEP_BETWEEN)

        for k, v in data.items():
            if k in df.columns and v is not None:
                df.at[i, k] = v

    df.to_csv(out_path, sep="\t", index=False)
    print(f"\nYazildi: {out_path}")
    print(f"\nStatus dagilimi:")
    print(df["scrape_status"].value_counts().to_string())
    print(f"\nFAIL veya PARTIAL olanlari MANUEL verify et:")
    bad = df[df["scrape_status"] != "OK"][
        ["species","scientific_name","scrape_status","source_url"]
    ]
    if len(bad):
        print(bad.to_string(index=False))


if __name__ == "__main__":
    main()
