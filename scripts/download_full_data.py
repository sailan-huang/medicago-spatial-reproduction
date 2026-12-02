from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
DESTINATION = ROOT / "data" / "full_nodule"
BASE_URL = "https://ftp.cngb.org/pub/SciRAID/stomics/STDS0000401"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(name: str) -> Path:
    DESTINATION.mkdir(parents=True, exist_ok=True)
    destination = DESTINATION / f"{name}.h5ad"
    if destination.exists() and destination.stat().st_size > 0:
        return destination
    temporary = destination.with_suffix(".h5ad.part")
    with requests.get(
        f"{BASE_URL}/{name}.h5ad",
        stream=True,
        timeout=(30, 180),
        headers={"User-Agent": "medicago-author-reproduction/1.0"},
    ) as response:
        response.raise_for_status()
        with temporary.open("wb") as handle:
            for chunk in response.iter_content(1024 * 1024):
                if chunk:
                    handle.write(chunk)
    temporary.replace(destination)
    return destination


def main() -> int:
    import pandas as pd

    manifest = pd.read_csv(ROOT / "config" / "full_samples.csv")
    for sample in manifest["sample"]:
        path = download(str(sample))
        print(f"{path.name}\t{path.stat().st_size}\t{sha256(path)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

