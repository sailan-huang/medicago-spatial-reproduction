from __future__ import annotations

import hashlib
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DESTINATION = ROOT / "external" / "Legume_Spatial_Atlas"
REPOSITORY = "https://github.com/XiangSH111/Legume_Spatial_Atlas.git"
PINNED_COMMIT = "2bc183e224e9c981bcd6d0e90b002fc624155264"


def run(*args: str, cwd: Path | None = None) -> str:
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def fetch() -> Path:
    DESTINATION.parent.mkdir(parents=True, exist_ok=True)
    if DESTINATION.exists():
        head = run("git", "rev-parse", "HEAD", cwd=DESTINATION)
        if head == PINNED_COMMIT:
            return DESTINATION
        shutil.rmtree(DESTINATION)
    run("git", "clone", REPOSITORY, str(DESTINATION))
    run("git", "checkout", PINNED_COMMIT, cwd=DESTINATION)
    head = run("git", "rev-parse", "HEAD", cwd=DESTINATION)
    if head != PINNED_COMMIT:
        raise RuntimeError(f"Author repository commit mismatch: {head}")

    manifest = []
    for path in sorted((DESTINATION / "code").iterdir()):
        if path.is_file():
            manifest.append(
                f"{path.name}\t{path.stat().st_size}\t"
                f"{hashlib.sha256(path.read_bytes()).hexdigest()}"
            )
    destination = ROOT / "author_pipeline" / "results" / "tables"
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "author_code_manifest.tsv").write_text(
        "\n".join(manifest) + "\n",
        encoding="utf-8",
    )
    (destination / "author_code_commit.txt").write_text(
        head + "\n",
        encoding="ascii",
    )
    return DESTINATION


if __name__ == "__main__":
    try:
        print(fetch())
    except Exception as error:
        print(f"Could not fetch author code: {error}", file=sys.stderr)
        raise

