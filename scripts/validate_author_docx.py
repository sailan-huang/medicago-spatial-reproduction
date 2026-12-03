from __future__ import annotations

import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[1]
DOCX = ROOT / "docs" / "author_reproduction_report_final.docx"
WORD_NS = {
    "w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
}
EXPECTED_IMAGES = 14


def validate_docx() -> None:
    if not DOCX.exists() or DOCX.stat().st_size < 500_000:
        raise AssertionError(f"DOCX missing or unexpectedly small: {DOCX}")
    with zipfile.ZipFile(DOCX) as archive:
        names = set(archive.namelist())
        required = {
            "[Content_Types].xml",
            "word/document.xml",
            "word/styles.xml",
            "word/_rels/document.xml.rels",
        }
        missing = required.difference(names)
        if missing:
            raise AssertionError(f"DOCX is missing package parts: {sorted(missing)}")
        xml_bytes = archive.read("word/document.xml")
        root = ElementTree.fromstring(xml_bytes)
        text = "".join(
            node.text or "" for node in root.findall(".//w:t", WORD_NS)
        )
        for required_text in (
            "苜蓿根瘤空间转录组",
            "作者代码导向的多阶段复现",
            "是否使用了论文提到的 GitHub 代码",
            "无法严格重跑的分析",
        ):
            if required_text not in text:
                raise AssertionError(f"Expected Chinese text missing: {required_text}")
        for marker in ("�", "锟斤拷", "Ã", "â€"):
            if marker in text:
                raise AssertionError(f"Possible mojibake marker found: {marker!r}")
        images = root.findall(".//a:blip", WORD_NS)
        if len(images) != EXPECTED_IMAGES:
            raise AssertionError(
                f"Expected {EXPECTED_IMAGES} embedded figures, found {len(images)}"
            )
        xml = xml_bytes.decode("utf-8")
        if not re.search(r'<w:pgSz[^>]+w:w="11906"[^>]+w:h="16838"', xml):
            raise AssertionError("DOCX page size is not explicitly A4.")
        media = [name for name in names if name.startswith("word/media/")]
        if len(media) != EXPECTED_IMAGES:
            raise AssertionError(
                f"Expected {EXPECTED_IMAGES} media files, found {len(media)}"
            )
    print(
        f"Author DOCX validated: {DOCX} "
        f"({DOCX.stat().st_size:,} bytes, {EXPECTED_IMAGES} figures)"
    )


if __name__ == "__main__":
    try:
        validate_docx()
    except Exception as error:
        print(f"DOCX validation failed: {error}", file=sys.stderr)
        raise
