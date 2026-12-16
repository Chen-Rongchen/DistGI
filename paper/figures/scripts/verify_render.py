"""Verify rendered publication PDFs: page width, Arial embedding, and Cairo Tm x Tf text sizes."""
from __future__ import annotations

import math
import re
import subprocess
import sys
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURES = [
    ("final/fig1.pdf", "Fig. 1"),
    ("final/fig2.pdf", "Fig. 2"),
    ("final/fig3.pdf", "Fig. 3"),
    ("final/fig4.pdf", "Fig. 4"),
    ("supplementary/figS1.pdf", "Fig. S1"),
    ("supplementary/figS2.pdf", "Fig. S2"),
    ("supplementary/figS3.pdf", "Fig. S3"),
    ("supplementary/figS4.pdf", "Fig. S4"),
    ("supplementary/figS5.pdf", "Fig. S5"),
]
ALLOWED_FONTS = {"ArialMT", "Arial-BoldMT", "Arial-ItalicMT", "Arial-BoldItalicMT"}


def inspect_pdf(path: Path) -> dict[str, object]:
    data = path.read_bytes()
    sizes: list[float] = []
    for match in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
        raw = match.group(1)
        try:
            decoded = zlib.decompress(raw)
        except Exception:
            decoded = raw
        text = decoded.decode("latin1", errors="ignore")
        for block in re.finditer(r"BT\b(.*?)\bET", text, re.S):
            blk = block.group(1)
            tf = 1.0
            for tok in re.finditer(
                r"/[A-Za-z0-9_+-]+\s+([0-9.]+)\s+Tf|"
                r"([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+([-0-9.]+)\s+[-0-9.]+\s+[-0-9.]+\s+Tm",
                blk,
            ):
                if tok.group(1):
                    tf = float(tok.group(1))
                else:
                    _, _, c, d = map(float, tok.groups()[1:5])
                    sz = tf * math.hypot(c, d)
                    if sz > 0:
                        sizes.append(round(sz, 2))
    unique_sizes = sorted(set(sizes))
    fonts_out = subprocess.check_output(["pdffonts", str(path)], text=True).splitlines()[2:]
    font_names = sorted({line.split()[0].split("+")[-1] for line in fonts_out if line.strip()})
    info_out = subprocess.check_output(["pdfinfo", str(path)], text=True)
    m_size = re.search(r"Page size:\s*([0-9.]+)\s*x\s*([0-9.]+)\s*pts", info_out)
    assert m_size is not None, f"Could not parse page size for {path}"
    w_mm = float(m_size.group(1)) * 25.4 / 72.0
    h_mm = float(m_size.group(2)) * 25.4 / 72.0
    sub_min = min(unique_sizes)
    body_min = min(x for x in unique_sizes if x >= 7.5)
    tag_max = max(unique_sizes)
    return {
        "w_mm": w_mm,
        "h_mm": h_mm,
        "sub_min": sub_min,
        "body_min": body_min,
        "tag_max": tag_max,
        "fonts": font_names,
    }


def main() -> int:
    failed = 0
    for rel, label in FIGURES:
        pdf_path = ROOT / rel
        png_path = pdf_path.with_suffix(".png")
        if not pdf_path.exists() or not png_path.exists():
            print(f"[FAIL] {label}: missing {pdf_path} or {png_path}")
            failed += 1
            continue
        st = inspect_pdf(pdf_path)
        fonts = set(st["fonts"])  # type: ignore[arg-type]
        ok = (
            fonts <= ALLOWED_FONTS
            and "ArialMT" in fonts
            and "Arial-BoldMT" in fonts
            and abs(float(st["w_mm"]) - 180.0) < 0.5
            and float(st["body_min"]) >= 8.0
            and float(st["sub_min"]) >= 6.0
            and abs(float(st["tag_max"]) - 14.0) < 0.05
        )
        tag = "PASS" if ok else "FAIL"
        print(
            f"[{tag}] {label:7s} | {st['w_mm']:.0f}x{st['h_mm']:.0f} mm | "
            f"body>={st['body_min']:.2f} pt | sub>={st['sub_min']:.2f} pt | "
            f"tag={st['tag_max']:.1f} pt | fonts={', '.join(st['fonts'])}"
        )
        if not ok:
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
