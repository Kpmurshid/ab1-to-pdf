#!/usr/bin/env python3
"""
Usage:
    python ab1_to_pdf.py sample.ab1
    python ab1_to_pdf.py /run/folder/
    python ab1_to_pdf.py /run/folder/ --output ./reports/
    python ab1_to_pdf.py /run/folder/ --merge
    python ab1_to_pdf.py /run/folder/ --merge --output combined.pdf
    python ab1_to_pdf.py sample.ab1 --bases-per-row 80

Dependencies:
    pip install biopython reportlab pypdf Pillow
"""

from __future__ import annotations

import io
import os
import sys
import argparse
import math
from pathlib import Path
from datetime import datetime
from typing import Any

try:
    from Bio import SeqIO
except ImportError:
    sys.exit(
        "ERROR: biopython is required.\n"
        "  pip install biopython"
    )

try:
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.units import mm
    from reportlab.lib import colors
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_RIGHT
    from reportlab.platypus import (
        SimpleDocTemplate,
        Paragraph,
        Spacer,
        Table,
        TableStyle,
        HRFlowable,
        KeepTogether,
        Image,
    )
    from pypdf import PdfWriter, PdfReader
except ImportError:
    sys.exit(
        "ERROR: reportlab and pypdf are required.\n"
        "  pip install reportlab pypdf"
    )

try:
    from PIL import Image as PILImage, ImageDraw, ImageFont

    HAS_PIL = True
except ImportError:
    HAS_PIL = False
    print(
        "WARNING: Pillow is not installed – chromatogram panels will be skipped.\n"
        "  pip install Pillow\n"
    )


#  Constants

# Trace colours  (G=black  A=green  T=red  C=blue — standard ABI convention)
_TRACE_RGB: dict[str, tuple[int, int, int]] = {
    "G": (30, 30, 30),
    "A": (0, 170, 0),
    "T": (210, 0, 0),
    "C": (0, 0, 210),
    "N": (150, 150, 150),
}

# Base-call square colours
_SQ_RGB: dict[str, tuple[int, int, int]] = {
    "G": (60, 60, 60),
    "A": (0, 150, 0),
    "T": (190, 0, 0),
    "C": (0, 0, 190),
    "N": (120, 120, 120),
}

# ABI DATA tag numbers → bases
_DATA_CHANNEL: dict[int, str] = {9: "G", 10: "A", 11: "T", 12: "C"}

# ReportLab brand palette
_RL_BRAND = colors.HexColor("#1a2e4a")
_RL_GRAYB = colors.HexColor("#f7f7f7")
_RL_GRAYL = colors.HexColor("#cccccc")


#  AB1 parsing

def parse_ab1(path: str | Path) -> dict[str, Any] | None:

    try:
        record = SeqIO.read(path, "abi")
    except Exception as exc:
        print(f"  [WARN] Cannot parse '{path}': {exc}")
        return None

    raw = record.annotations.get("abif_raw", {})
    seq = str(record.seq)
    qual: list[int] = list(record.letter_annotations.get("phred_quality", []))

    # Tag helpers

    def tag(name: str) -> Any:
        """Return the raw tag value, or None if absent."""
        return raw.get(name)

    def dec(value: Any) -> str | None:
        """Decode a bytes/list-of-ints/string tag to a clean string."""
        if value is None:
            return None
        if isinstance(value, (bytes, bytearray)):
            s = value.decode("latin-1", errors="replace").strip()
        elif isinstance(value, (list, tuple)) and value and isinstance(value[0], int):
            s = bytes(value).decode("latin-1", errors="replace").strip()
        else:
            s = str(value).strip()
        return s or None

    def fmt_datetime(date_tag: Any, time_tag: Any = None) -> str | None:
        """Format ABI date + optional time tag into a readable string."""
        if date_tag is None:
            return None
        try:
            s = date_tag.strftime("%d %b %Y")
            return s + ("  " + time_tag.strftime("%H:%M:%S") if time_tag else "")
        except Exception:
            return str(date_tag)

    # Trace data 
    traces: dict[str, list[int]] = {}
    for num, base in _DATA_CHANNEL.items():
        raw_trace = tag(f"DATA{num}")
        if raw_trace:
            traces[base] = list(raw_trace)

    raw_ploc = tag("PLOC2") or tag("PLOC1")
    peak_locs: list[int] = list(raw_ploc) if raw_ploc else []

    # Signal-to-noise ratios
    snr_raw = tag("S/N%1")
    snr: dict[str, int] = {}
    if isinstance(snr_raw, (list, tuple)) and len(snr_raw) >= 4:
        snr = {b: int(round(v)) for b, v in zip(["G", "A", "T", "C"], snr_raw)}

    # Peak spacing 
    spacing_raw = tag("SPAC3") or tag("SPAC1")
    try:
        spacing: float | None = round(float(spacing_raw), 2) if spacing_raw is not None else None
    except (TypeError, ValueError):
        spacing = None

    # Clear range 
    clr_start = tag("CLRG1")
    clr_len = tag("CLRG2")
    if clr_start is not None and clr_len is not None:
        clear_range: str | None = (
            f"{clr_start} – {clr_start + clr_len - 1}  ({clr_len} bp)"
        )
    else:
        clear_range = None

    # Base composition
    bc = {b: seq.count(b) for b in "ATGCN"}
    total = max(len(seq), 1)

    # Quality statistics 
    avg_qual = q20 = q30 = q20pct = q30pct = None
    if qual:
        avg_qual = round(sum(qual) / len(qual), 1)
        q20 = sum(1 for q in qual if q >= 20)
        q30 = sum(1 for q in qual if q >= 30)
        q20pct = round(q20 / len(qual) * 100, 1)
        q30pct = round(q30 / len(qual) * 100, 1)

    return {
        # File (always present) 
        "file_path": str(path),
        "file_name": Path(path).name,
        # Sample / run info (from AB1 tags; None if absent)
        "sample_name": dec(tag("SMPL1")),
        "run_name": dec(tag("RunN1")) or dec(tag("RNAM1")),
        "well": dec(tag("TUBE1")),
        "container": dec(tag("CTID1")) or dec(tag("CTNM1")),
        "lane": tag("LANE1"),
        # Instrument info 
        "instrument": dec(tag("MCHN1")) or dec(tag("MODL1")) or dec(tag("HCFG3")),
        "dye": dec(tag("DySN1")) or dec(tag("DYES1")),
        "polymer": dec(tag("GTyp1")) or dec(tag("POLY1")),
        "mob_file": dec(tag("PDMF1")) or dec(tag("PDMF2")),
        "sw_version": dec(tag("SVER1")),
        "bc_version": dec(tag("SVER2")),
        # Timing 
        "run_start": fmt_datetime(tag("RUND1"), tag("RUNT1")),
        "run_stop": fmt_datetime(tag("RUND2"), tag("RUNT2")),
        # Comment
        "comment": dec(tag("CMNT1")),
        # Sequence
        "sequence": seq,
        "seq_length": len(seq),
        "clear_range": clear_range,
        "scans": tag("SCAN1"),
        "spacing": spacing,
        # Quality
        "snr": snr,
        "qual": qual,
        "avg_qual": avg_qual,
        "q20": q20,
        "q30": q30,
        "q20pct": q20pct,
        "q30pct": q30pct,
        # Composition
        "bc": bc,
        "gc_pct": round((bc["G"] + bc["C"]) / total * 100, 1),
        # Traces
        "traces": traces,
        "peak_locs": peak_locs,
    }


#  Chromatogram row renderer

def _smooth(data: list[float], window: int = 1) -> list[float]:
    out = list(data)
    n = len(data)
    for i in range(n):
        lo = max(0, i - window)
        hi = min(n, i + window + 1)
        out[i] = sum(data[lo:hi]) / (hi - lo)
    return out


def _load_font(size: int, bold: bool = False) -> "ImageFont.FreeTypeFont":
    
    candidates_bold = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
        "/usr/share/fonts/truetype/freefont/FreeSansBold.ttf",
    ]
    candidates_reg = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
        "/usr/share/fonts/truetype/freefont/FreeSans.ttf",
    ]
    for path in (candidates_bold if bold else candidates_reg):
        try:
            return ImageFont.truetype(path, size)
        except OSError:
            pass
    return ImageFont.load_default()


def render_chromatogram_row(
    traces: dict[str, list[int]],
    peak_locs: list[int],
    sequence: str,
    qual: list[int],
    b_start: int,
    b_end: int,
    width_px: int,
    scale: int = 3,
) -> "PILImage.Image | None":
    if not traces or b_start >= len(peak_locs):
        return None

    S = scale
    locs = peak_locs[b_start : min(b_end, len(peak_locs))]
    if not locs:
        return None

    # Determine scan range 
    avg_sp = (locs[-1] - locs[0]) / max(len(locs) - 1, 1) if len(locs) > 1 else 16
    max_scan = max(len(t) for t in traces.values())
    sc_st = max(0, locs[0] - int(avg_sp * 0.6))
    sc_en = min(max_scan, locs[-1] + int(avg_sp * 0.6))
    n_sc = sc_en - sc_st
    if n_sc <= 0:
        return None

    H_QVAL  =  8 * S
    H_SQ    = 12 * S
    H_TRACE = 95 * S
    H_XAXIS = 10 * S
    TOTAL_H = H_QVAL + H_SQ + H_TRACE + H_XAXIS
    PAD_L   =  5 * S
    PAD_R   =  5 * S
    plot_w  = width_px - PAD_L - PAD_R

    img  = PILImage.new("RGB", (width_px, TOTAL_H), (255, 255, 255))
    draw = ImageDraw.Draw(img)
    f_small = _load_font(6 * S, bold=False)
    f_base  = _load_font(8 * S, bold=True)

    def scan_x(si: int) -> int:
        """Convert a scan index to an x pixel coordinate."""
        frac = (si - sc_st) / max(n_sc - 1, 1)
        return int(PAD_L + frac * plot_w)

    y_qval  = 0
    y_sq    = H_QVAL
    y_trace = H_QVAL + H_SQ
    y_xaxis = H_QVAL + H_SQ + H_TRACE

    #1. Phred scores
    for pi in range(b_start, min(b_end, len(peak_locs), len(sequence))):
        if not qual or pi >= len(qual):
            break
        q = qual[pi]
        x_c = scan_x(peak_locs[pi])
        label = str(q)
        tw = len(label) * 4 * S
        colour = (180, 0, 0) if q < 20 else (180, 120, 0) if q < 30 else (0, 130, 0)
        draw.text((x_c - tw // 2, y_qval), label, fill=colour, font=f_small)

    # 2. Base-call squares
    for pi in range(b_start, min(b_end, len(peak_locs), len(sequence))):
        base = sequence[pi].upper()
        x_c = scan_x(peak_locs[pi])
        x_next = (
            scan_x(peak_locs[pi + 1]) if pi + 1 < len(peak_locs) else x_c + int(avg_sp * S * 0.9)
        )
        x_prev = (
            scan_x(peak_locs[pi - 1]) if pi - 1 >= b_start else x_c - int(avg_sp * S * 0.9)
        )
        half = max(3 * S, min(int((x_next - x_c) * 0.46), int((x_c - x_prev) * 0.46), 7 * S))
        q = qual[pi] if (qual and pi < len(qual)) else 30
        base_rgb = _SQ_RGB.get(base, _SQ_RGB["N"])

        if q < 13:
            draw.text((x_c - 4 * S, y_sq + S), base, fill=base_rgb, font=f_base)
        elif q < 20:
            draw.rectangle(
                [x_c - half, y_sq + S, x_c + half, y_sq + H_SQ - S],
                fill=(248, 248, 248), outline=(190, 190, 190), width=max(1, S // 2),
            )
            draw.text((x_c - 4 * S, y_sq + S), base, fill=base_rgb, font=f_base)
        elif q < 30:
            draw.rectangle(
                [x_c - half, y_sq + S, x_c + half, y_sq + H_SQ - S],
                fill=(200, 200, 200), outline=(160, 160, 160), width=max(1, S // 2),
            )
            draw.text((x_c - 4 * S, y_sq + S), base, fill=base_rgb, font=f_base)
        else:
            draw.rectangle(
                [x_c - half, y_sq + S, x_c + half, y_sq + H_SQ - S],
                fill=base_rgb, outline=base_rgb, width=max(1, S // 2),
            )
            draw.text((x_c - 4 * S, y_sq + S), base, fill=(255, 255, 255), font=f_base)

    #3. Trace area
    draw.rectangle([PAD_L, y_trace, PAD_L + plot_w, y_trace + H_TRACE], outline=(200, 200, 200), width=1)
    for frac in (0.25, 0.50, 0.75):
        yg = y_trace + H_TRACE - int(frac * H_TRACE)
        draw.line([(PAD_L, yg), (PAD_L + plot_w, yg)], fill=(220, 220, 220), width=1)

    windowed: dict[str, list[float]] = {
        base: _smooth(td[sc_st:sc_en], window=1)
        for base, td in traces.items()
    }
    all_values = [v for seg in windowed.values() for v in seg]
    max_val = max(all_values) if all_values else 1
    if max_val == 0:
        max_val = 1

    def trace_y(v: float) -> int:
        return y_trace + H_TRACE - int((v / max_val) * H_TRACE * 0.93) - int(0.03 * H_TRACE)

    for base in ("C", "T", "A", "G"):
        seg = windowed.get(base)
        if not seg:
            continue
        pts = [(scan_x(sc_st + i), trace_y(v)) for i, v in enumerate(seg)]
        if len(pts) > 1:
            draw.line(pts, fill=_TRACE_RGB[base], width=max(1, S))

    # Peak tick marks at the top edge of the trace panel
    for pi in range(b_start, min(b_end, len(peak_locs), len(sequence))):
        base = sequence[pi].upper()
        x = scan_x(peak_locs[pi])
        draw.line([(x, y_trace), (x, y_trace + 4 * S)], fill=_TRACE_RGB.get(base, _TRACE_RGB["N"]), width=max(1, S))

    #4. X-axis position numbers
    draw.rectangle([0, y_xaxis, width_px, y_xaxis + H_XAXIS], fill=(245, 245, 245))
    draw.line([(PAD_L, y_xaxis), (PAD_L + plot_w, y_xaxis)], fill=(180, 180, 180), width=1)
    for pi in range(b_start, min(b_end, len(peak_locs))):
        if (pi + 1) % 10 == 0:
            x = scan_x(peak_locs[pi])
            label = str(pi + 1)
            tw = len(label) * 4 * S
            draw.line([(x, y_xaxis), (x, y_xaxis + 3 * S)], fill=(100, 100, 100), width=max(1, S // 2))
            draw.text((x - tw // 2, y_xaxis + 3 * S), label, fill=(60, 60, 60), font=f_small)

    return img


def render_all_chromatogram_rows(
    data: dict[str, Any],
    content_width_pt: float,
    bases_per_row: int = 64,
) -> list[Image]:

    if not HAS_PIL or not data["traces"] or not data["peak_locs"]:
        return []

    SCALE = 3
    width_px = int(content_width_pt * SCALE)
    row_h_pt = 8 + 12 + 95 + 10  # H_QVAL + H_SQ + H_TRACE + H_XAXIS

    flowables: list[Image] = []
    n = len(data["sequence"])
    for r_start in range(0, n, bases_per_row):
        r_end = min(r_start + bases_per_row, n)
        pil_img = render_chromatogram_row(
            data["traces"],
            data["peak_locs"],
            data["sequence"],
            data["qual"],
            r_start,
            r_end,
            width_px,
            SCALE,
        )
        if pil_img is None:
            continue
        buf = io.BytesIO()
        pil_img.save(buf, "PNG")
        buf.seek(0)
        flowables.append(Image(buf, width=content_width_pt, height=row_h_pt))

    return flowables


#  ReportLab helpers

def _make_styles() -> dict[str, ParagraphStyle]:
    return {
        "title": ParagraphStyle(
            "title", fontSize=15, fontName="Helvetica-Bold",
            textColor=colors.white, leading=19,
        ),
        "sub": ParagraphStyle(
            "sub", fontSize=7, fontName="Helvetica",
            textColor=colors.HexColor("#bbddff"), alignment=TA_RIGHT,
        ),
        "section": ParagraphStyle(
            "section", fontSize=9, fontName="Helvetica-Bold",
            textColor=_RL_BRAND, spaceBefore=4, spaceAfter=2,
        ),
        "label": ParagraphStyle(
            "label", fontSize=7.5, fontName="Helvetica-Bold",
            textColor=colors.HexColor("#555555"),
        ),
        "value": ParagraphStyle(
            "value", fontSize=7.5, fontName="Helvetica", textColor=colors.black,
        ),
        "mono": ParagraphStyle(
            "mono", fontSize=6.5, fontName="Courier",
            textColor=colors.black, leading=9.5, wordWrap="CJK",
        ),
        "small": ParagraphStyle(
            "small", fontSize=6.5, fontName="Helvetica",
            textColor=colors.HexColor("#666666"),
        ),
        "footer": ParagraphStyle(
            "footer", fontSize=6, fontName="Helvetica",
            textColor=colors.HexColor("#888888"), alignment=TA_CENTER,
        ),
    }


def _hr(story: list, thickness: float = 0.4, space_before: float = 2, space_after: float = 4) -> None:
    """Append a horizontal rule with surrounding vertical space."""
    story.append(Spacer(1, space_before * mm))
    story.append(HRFlowable(width="100%", thickness=thickness, color=_RL_GRAYL))
    story.append(Spacer(1, space_after * mm))


def _kv_table(
    rows: list[tuple[str, str]],
    sl: dict[str, ParagraphStyle],
    label_width: float = 28 * mm,
    col_width: float | None = None,
) -> Table:
    """Build a two-column key/value table with alternating row shading."""
    value_width = (col_width or (A4[0] - 30 * mm)) - label_width
    data = [
        [
            Paragraph(str(k), sl["label"]),
            Paragraph(str(v) if v is not None else "N/A", sl["value"]),
        ]
        for k, v in rows
    ]
    t = Table(data, colWidths=[label_width, value_width])
    t.setStyle(
        TableStyle([
            ("VALIGN",        (0, 0), (-1, -1), "TOP"),
            ("ROWBACKGROUNDS",(0, 0), (-1, -1), [colors.white, _RL_GRAYB]),
            ("TOPPADDING",    (0, 0), (-1, -1), 2),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2),
            ("LEFTPADDING",   (0, 0), (-1, -1), 4),
            ("RIGHTPADDING",  (0, 0), (-1, -1), 4),
        ])
    )
    return t


def _quality_bar(qual: list[int], width_pt: float, height_pt: float = 16) -> Table | None:

    if not qual:
        return None
    
    step = max(1, len(qual) // 220)
    samples = qual[::step]
    bar_w = width_pt / len(samples)

    style_cmds = [
        ("TOPPADDING",    (0, 0), (-1, -1), 0),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 0),
        ("LEFTPADDING",   (0, 0), (-1, -1), 0),
        ("RIGHTPADDING",  (0, 0), (-1, -1), 0),
    ]
    for i, q in enumerate(samples):
        bg = (
            colors.HexColor("#27ae60") if q >= 30
            else colors.HexColor("#f39c12") if q >= 20
            else colors.HexColor("#e74c3c")
        )
        style_cmds.append(("BACKGROUND", (i, 0), (i, 0), bg))

    t = Table([[""] * len(samples)], colWidths=[bar_w] * len(samples), rowHeights=[height_pt])
    t.setStyle(TableStyle(style_cmds))
    return t


def _sequence_paragraphs(sequence: str, sl: dict[str, ParagraphStyle]) -> list[Paragraph]:

    BASE_COLOURS = {
        "G": "#000000",
        "A": "#00aa00",
        "T": "#cc0000",
        "C": "#0000cc",
        "N": "#888888",
    }
    paras: list[Paragraph] = []
    for i in range(0, len(sequence), 80):
        line = sequence[i : i + 80]
        lbl = f'<font name="Courier" size="6" color="#aaaaaa">{i + 1:>6}  </font>'
        body = "".join(
            f'<font color="{BASE_COLOURS.get(b.upper(), "#888888")}">{b}</font>'
            for b in line
        )
        paras.append(Paragraph(lbl + body, sl["mono"]))
    return paras


#  PDF builder

def build_pdf(data: dict[str, Any], out_path: str | Path, bases_per_row: int = 64) -> None:

    PAGE_W, PAGE_H = A4
    MARGIN = 15 * mm
    CONTENT_W = PAGE_W - 2 * MARGIN

    sample_label = data["sample_name"] or Path(data["file_name"]).stem
    doc = SimpleDocTemplate(
        str(out_path),
        pagesize=A4,
        leftMargin=MARGIN, rightMargin=MARGIN,
        topMargin=MARGIN, bottomMargin=15 * mm,
        title=f"Sanger Report – {sample_label}",
        author="ab1_to_pdf.py",
        subject="ABI Sanger Sequencing Report",
        creator="ab1_to_pdf.py",
    )

    sl = _make_styles()
    story: list = []

    # Header banner
    hdr = Table(
        [[
            Paragraph("Sanger Sequencing Report", sl["title"]),
            Paragraph(f'Generated: {datetime.now().strftime("%d %b %Y  %H:%M")}', sl["sub"]),
        ]],
        colWidths=[110 * mm, CONTENT_W - 110 * mm],
    )
    hdr.setStyle(TableStyle([
        ("BACKGROUND",    (0, 0), (-1, -1), _RL_BRAND),
        ("VALIGN",        (0, 0), (-1, -1), "MIDDLE"),
        ("TOPPADDING",    (0, 0), (-1, -1), 8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 8),
        ("LEFTPADDING",   (0, 0), (-1, -1), 10),
        ("RIGHTPADDING",  (0, 0), (-1, -1), 10),
    ]))
    story.append(hdr)
    story.append(Spacer(1, 3 * mm))

    # One-line summary
    summary_parts = [f"File: {data['file_name']}"]
    if data["sample_name"]:
        summary_parts.append(f"Sample: {data['sample_name']}")
    if data["lane"] is not None:
        summary_parts.append(f"Lane: {data['lane']}")
    if data["spacing"] is not None:
        summary_parts.append(f"Base spacing: {data['spacing']}")
    n_scans = data["scans"] or "?"
    summary_parts.append(f"{data['seq_length']} bases in {n_scans} scans")
    story.append(Paragraph("    ".join(summary_parts), sl["small"]))

    if data["snr"]:
        story.append(Paragraph(
            "    ".join(f"Signal {b}:{v}" for b, v in data["snr"].items()),
            sl["small"],
        ))
    _hr(story, space_before=3, space_after=3)

    #Two-column info block
    col_w = (CONTENT_W - 3 * mm) / 2

    def opt(label: str, value: Any) -> tuple[str, Any] | None:
        """Return a (label, value) row, or None if value is absent."""
        return (label, value) if value not in (None, "") else None

    meta_rows = [r for r in [
        opt("Sample Name",   data["sample_name"]),
        opt("Run Name",      data["run_name"]),
        opt("Well",          data["well"]),
        opt("Container",     data["container"]),
        opt("Lane",          data["lane"]),
        opt("Instrument",    data["instrument"]),
        opt("Dye Set",       data["dye"]),
        opt("Polymer",       data["polymer"]),
        opt("Run Start",     data["run_start"]),
        opt("Run End",       data["run_stop"]),
        opt("Mobility File", data["mob_file"]),
        opt("SW Version",    data["sw_version"]),
        opt("Basecaller",    data["bc_version"]),
        opt("Comment",       data["comment"]),
    ] if r is not None]

    bc = data["bc"]
    stat_rows: list[tuple[str, str]] = [
        ("Total Bases",  f"{data['seq_length']} bp"),
        ("Total Scans",  str(data["scans"]) if data["scans"] else "—"),
        ("Peak Spacing", f"{data['spacing']} px" if data["spacing"] is not None else "—"),
        ("GC Content",   f"{data['gc_pct']} %"),
    ]
    if data["avg_qual"] is not None:
        stat_rows += [
            ("Avg Phred",  str(data["avg_qual"])),
            ("Q20 Bases",  f"{data['q20']}  ({data['q20pct']} %)"),
            ("Q30 Bases",  f"{data['q30']}  ({data['q30pct']} %)"),
        ]
    if data["snr"]:
        stat_rows.append(
            ("Signal (G/A/T/C)", "  ".join(f"{b}:{v}" for b, v in data["snr"].items()))
        )
    stat_rows.append(("Base Counts", f"A:{bc['A']}  T:{bc['T']}  G:{bc['G']}  C:{bc['C']}  N:{bc['N']}"))
    if data["clear_range"]:
        stat_rows.append(("Clear Range", data["clear_range"]))

    meta_tbl  = _kv_table(meta_rows,  sl, col_width=col_w) if meta_rows else Spacer(1, 1 * mm)
    stats_tbl = _kv_table(stat_rows, sl, col_width=col_w)

    two_col = Table([[meta_tbl, stats_tbl]], colWidths=[col_w, col_w])
    two_col.setStyle(TableStyle([
        ("VALIGN",      (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 0),
        ("RIGHTPADDING",(0, 0), (-1, -1), 3),
    ]))
    story.append(two_col)

    # Quality bar
    if data["qual"]:
        _hr(story, space_before=4, space_after=2)
        story.append(Paragraph("Quality Score Profile", sl["section"]))
        story.append(Paragraph(
            '<font color="#27ae60">■</font> Q ≥ 30  '
            '<font color="#f39c12">■</font> Q 20–29  '
            '<font color="#e74c3c">■</font> Q &lt; 20',
            sl["small"],
        ))
        story.append(Spacer(1, 2 * mm))
        qbar = _quality_bar(data["qual"], CONTENT_W, 16)
        if qbar:
            story.append(qbar)

    # Chromatogram
    _hr(story, space_before=5, space_after=2)
    story.append(Paragraph("Chromatogram", sl["section"]))

    if not HAS_PIL:
        story.append(Paragraph(
            "Install Pillow to enable chromatogram rendering:  pip install Pillow",
            sl["small"],
        ))
    elif not data["traces"]:
        story.append(Paragraph(
            "No trace data (DATA9–12 tags) found in this AB1 file.",
            sl["small"],
        ))
    else:
        story.append(Paragraph(
            '<font color="#000000"><b>■ G  </b></font>'
            '<font color="#00aa00"><b>■ A  </b></font>'
            '<font color="#cc0000"><b>■ T  </b></font>'
            '<font color="#0000cc"><b>■ C</b></font>',
            sl["small"],
        ))
        story.append(Spacer(1, 2 * mm))
        chrom_rows = render_all_chromatogram_rows(data, CONTENT_W, bases_per_row)
        for row_img in chrom_rows:
            story.append(row_img)
            story.append(Spacer(1, 0.8 * mm))

    # Called sequence
    _hr(story, space_before=5, space_after=2)
    story.append(Paragraph(f"Called Sequence  ({data['seq_length']} bases)", sl["section"]))
    story.append(Spacer(1, 1 * mm))
    seq_paras = _sequence_paragraphs(data["sequence"], sl)
    for i in range(0, len(seq_paras), 8):
        story.append(KeepTogether(seq_paras[i : i + 8]))

    # Footer
    story.append(Spacer(1, 5 * mm))
    story.append(HRFlowable(width="100%", thickness=0.3, color=_RL_GRAYL))
    story.append(Spacer(1, 1.5 * mm))
    story.append(Paragraph(
        f"ab1_to_pdf.py  •  {data['file_name']}  •  "
        f"{datetime.now().strftime('%d %b %Y  %H:%M')}",
        sl["footer"],
    ))

    doc.build(story)
    print(f"  ✓  {out_path}")


#  File discovery

def find_ab1_files(source: str | Path) -> list[str]:
    """
    Return a sorted list of .ab1 file paths found at *source*.

    *source* may be a single .ab1 file or a directory (searched recursively).
    """
    p = Path(source)
    if p.is_file() and p.suffix.lower() == ".ab1":
        return [str(p)]
    if p.is_dir():
        return sorted(str(f) for f in p.rglob("*.ab1"))
    return []


#  CLI

def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ab1_to_pdf",
        description=(
            "Convert ABI Sanger .ab1 files to ABI-style PDF reports.\n\n"
            "Examples:\n"
            "  ab1_to_pdf sample.ab1\n"
            "  ab1_to_pdf /run/folder/\n"
            "  ab1_to_pdf /run/folder/ --output ./reports/\n"
            "  ab1_to_pdf /run/folder/ --merge --output combined.pdf\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "source",
        metavar="SOURCE",
        help="Path to a single .ab1 file or a directory containing .ab1 files.",
    )
    parser.add_argument(
        "--output", "-o",
        metavar="PATH",
        default=None,
        help=(
            "Output directory for individual PDFs, or output file path when "
            "--merge is used.  Defaults to the directory of SOURCE."
        ),
    )
    parser.add_argument(
        "--merge", "-m",
        action="store_true",
        help="Merge all individual PDFs into a single file.",
    )
    parser.add_argument(
        "--bases-per-row", "-b",
        type=int,
        default=64,
        metavar="N",
        help="Number of bases per chromatogram row (default: 64).",
    )
    return parser


def main(argv: list[str] | None = None) -> None:
    parser = _build_parser()
    args = parser.parse_args(argv)

    files = find_ab1_files(args.source)
    if not files:
        parser.error(f"No .ab1 files found at: {args.source}")

    print(f"\nFound {len(files)} AB1 file(s)\n")

    src_p = Path(args.source)
    src_dir = src_p if src_p.is_dir() else src_p.parent

    if args.merge:
        merge_path = Path(args.output) if args.output else src_dir / "merged_report.pdf"
        out_dir = merge_path.parent
    else:
        out_dir = Path(args.output) if args.output else src_dir

    out_dir.mkdir(parents=True, exist_ok=True)

    generated_pdfs: list[str] = []
    for ab1_path in files:
        print(f"Processing: {Path(ab1_path).name}")
        data = parse_ab1(ab1_path)
        if data is None:
            continue
        suffix = "_tmp.pdf" if args.merge else ".pdf"
        pdf_path = str(out_dir / (Path(ab1_path).stem + suffix))
        build_pdf(data, pdf_path, bases_per_row=args.bases_per_row)
        generated_pdfs.append(pdf_path)

    if not generated_pdfs:
        sys.exit("No reports were generated.")

    if args.merge:
        print(f"\nMerging {len(generated_pdfs)} PDF(s) → {merge_path}")
        writer = PdfWriter()
        for pdf in generated_pdfs:
            for page in PdfReader(pdf).pages:
                writer.add_page(page)
        with open(merge_path, "wb") as fh:
            writer.write(fh)
        # Clean up individual temp PDFs
        for pdf in generated_pdfs:
            if "_tmp.pdf" in pdf:
                os.remove(pdf)
        print(f"  ✓  {merge_path}")
    else:
        print(f"\nDone – {len(generated_pdfs)} report(s) written to: {out_dir}")


if __name__ == "__main__":
    main()
