"""Generate non-overwriting beam diagrams and an A4 analysis report."""

from datetime import datetime
from io import BytesIO
from pathlib import Path
import re
import struct
from xml.sax.saxutils import escape

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    Image,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)


PROJECT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = PROJECT_DIR / "output"
DIAGRAM_DIR = OUTPUT_DIR / "diagrams"
NAVY = colors.HexColor("#18324F")
BLUE = colors.HexColor("#2878A5")
PALE_BLUE = colors.HexColor("#EAF2F8")
GRID = colors.HexColor("#D7E0E8")
TEXT = colors.HexColor("#24313D")


def create_output_directories():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    DIAGRAM_DIR.mkdir(parents=True, exist_ok=True)
    return OUTPUT_DIR, DIAGRAM_DIR


def _diagram_paths(serial, span):
    serial_text = f"{serial:02d}"
    span_text = f"{span:g}m"
    return {
        "loading": DIAGRAM_DIR / f"{serial_text}LD{span_text}.png",
        "sfd": DIAGRAM_DIR / f"{serial_text}SFD{span_text}.png",
        "bmd": DIAGRAM_DIR / f"{serial_text}BMD{span_text}.png",
        "afd": DIAGRAM_DIR / f"{serial_text}AFD{span_text}.png",
        "elastic": DIAGRAM_DIR / f"{serial_text}ElasticCurve{span_text}.png",
    }


def get_next_serial_number(span):
    output_dir, diagram_dir = create_output_directories()
    existing = []
    report_pattern = re.compile(r"^(\d+)_Beam_Analysis_Report\.pdf$")
    diagram_pattern = re.compile(
        r"^(\d+)(?:LD|SFD|BMD|AFD|ElasticCurve).*\.png$", re.IGNORECASE
    )
    for path in output_dir.iterdir():
        match = report_pattern.match(path.name)
        if match:
            existing.append(int(match.group(1)))
    for path in diagram_dir.iterdir():
        match = diagram_pattern.match(path.name)
        if match:
            existing.append(int(match.group(1)))

    serial = max(existing, default=0) + 1
    while True:
        pdf_path = output_dir / f"{serial:02d}_Beam_Analysis_Report.pdf"
        diagram_paths = _diagram_paths(serial, span)
        if not pdf_path.exists() and not any(p.exists() for p in diagram_paths.values()):
            return serial, pdf_path, diagram_paths
        serial += 1


def _styles():
    base = getSampleStyleSheet()
    base.add(ParagraphStyle(
        name="ReportTitle",
        parent=base["Title"],
        fontName="Helvetica-Bold",
        fontSize=26,
        leading=32,
        textColor=NAVY,
        alignment=TA_CENTER,
        spaceAfter=12,
    ))
    base.add(ParagraphStyle(
        name="ReportSubtitle",
        parent=base["Normal"],
        fontSize=13,
        leading=18,
        textColor=BLUE,
        alignment=TA_CENTER,
        spaceAfter=16,
    ))
    base.add(ParagraphStyle(
        name="SectionHeading",
        parent=base["Heading1"],
        fontName="Helvetica-Bold",
        fontSize=15,
        leading=19,
        textColor=NAVY,
        spaceBefore=8,
        spaceAfter=8,
        keepWithNext=True,
    ))
    base.add(ParagraphStyle(
        name="SubHeading",
        parent=base["Heading2"],
        fontName="Helvetica-Bold",
        fontSize=11,
        leading=14,
        textColor=BLUE,
        spaceBefore=8,
        spaceAfter=5,
        keepWithNext=True,
    ))
    base.add(ParagraphStyle(
        name="ReportBody",
        parent=base["BodyText"],
        fontName="Helvetica",
        fontSize=9,
        leading=13,
        textColor=TEXT,
        spaceAfter=5,
    ))
    base.add(ParagraphStyle(
        name="TableCell",
        parent=base["BodyText"],
        fontName="Helvetica",
        fontSize=8,
        leading=10,
        textColor=TEXT,
    ))
    base.add(ParagraphStyle(
        name="TableHeader",
        parent=base["BodyText"],
        fontName="Helvetica-Bold",
        fontSize=8,
        leading=10,
        textColor=colors.white,
    ))
    base.add(ParagraphStyle(
        name="Equation",
        parent=base["Code"],
        fontName="Courier",
        fontSize=7.5,
        leading=11,
        textColor=TEXT,
        leftIndent=6,
        rightIndent=6,
        spaceAfter=5,
        splitLongWords=1,
    ))
    base.add(ParagraphStyle(
        name="FigureCaption",
        parent=base["Normal"],
        fontSize=9,
        leading=13,
        alignment=TA_CENTER,
        textColor=TEXT,
        spaceBefore=8,
    ))
    base.add(ParagraphStyle(
        name="CoverInfo",
        parent=base["Normal"],
        fontSize=11,
        leading=19,
        alignment=TA_CENTER,
        textColor=TEXT,
    ))
    return base


def _table(rows, styles, col_widths=None):
    if not rows:
        rows = [["No data"]]
    formatted = []
    for row_index, row in enumerate(rows):
        style = styles["TableHeader"] if row_index == 0 else styles["TableCell"]
        formatted.append([
            cell if isinstance(cell, Paragraph) else Paragraph(escape(str(cell)), style)
            for cell in row
        ])
    table = Table(formatted, colWidths=col_widths, repeatRows=1, hAlign="LEFT")
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), NAVY),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.45, GRID),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 6),
        ("RIGHTPADDING", (0, 0), (-1, -1), 6),
        ("TOPPADDING", (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, PALE_BLUE]),
    ]))
    return table


def _support_name(beam):
    if beam.support == "simple":
        return "Simply Supported"
    side = "left" if beam.support == "cantilever_left" else "right"
    return f"Cantilever (fixed {side})"


def _load_rows(beam):
    rows = [["Load Type", "Magnitude / Intensity", "Position / Range", "Unit"]]
    for value, pos in beam.point:
        rows.append(["Point load", f"{value:g}", f"x = {pos:g} m", "kN"])
    for w1, w2, a, b in beam.dist:
        kind = "UDL" if w1 == w2 else "UVL"
        magnitude = f"{w1:g}" if kind == "UDL" else f"{w1:g} to {w2:g}"
        rows.append([kind, magnitude, f"{a:g} to {b:g} m", "kN/m"])
    for value, pos in beam.couples:
        direction = "clockwise" if value >= 0 else "counterclockwise"
        rows.append(["Applied moment", f"{value:g} ({direction})", f"x = {pos:g} m", "kN.m"])
    for value, pos in beam.axial:
        direction = "right" if value >= 0 else "left"
        rows.append(["Axial load", f"{value:g} ({direction})", f"x = {pos:g} m", "kN"])
    if not beam.axial:
        rows.append(["Axial load", "None applied", "-", "kN"])
    if len(rows) == 1:
        rows.append(["No applied loads", "None", "-", "-"])
    return rows


def _reaction_rows(beam):
    rows = [["Support", "Position", "Reaction Type", "Value", "Unit"]]
    pattern = re.compile(r"^(Ry|Rx|M)\s+@x=([^\s]+)\s+\(([^)]+)\)")
    for label, value in beam.reactions.items():
        match = pattern.match(label)
        if match:
            kind, position, support = match.groups()
        else:
            kind, position, support = label, "-", "-"
        unit = "kN.m" if kind == "M" else "kN"
        rows.append([support.title(), f"{position} m", kind, f"{value:.4f}", unit])
    return rows


def _critical_position(a, b):
    return f"x = {a:.4f} m" if a == b else f"x = {a:.4f} to {b:.4f} m"


def _critical_rows(beam):
    shear = [["Position", "Bending Moment", "Classification"]]
    shear.extend([
        [_critical_position(a, b), f"{moment:.4f} kN.m", tag]
        for a, b, moment, tag in beam.zeroV
    ])
    moment = [["Position", "Shear Force", "Classification"]]
    moment.extend([
        [_critical_position(a, b), f"{force:.4f} kN", tag]
        for a, b, force, tag in beam.zeroM
    ])
    slope = [["Position", "Deflection"]]
    slope.extend([
        [_critical_position(a, b), f"{deflection * 1000:.4f} mm"]
        for a, b, deflection in beam.zeroTheta
    ])
    return shear, moment, slope


def _annotate_extreme(ax, x, values, index, label, color, offset):
    ax.scatter([x[index]], [values[index]], color=color, s=24, zorder=5)
    ax.annotate(
        f"{label}: {values[index]:.4g}\n@ {x[index]:.3f} m",
        (x[index], values[index]),
        xytext=(8, offset),
        textcoords="offset points",
        fontsize=8,
        color=color,
        bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": color, "alpha": 0.9},
    )


def _finish_plot(fig, path, show):
    fig.tight_layout()
    buffer = BytesIO()
    fig.savefig(buffer, format="png", dpi=300, bbox_inches="tight", facecolor="white")
    path.write_bytes(buffer.getvalue())
    if show:
        plt.show()
    plt.close(fig)


def _plot_force_diagram(beam, path, attr, title, ylabel, color, show,
                        zero_points=(), invert=False):
    x = beam.x
    values = getattr(beam, attr)
    fig, ax = plt.subplots(figsize=(10.5, 4.2), facecolor="white")
    ax.plot(x, values, color=color, linewidth=1.8, label=title)
    ax.fill_between(x, values, 0, where=values >= 0, color=color, alpha=0.2)
    ax.fill_between(x, values, 0, where=values <= 0, color="#D9534F", alpha=0.18)
    ax.axhline(0, color="#263238", linewidth=0.9)
    ax.set_xlim(0, beam.L)
    ax.set_xlabel("Position x (m)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=14, fontweight="bold", color="#18324F")
    ax.grid(True, color="#DCE3E8", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)

    maximum = int(np.argmax(values))
    minimum = int(np.argmin(values))
    _annotate_extreme(ax, x, values, maximum, "Max", "#176B87", 12)
    if minimum != maximum:
        _annotate_extreme(ax, x, values, minimum, "Min", "#B53A3A", -34)
    elif abs(values[maximum]) <= 1e-12:
        ax.text(0.5, 0.8, "No applied axial load; N(x) = 0 kN",
                transform=ax.transAxes, ha="center", color="#176B87")

    zero_label = ylabel.split(" (")[0].split()[-1]
    for point_index, point in enumerate(zero_points):
        a, b = point[:2]
        position = (a + b) / 2
        ax.axvline(position, color="#8A5AA5", linestyle=":", linewidth=0.9)
        ax.scatter([position], [0], color="#8A5AA5", s=22, zorder=5)
        if point_index < 6:
            ax.annotate(
                f"{zero_label}=0 @ {position:.3f} m",
                (position, 0),
                xytext=(5, 9 + (point_index % 2) * 13),
                textcoords="offset points",
                fontsize=7,
                color="#68417F",
            )
    if invert:
        ax.invert_yaxis()
    _finish_plot(fig, path, show)


def _plot_elastic_curve(beam, path, show):
    x = beam.x
    actual_mm = beam.y * 1000
    minimum = int(np.argmin(actual_mm))
    maximum = int(np.argmax(actual_mm))
    max_abs = max(abs(actual_mm[minimum]), abs(actual_mm[maximum]))
    target_height_mm = max(2.0, beam.L * 80.0)
    scale = max(1.0, target_height_mm / max_abs) if max_abs > 1e-12 else 1.0
    shown_mm = actual_mm * scale

    fig, ax = plt.subplots(figsize=(10.5, 4.2), facecolor="white")
    ax.axhline(0, color="#455A64", linestyle="--", linewidth=1.0,
               label="Undeformed beam")
    ax.plot(x, shown_mm, color="#7251A2", linewidth=2.2,
            label=f"Elastic curve (magnified x{scale:.3g})")
    ax.fill_between(x, shown_mm, 0, color="#7251A2", alpha=0.14)
    if beam.support == "simple":
        ax.plot([beam.xa, beam.xb], [0, 0], "^", color="#263238", markersize=9,
                label="Supports")
    else:
        fixed_x = 0.0 if beam.support == "cantilever_left" else beam.L
        ax.axvline(fixed_x, color="#263238", linewidth=4, label="Fixed support")
    if actual_mm[minimum] < 0:
        ax.scatter([x[minimum]], [shown_mm[minimum]], color="#C0392B", zorder=5)
        ax.annotate(
            f"Max downward: {actual_mm[minimum]:.5f} mm\n"
            f"@ x = {x[minimum]:.3f} m",
            (x[minimum], shown_mm[minimum]),
            xytext=(9, 10),
            textcoords="offset points",
            fontsize=8,
            bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": "#C0392B"},
        )
    if actual_mm[maximum] > 0:
        ax.scatter([x[maximum]], [shown_mm[maximum]], color="#176B87", zorder=5)
        ax.annotate(
            f"Max upward: {actual_mm[maximum]:.5f} mm\n"
            f"@ x = {x[maximum]:.3f} m",
            (x[maximum], shown_mm[maximum]),
            xytext=(9, -34),
            textcoords="offset points",
            fontsize=8,
            bbox={"boxstyle": "round,pad=0.25", "fc": "white", "ec": "#176B87"},
        )
    if max_abs <= 1e-12:
        ax.text(0.5, 0.8, "No deflection", transform=ax.transAxes, ha="center")
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value / scale:.4g}"))
    ax.set_xlim(0, beam.L)
    ax.set_xlabel("Position x (m)")
    ax.set_ylabel("Deflection (mm; ticks show actual values)")
    ax.set_title("Elastic Curve", fontsize=14, fontweight="bold", color="#18324F")
    ax.grid(True, color="#DCE3E8", linewidth=0.7, alpha=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="best", frameon=True)
    _finish_plot(fig, path, show)


def _make_diagrams(beam, diagram_paths, show):
    beam.plot_loading(str(diagram_paths["loading"]), show=show)
    _plot_force_diagram(
        beam, diagram_paths["sfd"], "V", "Shear Force Diagram (SFD)",
        "Shear force V (kN)", "#247BA0", show, beam.zeroV,
    )
    _plot_force_diagram(
        beam, diagram_paths["bmd"], "M",
        "Bending Moment Diagram (BMD; sagging positive)",
        "Bending moment M (kN.m)", "#D1495B", show, beam.zeroM, invert=True,
    )
    _plot_force_diagram(
        beam, diagram_paths["afd"], "N",
        "Axial Force Diagram (AFD; tension positive)",
        "Axial force N (kN)", "#2A9D70", show,
    )
    _plot_elastic_curve(beam, diagram_paths["elastic"], show)


def _report_styles():
    return _styles()


def _header_footer(canvas, doc):
    if doc.page > 1:
        canvas.saveState()
        width, height = A4
        canvas.setStrokeColor(GRID)
        canvas.setLineWidth(0.5)
        canvas.line(20 * mm, height - 14 * mm, width - 20 * mm, height - 14 * mm)
        canvas.setFont("Helvetica", 8)
        canvas.setFillColor(NAVY)
        canvas.drawString(20 * mm, height - 11 * mm, "BEAM ANALYSIS REPORT")
        link_text = "sakibzyx.github.io"
        link_x = width - 20 * mm
        link_y = height - 11 * mm
        link_width = canvas.stringWidth(link_text, "Helvetica", 8)
        canvas.setFillColor(BLUE)
        canvas.drawRightString(link_x, link_y, link_text)
        canvas.line(link_x - link_width, link_y - 1, link_x, link_y - 1)
        canvas.linkURL(
            "https://sakibzyx.github.io",
            (link_x - link_width, link_y - 2, link_x, link_y + 8),
            relative=0,
            thickness=0,
        )
        canvas.setFillColor(TEXT)
        canvas.drawRightString(width - 20 * mm, 11 * mm, f"Page {doc.page}")
        canvas.line(20 * mm, 15 * mm, width - 20 * mm, 15 * mm)
        canvas.restoreState()


def _equation_paragraph(label, value, styles):
    return Paragraph(f"<b>{escape(label)}</b> {escape(value)}", styles["Equation"])


def _summary_table(summary_rows, beam):
    rows = [["Parameter", "Value", "Unit", "Position"]]
    for name, value, unit, position in summary_rows:
        if name.startswith("Max Deflection ("):
            continue
        label = name
        if name == "Max |Slope|":
            label = "Maximum Absolute Slope"
        rows.append([label, f"{value:.5f}", unit, position])

    min_y = float(beam.y.min())
    max_y = float(beam.y.max())
    if min_y < 0:
        rows.append([
            "Maximum Downward Deflection", f"{abs(min_y) * 1000:.5f}", "mm",
            beam._locs(beam.y, min_y),
        ])
    if max_y > 0:
        rows.append([
            "Maximum Upward Deflection", f"{max_y * 1000:.5f}", "mm",
            beam._locs(beam.y, max_y),
        ])
    if min_y >= 0:
        rows.append(["Maximum Downward Deflection", "0.00000", "mm", "N/A"])
    return rows


def _build_pdf(beam, summary_rows, serial, pdf_path, diagram_paths):
    styles = _report_styles()
    page_width, _ = A4
    content_width = page_width - 40 * mm
    doc = SimpleDocTemplate(
        str(pdf_path),
        pagesize=A4,
        rightMargin=20 * mm,
        leftMargin=20 * mm,
        topMargin=20 * mm,
        bottomMargin=20 * mm,
        title=f"Beam Analysis Report {serial:02d}",
        author="Determinate Beam Analysis",
    )
    generated_at = datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")
    beam_type = _support_name(beam)
    story = [
        Spacer(1, 35 * mm),
        Paragraph("BEAM ANALYSIS REPORT", styles["ReportTitle"]),
        Paragraph("Structural Analysis and Deflection Evaluation", styles["ReportSubtitle"]),
        Spacer(1, 8 * mm),
        Table(
            [
                ["REPORT SERIAL", f"{serial:02d}"],
                ["BEAM TYPE", beam_type],
                ["SPAN", f"{beam.L:g} m"],
                ["FLEXURAL RIGIDITY", f"EI = {beam.EI:g} kN.m2"],
                ["GENERATED", generated_at],
            ],
            colWidths=[48 * mm, 92 * mm],
            hAlign="CENTER",
            style=TableStyle([
                ("BACKGROUND", (0, 0), (0, -1), NAVY),
                ("TEXTCOLOR", (0, 0), (0, -1), colors.white),
                ("TEXTCOLOR", (1, 0), (1, -1), TEXT),
                ("FONTNAME", (0, 0), (0, -1), "Helvetica-Bold"),
                ("FONTNAME", (1, 0), (1, -1), "Helvetica"),
                ("FONTSIZE", (0, 0), (-1, -1), 10),
                ("GRID", (0, 0), (-1, -1), 0.5, GRID),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("LEFTPADDING", (0, 0), (-1, -1), 9),
                ("RIGHTPADDING", (0, 0), (-1, -1), 9),
                ("TOPPADDING", (0, 0), (-1, -1), 9),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 9),
            ]),
        ),
        Spacer(1, 35 * mm),
        Paragraph(
            "Prepared from the supplied beam geometry, support conditions, and applied loading.",
            styles["ReportBody"],
        ),
        PageBreak(),
    ]

    story.append(Paragraph("1. Input Data", styles["SectionHeading"]))
    general = [
        ["Parameter", "Value"],
        ["Beam type", beam_type],
        ["Span", f"{beam.L:g} m"],
        ["Flexural rigidity", f"{beam.EI:g} kN.m2"],
    ]
    if beam.support == "simple":
        general.extend([
            ["Pin position", f"{beam.xa:g} m"],
            ["Roller position", f"{beam.xb:g} m"],
        ])
    else:
        fixed = 0.0 if beam.support == "cantilever_left" else beam.L
        general.append(["Fixed support position", f"{fixed:g} m"])
    story.append(_table(general, styles, [65 * mm, content_width - 65 * mm]))
    story.append(Spacer(1, 4 * mm))
    story.append(Paragraph("Applied loads (positive signs follow the program convention)", styles["SubHeading"]))
    story.append(_table(_load_rows(beam), styles, [35 * mm, 45 * mm, 53 * mm, 30 * mm]))
    story.append(Paragraph(
        "Point and distributed loads use downward-positive signs; applied moments are "
        "clockwise-positive; axial loads are right-positive.",
        styles["ReportBody"],
    ))

    story.append(Paragraph("2. Support Reactions", styles["SectionHeading"]))
    story.append(_table(
        _reaction_rows(beam), styles,
        [38 * mm, 28 * mm, 34 * mm, 32 * mm, 31 * mm],
    ))

    story.append(Paragraph("3. Double Integration (Macaulay Method)", styles["SectionHeading"]))
    equations = beam.equation_data()
    for key in ("M(x)", "EI*theta(x)", "EI*y(x)"):
        story.append(_equation_paragraph(key + " =", equations[key], styles))
    story.append(Paragraph(
        f"Integration constants: C1 = {beam.C1:.4f}, C2 = {beam.C2:.4f}",
        styles["ReportBody"],
    ))
    story.append(Paragraph(
        "Boundary conditions: " + equations["boundary_conditions"],
        styles["ReportBody"],
    ))

    story.append(Paragraph("4. Critical Points", styles["SectionHeading"]))
    zero_shear, zero_moment, zero_slope = _critical_rows(beam)
    story.append(Paragraph("A. Zero Shear Force Points", styles["SubHeading"]))
    story.append(_table(zero_shear, styles, [42 * mm, 42 * mm, content_width - 84 * mm]))
    story.append(Paragraph("B. Zero Bending Moment Points", styles["SubHeading"]))
    story.append(_table(zero_moment, styles, [42 * mm, 35 * mm, content_width - 77 * mm]))
    story.append(Paragraph("C. Zero Slope Points", styles["SubHeading"]))
    story.append(_table(zero_slope, styles, [65 * mm, content_width - 65 * mm]))
    story.append(Paragraph("D. Other Critical Locations", styles["SubHeading"]))
    story.append(_table(_summary_table(summary_rows, beam), styles, [
        52 * mm, 29 * mm, 20 * mm, content_width - 101 * mm,
    ]))

    figure_data = [
        ("Figure 1. Loading Diagram (LD)", "loading",
         "Beam geometry, supports, applied loads, and calculated reactions."),
        ("Figure 2. Shear Force Diagram (SFD)", "sfd",
         "Shear distribution, sign regions, extrema, and zero-shear locations."),
        ("Figure 3. Bending Moment Diagram (BMD)", "bmd",
         "Bending moment distribution and critical/zero-moment locations."),
        ("Figure 4. Axial Force Diagram (AFD)", "afd",
         "Axial force distribution; positive values indicate tension."),
        ("Figure 5. Elastic Curve", "elastic",
         "Calculated deflection shape; axis ticks and annotations report actual mm."),
    ]
    for title, key, caption in figure_data:
        story.extend([
            PageBreak(),
            Paragraph("5. Graphical Analysis", styles["SectionHeading"]),
            Paragraph(title, styles["SubHeading"]),
        ])
        image = Image(str(diagram_paths[key]))
        max_width = content_width
        max_height = 170 * mm
        scale = min(max_width / image.imageWidth, max_height / image.imageHeight)
        image.drawWidth = image.imageWidth * scale
        image.drawHeight = image.imageHeight * scale
        story.extend([
            Spacer(1, 5 * mm),
            image,
            Paragraph(escape(caption), styles["FigureCaption"]),
        ])

    story.extend([
        PageBreak(),
        Paragraph("6. Summary of Analysis Results", styles["SectionHeading"]),
        _table(_summary_table(summary_rows, beam), styles, [
            52 * mm, 29 * mm, 20 * mm, content_width - 101 * mm,
        ]),
    ])
    doc.build(story, onFirstPage=_header_footer, onLaterPages=_header_footer)


def _validate_files(pdf_path, diagram_paths):
    if not pdf_path.is_file() or pdf_path.stat().st_size < 8:
        raise RuntimeError(f"PDF report was not generated correctly: {pdf_path}")
    if not pdf_path.read_bytes().startswith(b"%PDF-"):
        raise RuntimeError(f"Generated file is not a valid PDF: {pdf_path}")
    for name, path in diagram_paths.items():
        if not path.is_file() or path.stat().st_size < 24:
            raise RuntimeError(f"Diagram was not generated correctly ({name}): {path}")
        data = path.read_bytes()
        if not data.startswith(b"\x89PNG\r\n\x1a\n"):
            raise RuntimeError(f"Generated diagram is not a PNG ({name}): {path}")
        width, height = struct.unpack(">II", data[16:24])
        if width < 1000 or height < 400:
            raise RuntimeError(f"Diagram resolution is below the required quality: {path}")


def generate_beam_report(beam, summary_rows, show=False):
    """Write all five diagrams and one report using already-calculated beam data."""
    serial, pdf_path, diagram_paths = get_next_serial_number(beam.L)
    reserved = [pdf_path, *diagram_paths.values()]
    created = []
    complete = False
    try:
        for path in reserved:
            with path.open("xb"):
                pass
            created.append(path)
        _make_diagrams(beam, diagram_paths, show)
        _build_pdf(beam, summary_rows, serial, pdf_path, diagram_paths)
        _validate_files(pdf_path, diagram_paths)
        complete = True
    finally:
        if not complete:
            for path in created:
                if path.exists():
                    path.unlink()

    return {
        "serial": serial,
        "pdf_path": pdf_path,
        "diagram_paths": diagram_paths,
        "output_dir": OUTPUT_DIR,
        "diagram_dir": DIAGRAM_DIR,
    }


def print_success(result):
    serial = result["serial"]
    filenames = [path.name for path in result["diagram_paths"].values()]
    print("\n" + "=" * 58)
    print("       BEAM ANALYSIS REPORT GENERATED SUCCESSFULLY")
    print("=" * 58)
    print(f"\nReport Serial Number: {serial:02d}")
    print(f"\nOutput Directory:\n{result['output_dir']}")
    print(f"\nPDF Report:\n{result['pdf_path']}")
    print(f"\nDiagram Directory:\n{result['diagram_dir']}")
    print("\nGenerated Diagrams:")
    for filename in filenames:
        print(f"  {filename}")
    print("\nReport Contents:")
    for section in (
        "Input Data", "Support Reactions", "Macaulay Equations",
        "Critical Points", "Loading Diagram", "Shear Force Diagram",
        "Bending Moment Diagram", "Axial Force Diagram", "Elastic Curve",
        "Summary of Results",
    ):
        print(f"  [OK] {section}")
    print("\nAll files generated successfully.")
    print("=" * 58)
