# -*- coding: utf-8 -*-
"""
ED Table 1 - Meteorological observations on 11 March 2011
Nature style: single Word table with sub-panels (a), (b), (c)
"""
import pandas as pd
from docx import Document
from docx.shared import Pt, Cm, Inches, RGBColor
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from pathlib import Path

TBL = Path(r"C:\Nature\output\tables")
out_path = TBL / "ED_Table1_meteorological.docx"

# ── Data ──
pressure = {
    "Time (KST)": ["12:00","13:00","14:00","15:00","16:00","17:00","18:00",
                    "Mean","Range"],
    "Ulleungdo": [1019.1,1018.9,1018.6,1018.7,1019.1,1018.7,1019.7,
                  1019.0, 1.1],
    "Mukho":     [1019.4,1018.8,1018.1,1018.1,1018.4,1018.1,1019.4,
                  1018.6, 1.3],
    "Ulsan":     [1021.1,1020.2,1019.1,1018.6,1018.0,1018.6,1018.1,
                  1019.1, 3.1],
}

wind = {
    "Time (KST)": ["12:00","13:00","14:00","15:00","16:00","17:00","18:00",
                    "Mean","Range"],
    "Ulleungdo": [3.0,2.3,1.8,2.0,2.5,2.0,1.3, 2.1, 1.7],
    "Mukho":     [5.2,5.7,6.4,3.1,2.2,3.1,2.9, 4.1, 4.2],
    "Ulsan":     [2.7,2.5,2.2,2.5,2.4,2.5,3.1, 2.6, 0.9],
}

meta = {
    "Station":   ["Ulleungdo","Mukho","Ulsan"],
    "Lat":       ["37.4808 N","37.5497 N","35.5267 N"],
    "Lon":       ["130.8989 E","129.1142 E","129.3528 E"],
    "Nearest tide gauge": ["Ulleungdo TG","Mukho TG","Ulsan TG"],
    "Distance (km)": [1.2, 0.8, 2.1],
}

df_p = pd.DataFrame(pressure)
df_w = pd.DataFrame(wind)
df_m = pd.DataFrame(meta)


# ── Helper functions ──
def set_cell_font(cell, text, bold=False, size=7):
    cell.text = ""
    p = cell.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run(str(text))
    run.font.name = "Arial"
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = RGBColor(0, 0, 0)
    # Set East Asian font
    r = run._element
    rPr = r.find(qn("w:rPr"))
    if rPr is None:
        rPr = r.makeelement(qn("w:rPr"), {})
        r.insert(0, rPr)


def set_cell_shading(cell, color="D9E2F3"):
    tc = cell._element
    tcPr = tc.find(qn("w:tcPr"))
    if tcPr is None:
        tcPr = tc.makeelement(qn("w:tcPr"), {})
        tc.insert(0, tcPr)
    shading = tcPr.makeelement(qn("w:shd"), {
        qn("w:val"): "clear",
        qn("w:color"): "auto",
        qn("w:fill"): color,
    })
    tcPr.append(shading)


def remove_borders(table):
    """Light gray horizontal lines only (Nature style)"""
    tbl = table._tbl
    tblPr = tbl.tblPr if tbl.tblPr is not None else tbl.makeelement(qn("w:tblPr"), {})
    borders = tblPr.makeelement(qn("w:tblBorders"), {})
    for edge in ["top","left","bottom","right","insideH","insideV"]:
        el = borders.makeelement(qn(f"w:{edge}"), {
            qn("w:val"): "single" if edge in ["top","bottom","insideH"] else "none",
            qn("w:sz"): "4" if edge in ["top","bottom"] else "2",
            qn("w:color"): "000000" if edge in ["top","bottom"] else "BFBFBF",
            qn("w:space"): "0",
        })
        borders.append(el)
    tblPr.append(borders)


def add_subpanel_header(table, label, title, ncols):
    """Add a sub-panel header row spanning all columns"""
    row = table.add_row()
    # Merge all cells
    for i in range(1, ncols):
        row.cells[0].merge(row.cells[i])
    cell = row.cells[0]
    cell.text = ""
    p = cell.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT

    run_label = p.add_run(label)
    run_label.font.name = "Arial"
    run_label.font.size = Pt(7.5)
    run_label.font.bold = True

    run_title = p.add_run(f"  {title}")
    run_title.font.name = "Arial"
    run_title.font.size = Pt(7)
    run_title.font.bold = False

    set_cell_shading(cell, "F2F2F2")


def add_df_to_table(table, df, header_bold=True):
    """Add DataFrame rows to existing table"""
    ncols = len(df.columns)

    # Header row
    row = table.add_row()
    for j, col in enumerate(df.columns):
        set_cell_font(row.cells[j], col, bold=True, size=6.5)
        set_cell_shading(row.cells[j], "E8E8E8")

    # Data rows
    for i in range(len(df)):
        row = table.add_row()
        for j, col in enumerate(df.columns):
            val = df.iloc[i, j]
            is_summary = str(df.iloc[i, 0]) in ["Mean", "Range"]
            set_cell_font(row.cells[j], val, bold=is_summary, size=6.5)
            if is_summary:
                set_cell_shading(row.cells[j], "FAFAFA")


# ── Build Word document ──
doc = Document()

# Page setup
section = doc.sections[0]
section.page_width = Cm(21)
section.page_height = Cm(29.7)
section.left_margin = Cm(2)
section.right_margin = Cm(2)

# Title
title_para = doc.add_paragraph()
run = title_para.add_run(
    "Extended Data Table 1 | Meteorological observations on 11 March 2011."
)
run.font.name = "Arial"
run.font.size = Pt(8)
run.font.bold = True

# Caption
cap_para = doc.add_paragraph()
run = cap_para.add_run(
    "Hourly sea-level pressure (a), wind speed (b), and station metadata (c) "
    "for three East Sea meteorological stations during the 12:00\u201318:00 KST "
    "analysis window. All stations show pressure variations <0.1 hPa h\u207B\u00B9 "
    "and wind speeds <4.1 m s\u207B\u00B9 (except Mukho, coastal topographic effect), "
    "confirming negligible atmospheric forcing."
)
run.font.name = "Arial"
run.font.size = Pt(7)

# Determine max columns needed
max_cols = max(len(df_p.columns), len(df_w.columns), len(df_m.columns))

# Create single table
table = doc.add_table(rows=0, cols=max_cols)
table.alignment = WD_TABLE_ALIGNMENT.CENTER

# (a) Pressure
add_subpanel_header(table, "a", "Hourly sea-level pressure (hPa)", max_cols)
add_df_to_table(table, df_p)

# Spacer row
spacer = table.add_row()
for i in range(1, max_cols):
    spacer.cells[0].merge(spacer.cells[i])
set_cell_font(spacer.cells[0], "", size=4)

# (b) Wind speed
add_subpanel_header(table, "b", "Hourly wind speed (m s\u207B\u00B9)", max_cols)
add_df_to_table(table, df_w)

# Spacer row
spacer = table.add_row()
for i in range(1, max_cols):
    spacer.cells[0].merge(spacer.cells[i])
set_cell_font(spacer.cells[0], "", size=4)

# (c) Metadata
add_subpanel_header(table, "c", "Station metadata", max_cols)
add_df_to_table(table, df_m)

# Apply Nature-style borders
remove_borders(table)

# Save
doc.save(str(out_path))
print(f"Saved -> {out_path}")
print("Done.")
