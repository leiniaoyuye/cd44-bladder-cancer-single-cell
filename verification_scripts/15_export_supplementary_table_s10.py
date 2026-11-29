"""Export the CSV outputs from the LOO sensitivity analysis to XLSX.

Usage: python verification_scripts/15_export_supplementary_table_s10.py <output-dir>
Requires openpyxl, listed in requirements.txt.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter


SHEETS = (
    ("Sensitivity_summary", "loo_sensitivity_summary.csv"),
    ("Patient_differences", "loo_patient_differences.csv"),
    ("Gene_membership", "loo_gene_membership.csv"),
    ("Notes", "loo_analysis_notes.csv"),
)


def parse_cell(value: str):
    if value == "":
        return None
    try:
        if value.strip() and str(int(value)) == value.strip():
            return int(value)
    except ValueError:
        pass
    try:
        return float(value)
    except ValueError:
        return value


def main() -> int:
    if len(sys.argv) != 2:
        print("Usage: python verification_scripts/15_export_supplementary_table_s10.py <output-dir>", file=sys.stderr)
        return 2

    output_dir = Path(sys.argv[1]).resolve()
    workbook = Workbook()
    default_sheet = workbook.active
    workbook.remove(default_sheet)
    header_fill = PatternFill("solid", fgColor="E9EFF3")

    for title, filename in SHEETS:
        source = output_dir / filename
        if not source.is_file():
            raise FileNotFoundError(f"Missing sensitivity-analysis output: {source}")
        sheet = workbook.create_sheet(title)
        with source.open("r", encoding="utf-8-sig", newline="") as handle:
            for row_index, row in enumerate(csv.reader(handle), start=1):
                values = [parse_cell(value) for value in row]
                sheet.append(values)
                if row_index == 1:
                    for cell in sheet[1]:
                        cell.font = Font(bold=True)
                        cell.fill = header_fill
                        cell.alignment = Alignment(vertical="top", wrap_text=True)
                else:
                    for cell in sheet[row_index]:
                        cell.alignment = Alignment(vertical="top", wrap_text=True)
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions
        for column in sheet.columns:
            letter = get_column_letter(column[0].column)
            max_length = max((len(str(cell.value or "")) for cell in column), default=10)
            sheet.column_dimensions[letter].width = min(max(max_length + 2, 12), 60)

    target = output_dir / "Supplementary_Table_S10.xlsx"
    workbook.save(target)
    print(f"Wrote {target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
