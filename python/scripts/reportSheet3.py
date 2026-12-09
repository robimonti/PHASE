"""Format the 'Modelled displacement' sheet of the Model Excel report.

Usage: python reportSheet3.py REPORT FIGURE SHEET_NAME

Called by the Model engine after MATLAB has written the sheet contents.
"""

from reportColumnWidths import autofit_numeric_columns
import sys
import openpyxl
from openpyxl.drawing.image import Image
from openpyxl.styles import Font, Alignment, numbers


def format_excel_sheet3(report_path, figure_path, sheet_name):
    """Embed the figure and style the titles and the table below it."""
    # Load the workbook and select the sheet
    wb = openpyxl.load_workbook(report_path)
    sheet = wb[sheet_name]

    # Insert the figure
    figure_position = "A7"  # Start of figure space
    img = Image(figure_path)
    img.width = 900  # Set figure width
    img.height = 450  # Set figure height
    sheet.add_image(img, figure_position)

    # General formatting for the table
    subtitle_row = 31  # Start of the table (below figure space)
    for row in sheet.iter_rows(min_row=subtitle_row+1, max_row=sheet.max_row, min_col=1, max_col=sheet.max_column):
        for cell in row:
            if cell.value:
                cell.font = Font(size=12)
                cell.alignment = Alignment(horizontal='left', vertical='center')
    # Apply number format for displacement time series (columns after metadata)
    subtitle_row = 31  # Subtitle row
    data_start_row = subtitle_row + 2  # Data starts two rows after the subtitle
    for row in sheet.iter_rows(min_row=data_start_row, max_row=sheet.max_row, min_col=2, max_col=sheet.max_column):
        for cell in row:
            if cell.value:
                cell.font = Font(size=12)
                cell.alignment = Alignment(horizontal='left', vertical='center')
                # Apply number format for displacement time series
                cell.number_format = '0.000'  # Three decimals

    # Format the title (A1)
    sheet['A1'].font = Font(size=20, bold=True)
    sheet['A1'].alignment = Alignment(horizontal='left', vertical='center')
    # Format the first subtitle (A2)
    sheet['A2'].font = Font(size=16, bold=False)
    sheet['A2'].alignment = Alignment(horizontal='left', vertical='center')
    # Format the second subtitle (A3)
    sheet['A3'].font = Font(size=16, bold=False)
    sheet['A3'].alignment = Alignment(horizontal='left', vertical='center')
    # Format the third subtitle (A4)
    sheet['A4'].font = Font(size=16, bold=False)
    sheet['A4'].alignment = Alignment(horizontal='left', vertical='center')

    # Format the fourth subtitle (A31)
    sheet[f'A{subtitle_row}'].font = Font(size=18, bold=True)
    sheet[f'A{subtitle_row}'].alignment = Alignment(horizontal='left', vertical='center')

    # Save the workbook
    autofit_numeric_columns(sheet)
    wb.save(report_path)
    print(f"Formatted sheet '{sheet_name}' and updated Excel file: {report_path}")

if __name__ == "__main__":
    # Parse arguments from MATLAB
    report_file = sys.argv[1]
    figure_file = sys.argv[2]
    sheet_name = sys.argv[3]

    # Format the second sheet
    format_excel_sheet3(report_file, figure_file, sheet_name)
