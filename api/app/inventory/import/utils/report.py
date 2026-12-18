"""
Collects what one import run did and turns it into the text the command prints.

Nothing in this file touches the database.
"""

from .row_checks import (
    EXCEL_ROW_KEY,
    STATUS_DIFFERENT,
    STATUS_EQUAL,
    STATUS_OUT_OF_STOCK,
    compare_status_with_excel,
    find_row_problems,
)


def create_import_report():
    """
    Returns an empty report.

    Example of a filled report:
    - {
        "imported_rows": 363,
        "skipped_rows": 1487,
        "written": {"materials": 305, "stock_entries": 362, "orders": 59, "rooms": 7, "sectors": 87},
        "status_check": {"equal": 326, "out_of_stock": 37, "different": 0},
        "rows_with_different_status": [120],
        "unknown_users": {"AG": 29},
        "unknown_projects": {"Ruef": 2},
        "rows_to_check": [{"excel_row": 14, "text": "expiry date 'a' was not understood"}],
      }
    """
    return {
        "imported_rows": 0,
        "skipped_rows": 0,
        "written": {"materials": 0, "stock_entries": 0, "orders": 0, "rooms": 0, "sectors": 0},
        "status_check": {STATUS_EQUAL: 0, STATUS_OUT_OF_STOCK: 0, STATUS_DIFFERENT: 0},
        "rows_with_different_status": [],
        "unknown_users": {},
        "unknown_projects": {},
        "rows_to_check": [],
    }


def add_row_to_report(report, row):
    """
    Adds the findings of one data row to the report.
    """
    excel_row = row.get(EXCEL_ROW_KEY)

    for problem in find_row_problems(row):
        add_row_to_check(report, excel_row, problem)

    status_result = compare_status_with_excel(row)
    report["status_check"][status_result] += 1
    if status_result == STATUS_DIFFERENT:
        report["rows_with_different_status"].append(excel_row)


def add_row_to_check(report, excel_row, text):
    """
    Adds one line to the list of Excel rows the lab should check.
    """
    report["rows_to_check"].append({"excel_row": excel_row, "text": text})


def count_unknown_value(counts, value):
    """
    Counts one more order for a "Who Ordered" text, or one more row for an
    "Assigned Project" text, that has no user or project in the app.

    Example:
    - count_unknown_value(report["unknown_users"], "AG") -> {"AG": 1}
    """
    counts[value] = counts.get(value, 0) + 1


def format_import_report(report):
    """
    Returns the report as text lines for the command output.
    """
    written = report["written"]
    status_check = report["status_check"]

    lines = [
        "",
        "Inventory import report",
        "=======================",
        f"Rows: {report['imported_rows']} imported, {report['skipped_rows']} skipped (empty rows and column descriptions)",
        (
            f"Written: {written['materials']} materials, {written['stock_entries']} stock entries, "
            f"{written['orders']} orders, {written['rooms']} rooms, {written['sectors']} sectors"
        ),
        (
            f"Status against the Excel column 'Inventory Status': {status_check[STATUS_EQUAL]} equal, "
            f"{status_check[STATUS_OUT_OF_STOCK]} 'out of stock' (Total Pieces is 0), "
            f"{status_check[STATUS_DIFFERENT]} different"
        ),
    ]

    if report["rows_with_different_status"]:
        rows_text = ", ".join(str(excel_row) for excel_row in report["rows_with_different_status"])
        lines.append(f"  Excel rows with a different status: {rows_text}")

    lines.extend(
        _format_unknown_values(
            "'Who Ordered' without a user (kept in the order notes):", report["unknown_users"], "orders"
        )
    )
    lines.extend(
        _format_unknown_values(
            "'Assigned Project' without a project (kept in the stock notes and the order notes):",
            report["unknown_projects"],
            "rows",
        )
    )

    lines.append("")
    lines.append(f"Excel rows to check ({len(report['rows_to_check'])}):")
    for entry in sorted(report["rows_to_check"], key=lambda entry: entry["excel_row"] or 0):
        lines.append(f"  row {entry['excel_row']}: {entry['text']}")

    return lines


def _format_unknown_values(title, counts, counted_thing):
    """
    Returns the lines for one list of unknown values, most frequent first.

    `counted_thing` names what was counted, "orders" or "rows".

    Example:
    - ("'Who Ordered' without a user:", {"AG": 29}, "orders") -> ["", "'Who Ordered' without a user:", "  AG: 29 orders"]
    """
    lines = ["", title]

    if not counts:
        lines.append("  none")
        return lines

    for value, count in sorted(counts.items(), key=lambda item: (-item[1], item[0])):
        lines.append(f"  {value}: {count} {counted_thing}")

    return lines
