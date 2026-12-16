"""
Looks at one row of the Excel inventory and says what the lab should check in it.

The import still stores such a row; the findings go into the import report.

Nothing in this file touches the database.
"""

from decimal import Decimal

from .dates import parse_flexible_date
from .locations import UNSORTED_SECTOR_NAME
from .parsing import clean_value, to_decimal
from .units import TIP_BOX_ITEM_TYPE

# The importer stores the Excel row number of every row under this key.
EXCEL_ROW_KEY = "_excel_row"

# Fractions for open boxes (1.666666667 x 30 = 50.00000001) must not count as a difference.
TOTAL_PIECES_TOLERANCE = Decimal("0.01")

# Tips are counted in tip boxes. A tip box row with this many pieces or more was
# most likely counted in single tips (e.g. 384 tips x 10 boxes x 7 cartons = 26880).
TIP_BOX_TOTAL_TO_CHECK = Decimal("1000")

STATUS_EQUAL = "equal"
STATUS_OUT_OF_STOCK = "out_of_stock"
STATUS_DIFFERENT = "different"


def find_row_problems(row):
    """
    Returns what the lab should check in this row, as a list of short texts.

    Example:
    - ["no sector: stored in sector 'unsorted'", "expiry date 'a' was not understood"]
    - [] when the row is fine
    """
    problems = []

    if not clean_value(row.get("Room")):
        problems.append("no room: the row was not imported")
    elif not clean_value(row.get("Sector")):
        problems.append(f"no sector: stored in sector '{UNSORTED_SECTOR_NAME}'")

    expiry_text = clean_value(row.get("Expiry Date"))
    if expiry_text and parse_flexible_date(expiry_text) is None:
        problems.append(f"expiry date '{expiry_text}' was not understood: stored without expiry date")

    packaging_problem = _find_packaging_problem(row)
    if packaging_problem:
        problems.append(packaging_problem)

    if not clean_value(row.get("Minimum Amount")):
        problems.append("Minimum Amount is empty: stored as 0")

    item_type_name = (clean_value(row.get("Item Type")) or "").lower()
    total_pieces = to_decimal(row.get("Total Pieces"), default=Decimal("0"))
    if item_type_name == TIP_BOX_ITEM_TYPE and total_pieces >= TIP_BOX_TOTAL_TO_CHECK:
        problems.append(
            f"Total Pieces {total_pieces} looks like single tips: stored as {total_pieces} tip boxes"
        )

    return problems


def _find_packaging_problem(row):
    """
    Compares "Total Pieces" with Single Pieces x Units per Box x Boxes in Stock.

    Returns a text, or None when the columns agree.
    """
    total_text = clean_value(row.get("Total Pieces"))
    total_pieces = to_decimal(total_text)
    if total_pieces is None:
        return "Total Pieces is empty: stored as 0"

    single_pieces = to_decimal(row.get("Single Pieces"))
    units_per_box = to_decimal(row.get("Units per Box"))
    boxes_in_stock = to_decimal(row.get("Boxes in Stock"))

    if single_pieces is None or units_per_box is None or boxes_in_stock is None:
        return f"packaging columns are empty: Total Pieces {total_text} was stored as it is"

    calculated_total = single_pieces * units_per_box * boxes_in_stock
    if abs(calculated_total - total_pieces) > TOTAL_PIECES_TOLERANCE:
        return (
            f"Total Pieces {total_text} is not Single Pieces x Units per Box x Boxes in Stock "
            f"(= {calculated_total.normalize():f}): Total Pieces was stored"
        )

    return None


def compare_status_with_excel(row):
    """
    Compares the status the app will show for this row with the Excel column
    "Inventory Status".

    Returns:
    - "equal": the app shows the same status as Excel
    - "out_of_stock": Total Pieces is 0; the app says "out of stock",
      which Excel does not know (it says "low" or "in stock")
    - "different": anything else
    """
    total_pieces = to_decimal(row.get("Total Pieces"), default=Decimal("0"))
    minimum_amount = to_decimal(row.get("Minimum Amount"), default=Decimal("0"))

    if total_pieces == 0:
        return STATUS_OUT_OF_STOCK

    if total_pieces < minimum_amount:
        app_status = "low"
    else:
        app_status = "in stock"

    excel_status = (clean_value(row.get("Inventory Status")) or "").lower()
    if app_status == excel_status:
        return STATUS_EQUAL

    return STATUS_DIFFERENT
