"""
Decides which counting units a material gets from the Excel inventory.

The Excel file counts every row in single pieces ("Total Pieces", "Minimum
Amount"), so the stock is imported in the base unit of the material.

A packaging unit (e.g. "1 box = 500 pieces") is only created when the file is
clear about it: the lab writes open boxes as fractions in the packaging columns
(0.7, 1.666666667), and such a row says nothing about the size of a full box.

Nothing in this file touches the database.
"""

from decimal import Decimal

from .materials import infer_base_unit_name
from .parsing import clean_value, to_decimal

TIP_BOX_ITEM_TYPE = "tip box"

# A carton holds tip boxes; for every other material the packaging is a box.
TIP_BOX_PACKAGING_UNIT_NAME = "carton"
DEFAULT_PACKAGING_UNIT_NAME = "box"


def get_material_key(row):
    """
    Returns the values that identify one material in the file.

    These are the same three fields `get_or_create_material_master` uses.

    Example:
    - ("15mL Falcon Tubes", "352096", "352096")
    """
    return (
        clean_value(row.get("Product Name")),
        clean_value(row.get("Cat# Manufacturer")),
        clean_value(row.get("Cat# Vendor")),
    )


def calculate_pieces_per_package(row):
    """
    Returns how many pieces one package of this row holds, or None if the row
    does not say it clearly.

    Example:
    - {"Single Pieces": "2", "Units per Box": "12"} -> Decimal("24")
    - {"Single Pieces": "10", "Units per Box": "0.7"} -> None (an open box)
    - {"Single Pieces": "", "Units per Box": ""} -> None
    """
    single_pieces = to_decimal(row.get("Single Pieces"))
    units_per_box = to_decimal(row.get("Units per Box"))

    for value in (single_pieces, units_per_box):
        if value is None:
            return None
        if value <= 0:
            return None
        if value != value.to_integral_value():
            return None

    return single_pieces * units_per_box


def decide_packaging_unit(material_rows):
    """
    Decides whether a material gets a packaging unit next to its base unit.

    `material_rows` are all rows of the file that belong to one material.
    Every row must give the same whole number of pieces per package, and a
    package must hold more than one piece.

    Returns None or a dict, for example:
    - {"unit_name": "carton", "base_units_per_unit": Decimal("24"),
       "single_pieces": "2", "units_per_box": "12"}
    """
    first_row = material_rows[0]
    first_packaging = (
        clean_value(first_row.get("Single Pieces")),
        clean_value(first_row.get("Units per Box")),
    )

    for row in material_rows:
        row_packaging = (
            clean_value(row.get("Single Pieces")),
            clean_value(row.get("Units per Box")),
        )
        if row_packaging != first_packaging:
            return None

    pieces_per_package = calculate_pieces_per_package(first_row)
    if pieces_per_package is None:
        return None

    if pieces_per_package <= Decimal("1"):
        return None

    item_type_name = (clean_value(first_row.get("Item Type")) or "").lower()
    if item_type_name == TIP_BOX_ITEM_TYPE:
        unit_name = TIP_BOX_PACKAGING_UNIT_NAME
    else:
        unit_name = DEFAULT_PACKAGING_UNIT_NAME

    return {
        "unit_name": unit_name,
        "base_units_per_unit": pieces_per_package,
        "single_pieces": first_packaging[0],
        "units_per_box": first_packaging[1],
    }


def build_material_unit_plans(rows):
    """
    Builds the unit plan of every material in the file.

    `rows` are the data rows of the file (helper rows already left out).

    Returned example:
    - {
        ("1000ul LiHa Tips", "30000631", "30000631"): {
            "base_unit_name": "tip box",
            "packaging_unit": {"unit_name": "carton", "base_units_per_unit": Decimal("24"), ...},
        },
        ("Paper towels", None, None): {
            "base_unit_name": "piece",
            "packaging_unit": None,
        },
      }
    """
    rows_by_material = {}
    for row in rows:
        material_key = get_material_key(row)
        if material_key not in rows_by_material:
            rows_by_material[material_key] = []
        rows_by_material[material_key].append(row)

    unit_plans = {}
    for material_key, material_rows in rows_by_material.items():
        first_row = material_rows[0]
        unit_plans[material_key] = {
            "base_unit_name": infer_base_unit_name(
                clean_value(first_row.get("Item Type")),
                clean_value(first_row.get("Product Name")),
            ),
            "packaging_unit": decide_packaging_unit(material_rows),
        }

    return unit_plans
