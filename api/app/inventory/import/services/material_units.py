"""
Writes the counting units of one imported material to the database.

The plan (which units, which factor) comes from `utils/units.py`.
"""

from decimal import Decimal

from inventory.static_models import MaterialUnit, UnitOfMeasure

from ..utils.lookups import get_or_create_named


def save_material_units(material, unit_plan):
    """
    Creates or updates the base unit and, if planned, the packaging unit.

    `unit_plan` example:
    - {"base_unit_name": "tip box",
       "packaging_unit": {"unit_name": "carton", "base_units_per_unit": Decimal("24"),
                          "single_pieces": "2", "units_per_box": "12"}}

    Returns the two unit rows; the packaging unit is None when there is none:
    - {"base_unit": <MaterialUnit tip box>, "packaging_unit": <MaterialUnit carton>}
    """
    packaging_plan = unit_plan["packaging_unit"]

    # The stock is counted in the base unit. Without a packaging unit the base
    # unit is also what the lab orders.
    base_unit = _save_unit(
        material=material,
        unit_name=unit_plan["base_unit_name"],
        values={
            "is_base_unit": True,
            "is_stock_unit": True,
            "is_order_unit": packaging_plan is None,
            "base_units_per_unit": Decimal("1"),
        },
    )

    packaging_unit = None
    if packaging_plan is not None:
        packaging_unit = _save_unit(
            material=material,
            unit_name=packaging_plan["unit_name"],
            values={
                "is_base_unit": False,
                "is_stock_unit": False,
                "is_order_unit": True,
                "base_units_per_unit": packaging_plan["base_units_per_unit"],
                "notes": (
                    "Imported from Excel packaging: "
                    f"Single Pieces={packaging_plan['single_pieces']}, "
                    f"Units per Box={packaging_plan['units_per_box']}"
                ),
            },
        )

    return {"base_unit": base_unit, "packaging_unit": packaging_unit}


def _save_unit(material, unit_name, values):
    """
    Creates the unit row of a material, or brings an existing one up to date,
    so running the import again gives the same result.
    """
    unit_of_measure = get_or_create_named(UnitOfMeasure, unit_name)

    material_unit, _ = MaterialUnit.objects.update_or_create(
        material=material,
        unit=unit_of_measure,
        defaults=values,
    )

    return material_unit
