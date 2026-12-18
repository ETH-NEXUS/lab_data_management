from django.core.exceptions import ValidationError


def check_unit_belongs_to_material(unit, material_id, unit_field_name):
    """
    Rejects a unit that is defined for a different material.

    Every material has its own units with their own conversion factor
    (one box of tips = 96 tips, one box of gloves = 100 gloves). A stock entry or
    an order saved with a unit of another material would be converted with the
    wrong factor.

    Called from `clean()` of InventoryStock and Order. Django runs `clean()` for
    every admin form, so the error is shown under the unit field.

    Example:
    - check_unit_belongs_to_material(stock.stock_unit, stock.material_id, "stock_unit")
    """
    if unit.material_id != material_id:
        raise ValidationError(
            {unit_field_name: "This unit belongs to a different material."}
        )
