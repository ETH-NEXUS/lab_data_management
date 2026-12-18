from rest_framework import serializers


def validate_unit_belongs_to_material(attrs, instance, unit_field_name, error_key):
    """
    Rejects a stock entry or an order whose unit is defined for a different material.

    Every material has its own units with their own conversion factor, so a unit
    of another material would convert the quantity with the wrong factor.

    A PATCH request may send only the unit, or only the material. The check
    therefore compares the values the record will have after saving: the value
    from the request, or the current value of the record when the request does
    not send one.

    - attrs: validated request data, e.g. {"stock_unit": <MaterialUnit 7>, "quantity": 2}
    - instance: the record being changed, or None when a new record is created
    - unit_field_name: "stock_unit" or "order_unit"
    - error_key: the request field the error is reported under, e.g. "stock_unit_id"
    """
    material = attrs.get("material")
    unit = attrs.get(unit_field_name)

    if instance is not None:
        if material is None:
            material = instance.material
        if unit is None:
            unit = getattr(instance, unit_field_name)

    # A new record without a material or a unit is rejected elsewhere.
    if material is None or unit is None:
        return

    if unit.material_id != material.id:
        raise serializers.ValidationError({
            error_key: "This unit belongs to a different material.",
        })
