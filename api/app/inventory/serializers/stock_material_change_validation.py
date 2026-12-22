from rest_framework import serializers

from inventory.stock_material_change_check import build_material_change_message


def validate_material_change_keeps_usages_valid(attrs, instance):
    """
    Rejects a request that moves a stock entry with usage records to another material.

    Every usage record keeps a unit of the material the stock entry had when the
    usage was recorded. With another material on the stock entry, those records
    would keep units and conversion factors of the old material.

    The admin has the same rule in `clean()` of InventoryStock. The API needs its
    own check, because a serializer does not run `clean()` of the model.

    - attrs: validated request data, e.g. {"material": <MaterialMaster 12>, "quantity": 2}
    - instance: the stock entry being changed, or None when a new one is created
    """
    if instance is None:
        return

    # A PATCH request may leave the material out: then it does not change.
    new_material = attrs.get("material")
    if new_material is None or new_material.id == instance.material_id:
        return

    usage_count = instance.usages.count()
    if usage_count == 0:
        return

    raise serializers.ValidationError({
        "material_id": build_material_change_message(usage_count),
    })
