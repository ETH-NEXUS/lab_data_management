from decimal import Decimal

from rest_framework import serializers

from inventory.static_models import MaterialUnit
from inventory.stock_adjustment import DIRECTION_CHOICES


class InventoryStockQuantityAdjustmentSerializer(serializers.Serializer):
    """
    Checks the input of the "add / remove a quantity" stock adjustment.

    Accepted example:
    - {"direction": "add", "quantity": "2", "unit_id": 7}
    - {"direction": "remove", "quantity": "12", "unit_id": 5}

    Validated example:
    - {"direction": "add", "quantity": Decimal("2"), "unit": <MaterialUnit 7>}
    """

    direction = serializers.ChoiceField(choices=DIRECTION_CHOICES)
    quantity = serializers.DecimalField(
        max_digits=12,
        decimal_places=6,
        min_value=Decimal("0.000001"),
    )
    unit_id = serializers.PrimaryKeyRelatedField(
        source="unit",
        queryset=MaterialUnit.objects.all(),
    )
