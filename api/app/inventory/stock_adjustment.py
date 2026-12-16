"""
Adds a quantity to a stock entry or removes one from it ("Adjust stock").

The quantity may be entered in any unit of the material (carton, box, piece).
It is converted into the stock unit here on the server, with the same rounding
as a recorded usage, and applied to the quantity the stock entry has right now.

`adjust_stock_quantity` must be called inside `transaction.atomic()`: the stock
row is locked with `select_for_update`, so an adjustment and a usage saved at
the same moment cannot overwrite each other's change.
"""

from decimal import Decimal

from rest_framework.exceptions import ValidationError

from .static_models import MaterialUnit
from .usage_stock import (
    convert_usage_quantity_to_stock_unit,
    describe_stock_change,
    format_quantity,
    lock_stocks,
)

DIRECTION_ADD = "add"
DIRECTION_REMOVE = "remove"
DIRECTION_CHOICES = [DIRECTION_ADD, DIRECTION_REMOVE]

# The stock quantity column holds twelve digits, six of them after the decimal point.
MAXIMUM_STOCK_QUANTITY = Decimal("999999.999999")

# Every conversion into the stock unit is rounded to six decimals, so removing a box
# piece by piece can ask for a tiny bit more than is left: 15 times 1 tip from a box
# of 15 is 15 * 0.066667 = 1.000005 boxes. A removal that is short by no more than
# this amount (in the stock unit) is such a rounding leftover and empties the stock.
ROUNDING_LEFTOVER_TOLERANCE = Decimal("0.0001")


def get_signed_quantity(direction: str, quantity: Decimal) -> Decimal:
    """
    Gives the entered quantity a sign for the history row.

    Example:
    - ("add", Decimal("2")) -> Decimal("2")
    - ("remove", Decimal("12")) -> Decimal("-12")
    """
    if direction == DIRECTION_REMOVE:
        return -quantity

    return quantity


def adjust_stock_quantity(
    stock_id: int,
    direction: str,
    quantity: Decimal,
    unit: MaterialUnit,
) -> str:
    """
    Adds `quantity` of `unit` to the stock entry, or removes it.

    Example:
    - stock of 5 boxes, "add" 2 cartons of 10 boxes -> 25 boxes
    - stock of 2 boxes of 96 pieces, "remove" 12 pieces -> 1.875 boxes

    Returns a short text for the history note, e.g.
    "Added 2 [carton]. Stock: 5 -> 25 [box]."
    """
    if quantity <= 0:
        raise ValidationError({"quantity": ["The quantity must be greater than zero."]})

    locked_stocks = lock_stocks([stock_id])
    stock = locked_stocks[stock_id]

    if stock.is_archived:
        raise ValidationError({"detail": ["This stock entry is archived. Restore it to adjust the stock."]})

    if unit.material_id != stock.material_id:
        raise ValidationError({"unit_id": ["This unit belongs to a different material than the stock entry."]})

    quantity_in_stock_unit = convert_usage_quantity_to_stock_unit(quantity, unit, stock.stock_unit)
    if quantity_in_stock_unit == 0:
        # Saving it would write a history row for a change that did not happen.
        raise ValidationError(
            {
                "quantity": [
                    f"{format_quantity(quantity)} {unit} is too small for the stock unit {stock.stock_unit}: "
                    "it rounds to 0."
                ]
            }
        )

    quantity_before = stock.quantity

    if direction == DIRECTION_REMOVE:
        missing_quantity = quantity_in_stock_unit - stock.quantity
        if missing_quantity > ROUNDING_LEFTOVER_TOLERANCE:
            raise ValidationError(
                {
                    "quantity": [
                        f"Not enough stock: {format_quantity(stock.quantity)} {stock.stock_unit} available, "
                        f"{format_quantity(quantity)} {unit} requested "
                        f"(= {format_quantity(quantity_in_stock_unit)} {stock.stock_unit})."
                    ]
                }
            )
        if missing_quantity > 0:
            # Short only by a rounding leftover: the user is taking the last pieces.
            new_quantity = Decimal("0")
        else:
            new_quantity = stock.quantity - quantity_in_stock_unit
        action_word = "Removed"
    else:
        new_quantity = stock.quantity + quantity_in_stock_unit
        action_word = "Added"

    if new_quantity > MAXIMUM_STOCK_QUANTITY:
        raise ValidationError({"quantity": ["The stock quantity would become too large to store."]})

    stock.quantity = new_quantity
    stock.save(update_fields=["quantity", "updated_at"])

    return f"{action_word} {format_quantity(quantity)} {unit}. {describe_stock_change(stock, quantity_before)}"
