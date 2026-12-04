"""
Keeps the stock quantity in step with material usages.

Recording a usage takes the used quantity out of the stock entry, editing a usage
gives the old amount back and takes the new one, deleting a usage gives it back.

Every function here must be called inside `transaction.atomic()`: the stock rows
are locked with `select_for_update` so two usages saved at the same moment
cannot overwrite each other's change.

Usages recorded before this logic existed have `stock_quantity_deducted = None`.
They never changed the stock, so editing or deleting them never changes it either.
"""

from decimal import ROUND_HALF_UP, Decimal

from rest_framework.exceptions import ValidationError

from .dynamic_models import InventoryStock, MaterialUsage
from .static_models import MaterialUnit

# Stock quantities are stored with six decimal places.
STOCK_QUANTITY_STEP = Decimal("0.000001")


def convert_usage_quantity_to_stock_unit(
    quantity_used: Decimal,
    usage_unit: MaterialUnit,
    stock_unit: MaterialUnit,
) -> Decimal:
    """
    Converts a used quantity from the usage unit into the stock unit.

    Example:
    - 12 pieces (1 base unit each) from boxes of 96 -> Decimal("0.125000")
    - 1 piece from boxes of 96 -> Decimal("0.010417") (rounded to six decimals)
    """
    if stock_unit.base_units_per_unit <= 0:
        raise ValidationError(
            {"inventory_stock_id": ["The stock unit of this stock entry has no valid conversion factor."]}
        )

    quantity_in_base_units = quantity_used * usage_unit.base_units_per_unit
    quantity_in_stock_unit = quantity_in_base_units / stock_unit.base_units_per_unit

    return quantity_in_stock_unit.quantize(STOCK_QUANTITY_STEP, rounding=ROUND_HALF_UP)


def lock_usage(usage_id: int) -> MaterialUsage:
    """
    Reads one usage row and locks it until the transaction ends.

    Call this before editing or deleting a usage, so the values that say what
    was taken from the stock (`inventory_stock_id`, `stock_quantity_deducted`)
    cannot be changed by another request in between.
    """
    return MaterialUsage.objects.select_for_update().get(id=usage_id)


def apply_new_usage_to_stock(material_usage: MaterialUsage) -> str:
    """
    Takes a newly created usage out of its stock entry.

    Returns a short text for the history note, e.g. "Stock: 2 -> 1.875 [box]."
    """
    _check_usage_fields(material_usage)

    locked_stocks = _lock_stocks([material_usage.inventory_stock_id])
    stock = locked_stocks[material_usage.inventory_stock_id]

    if stock.is_archived:
        raise ValidationError({"inventory_stock_id": ["This stock entry is archived. Restore it to record usage."]})

    quantity_before = stock.quantity
    _take_usage_from_stock(material_usage, stock)

    return _describe_stock_change(stock, quantity_before)


def apply_updated_usage_to_stock(material_usage: MaterialUsage, previous_usage: MaterialUsage) -> str:
    """
    Corrects the stock after a usage was edited.

    `material_usage` is the usage with its new values already saved.
    `previous_usage` is the row as it was before the edit (from `lock_usage`).

    The old amount goes back to the old stock entry, then the new amount is taken
    from the current one. This covers a changed quantity, a changed unit and a
    usage moved to another stock entry.

    Returns a short text for the history note, or "" when the stock was not touched.
    """
    _check_usage_fields(material_usage)

    previous_deducted = previous_usage.stock_quantity_deducted
    if previous_deducted is None:
        # Recorded before automatic deduction: this usage never changes the stock.
        return ""

    previous_stock_id = previous_usage.inventory_stock_id
    current_stock_id = material_usage.inventory_stock_id
    locked_stocks = _lock_stocks([previous_stock_id, current_stock_id])
    previous_stock = locked_stocks[previous_stock_id]
    current_stock = locked_stocks[current_stock_id]

    # Correcting a usage on an archived stock entry is allowed,
    # but moving a usage onto an archived stock entry is new consumption.
    if current_stock.is_archived and current_stock_id != previous_stock_id:
        raise ValidationError({"inventory_stock_id": ["This stock entry is archived. Restore it to record usage."]})

    previous_stock_quantity_before = previous_stock.quantity
    current_stock_quantity_before = current_stock.quantity

    previous_stock.quantity = previous_stock.quantity + previous_deducted
    _take_usage_from_stock(material_usage, current_stock)

    if previous_stock_id == current_stock_id:
        return _describe_stock_change(current_stock, current_stock_quantity_before)

    previous_stock.save(update_fields=["quantity", "updated_at"])
    return (
        f"{_describe_stock_change(previous_stock, previous_stock_quantity_before, with_stock_id=True)} "
        f"{_describe_stock_change(current_stock, current_stock_quantity_before, with_stock_id=True)}"
    )


def return_deleted_usage_to_stock(locked_usage: MaterialUsage) -> str:
    """
    Gives the quantity of a usage back to its stock entry, right before the usage is deleted.

    `locked_usage` is the row from `lock_usage`.

    Returns a short text for the history note, or "" when the stock was not touched.
    """
    deducted = locked_usage.stock_quantity_deducted
    if deducted is None:
        # Recorded before automatic deduction: nothing was taken, nothing to give back.
        return ""

    locked_stocks = _lock_stocks([locked_usage.inventory_stock_id])
    stock = locked_stocks[locked_usage.inventory_stock_id]

    quantity_before = stock.quantity
    stock.quantity = stock.quantity + deducted
    stock.save(update_fields=["quantity", "updated_at"])

    return _describe_stock_change(stock, quantity_before)


def _check_usage_fields(material_usage: MaterialUsage) -> None:
    """
    Rejects a usage that could never be converted into a stock change.
    """
    if material_usage.quantity_used <= 0:
        raise ValidationError({"quantity_used": ["The used quantity must be greater than zero."]})

    if material_usage.usage_unit.material_id != material_usage.inventory_stock.material_id:
        raise ValidationError({"usage_unit_id": ["This unit belongs to a different material than the stock entry."]})


def _lock_stocks(stock_ids: list[int]) -> dict[int, InventoryStock]:
    """
    Reads the given stock entries and locks them until the transaction ends.

    The rows are always locked in id order. Two requests that need the same two
    stock entries then wait for each other instead of blocking each other forever.

    Returned example:
    - {5: <InventoryStock 5>, 7: <InventoryStock 7>}
    """
    locked_stocks = (
        InventoryStock.objects.select_for_update()
        .filter(id__in=set(stock_ids))
        .order_by("id")
    )

    stocks_by_id = {}
    for stock in locked_stocks:
        stocks_by_id[stock.id] = stock

    return stocks_by_id


def _take_usage_from_stock(material_usage: MaterialUsage, stock: InventoryStock) -> None:
    """
    Reduces the locked stock entry by the usage and remembers the amount on the usage.

    `stock.quantity` may already include an amount given back by the caller,
    so the "not enough" check compares against what is really available.
    """
    quantity_to_deduct = convert_usage_quantity_to_stock_unit(
        material_usage.quantity_used,
        material_usage.usage_unit,
        stock.stock_unit,
    )

    if quantity_to_deduct > stock.quantity:
        raise ValidationError(
            {
                "quantity_used": [
                    f"Not enough stock: {_format_quantity(stock.quantity)} {stock.stock_unit} available, "
                    f"{_format_quantity(material_usage.quantity_used)} {material_usage.usage_unit} requested "
                    f"(= {_format_quantity(quantity_to_deduct)} {stock.stock_unit})."
                ]
            }
        )

    stock.quantity = stock.quantity - quantity_to_deduct
    stock.save(update_fields=["quantity", "updated_at"])

    material_usage.stock_quantity_deducted = quantity_to_deduct
    material_usage.save(update_fields=["stock_quantity_deducted"])

    # The API response shows the stock entry of the usage: give it the fresh quantity.
    material_usage.inventory_stock = stock


def _format_quantity(quantity: Decimal) -> str:
    """
    Formats a quantity without trailing zeros.

    Example:
    - Decimal("1.875000") -> "1.875"
    - Decimal("2.000000") -> "2"
    """
    return f"{quantity.normalize():f}"


def _describe_stock_change(stock: InventoryStock, quantity_before: Decimal, with_stock_id: bool = False) -> str:
    """
    Builds the history text for one stock entry.

    Example:
    - "Stock: 2 -> 1.875 [box]."
    - "Stock #7: 3 -> 2.875 [box]." (with_stock_id=True, used when two entries changed)
    """
    stock_label = f"Stock #{stock.id}" if with_stock_id else "Stock"

    return (
        f"{stock_label}: {_format_quantity(quantity_before)} -> "
        f"{_format_quantity(stock.quantity)} {stock.stock_unit}."
    )
