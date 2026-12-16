"""
Writes the stock entry of one imported row to the database.
"""

from inventory.dynamic_models import InventoryStock

from ..utils.parsing import merge_notes


def save_stock_entry(
    *,
    material,
    location,
    stock_unit,
    quantity,
    minimum_quantity,
    lot_number,
    expiry_date,
    notes,
    stock_ids_of_this_import,
):
    """
    Creates or updates the stock entry of one row.

    `location` comes from `save_location`, e.g.
    {"sector": <Sector>, "additional_sectors": [<Sector>]}.

    A stock entry is recognised by material, sector, unit, lot and expiry date.
    Importing the same file again therefore updates the same entry.

    `stock_ids_of_this_import` is a set the caller keeps for one import run.
    When two rows of the file describe the same stock entry (same material,
    place, lot and expiry), the second row is added to the first:
    the quantities are summed and both notes are kept.
    """
    stock, created = InventoryStock.objects.get_or_create(
        material=material,
        sector=location["sector"],
        stock_unit=stock_unit,
        lot_number=lot_number,
        expiry_date=expiry_date,
        defaults={
            "quantity": quantity,
            "minimum_quantity": minimum_quantity,
            "notes": notes,
        },
    )

    if not created:
        if stock.id in stock_ids_of_this_import:
            stock.quantity = stock.quantity + quantity
            stock.minimum_quantity = max(stock.minimum_quantity, minimum_quantity)
        else:
            stock.quantity = quantity
            stock.minimum_quantity = minimum_quantity

        # Notes written in the app or by an earlier import are kept.
        stock.notes = merge_notes(stock.notes, notes)
        stock.save(update_fields=["quantity", "minimum_quantity", "notes", "updated_at"])

    stock.additional_sectors.add(*location["additional_sectors"])
    stock_ids_of_this_import.add(stock.id)

    return stock
