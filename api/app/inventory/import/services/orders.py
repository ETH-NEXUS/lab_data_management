"""
Writes the order of one imported row to the database.

An order belongs to the stock entry of its row (`InventoryStock.source_order`).
That link is what marks an arrived order as already checked in, and it is how
the order is found again when the same file is imported a second time.
"""

from django.contrib.auth import get_user_model

from inventory.dynamic_models import Order

from ..utils.dates import parse_flexible_datetime
from ..utils.lookups import find_project_by_name, normalize_order_status
from ..utils.order_notes import describe_order_origin
from ..utils.parsing import merge_notes


def find_user_by_username(username):
    """
    Returns the user with this username, or None.
    """
    if not username:
        return None

    return get_user_model().objects.filter(username=username).first()


def save_order_for_stock(
    *,
    stock,
    order_unit,
    amount,
    order_status_text,
    order_date_text,
    who_ordered_text,
    project_text,
    notes,
    order_ids_of_this_import,
):
    """
    Creates or updates the order of one row and links the stock entry to it.

    "Who Ordered" and "Assigned Project" are free text in the Excel file.
    When no user or project with that name exists, the field stays empty and
    the text goes into the order notes ("Who ordered: AG; Project: Ruef"),
    so it can be corrected in the admin later.

    `order_ids_of_this_import` is a set the caller keeps for one import run.
    When two rows of the file were added up into one stock entry, the order of
    the second row is added to the order of the first.
    """
    who_ordered = find_user_by_username(who_ordered_text)
    project = find_project_by_name(project_text)

    text_without_user = None if who_ordered else who_ordered_text
    text_without_project = None if project else project_text
    order_notes = merge_notes(notes, describe_order_origin(text_without_user, text_without_project))

    order = stock.source_order

    if order is None:
        order = Order.objects.create(
            material=stock.material,
            order_unit=order_unit,
            amount=amount,
            # An empty date cell becomes the moment of the import: the model needs a date.
            order_date=parse_flexible_datetime(order_date_text),
            status=normalize_order_status(order_status_text),
            who_ordered=who_ordered,
            project=project,
            notes=order_notes,
        )
        # Only an arrived order is linked: its goods are already in this stock entry.
        # An order that is still on its way stays unlinked, so that it shows up
        # under "awaiting check-in" in the app once it arrives.
        if order.status == Order.STATUS_PRODUCT_ARRIVED:
            stock.source_order = order
            stock.save(update_fields=["source_order", "updated_at"])
        order_ids_of_this_import.add(order.id)
        return order

    if order.id in order_ids_of_this_import:
        order.amount = order.amount + amount
    else:
        order.amount = amount
        order.order_unit = order_unit
        order.status = normalize_order_status(order_status_text)
        order.who_ordered = who_ordered
        order.project = project
        if order_date_text:
            order.order_date = parse_flexible_datetime(order_date_text)

    order.notes = merge_notes(order.notes, order_notes)
    order.save()
    order_ids_of_this_import.add(order.id)

    return order
