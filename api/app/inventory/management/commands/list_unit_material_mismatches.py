from django.core.management.base import BaseCommand
from django.db.models import F

from inventory.dynamic_models import InventoryStock, Order


class Command(BaseCommand):
    help = (
        "List stock entries and orders whose unit is defined for a different material "
        "than the entry itself. Such a unit converts the quantity with the conversion "
        "factor of the other material. The command only reads: it changes nothing."
    )

    def handle(self, *args, **options):
        stocks = find_stocks_with_unit_of_another_material()
        orders = find_orders_with_unit_of_another_material()

        for stock in stocks:
            self.stdout.write(describe_mismatch("Stock entry", stock, stock.stock_unit))

        for order in orders:
            self.stdout.write(describe_mismatch("Order", order, order.order_unit))

        self.stdout.write(
            f"Found {len(stocks)} stock entries and {len(orders)} orders "
            "with a unit of another material. Nothing was changed."
        )


def find_stocks_with_unit_of_another_material():
    """
    Returns the stock entries whose stock unit belongs to another material.
    """
    return list(
        InventoryStock.objects
        .exclude(stock_unit__material_id=F("material_id"))
        .select_related("material", "stock_unit__unit", "stock_unit__material")
        .order_by("id")
    )


def find_orders_with_unit_of_another_material():
    """
    Returns the orders whose order unit belongs to another material.
    """
    return list(
        Order.objects
        .exclude(order_unit__material_id=F("material_id"))
        .select_related("material", "order_unit__unit", "order_unit__material")
        .order_by("id")
    )


def describe_mismatch(record_label, record, unit):
    """
    Builds one output line for a stock entry or an order.

    Returned example:
    - 'Stock entry 12: material "Gloves M" (id 3), unit [tip box] belongs to "Filter tips" (id 7)'
    """
    return (
        f'{record_label} {record.id}: material "{record.material.product_name}" (id {record.material_id}), '
        f'unit [{unit.unit.name}] belongs to "{unit.material.product_name}" (id {unit.material_id})'
    )
