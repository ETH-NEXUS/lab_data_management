from io import StringIO

from django.core.management import call_command
from django.test import TestCase

from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.static_models import MaterialMaster, MaterialUnit, UnitOfMeasure

NOTHING_FOUND = "Found 0 stock entries and 0 orders with a unit of another material. Nothing was changed.\n"


class ListUnitMaterialMismatchesTests(TestCase):
    """
    The command lists stock entries and orders with a unit of another material.

    Such rows are created here with objects.create(): it skips the validation that
    the admin and the API run, the same way old or imported rows could have.
    """

    def setUp(self):
        self.gloves = MaterialMaster.objects.create(product_name="Gloves M")
        self.gloves_box_unit = MaterialUnit.objects.create(
            material=self.gloves,
            unit=UnitOfMeasure.objects.create(name="box"),
            base_units_per_unit="100",
        )

        self.tips = MaterialMaster.objects.create(product_name="Filter tips")
        self.tips_box_unit = MaterialUnit.objects.create(
            material=self.tips,
            unit=UnitOfMeasure.objects.create(name="tip box"),
            base_units_per_unit="96",
        )

        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="6.3")

    def create_gloves_stock(self, stock_unit):
        return InventoryStock.objects.create(
            material=self.gloves,
            sector=self.sector,
            stock_unit=stock_unit,
            quantity="2",
            minimum_quantity="1",
        )

    def create_gloves_order(self, order_unit):
        return Order.objects.create(
            material=self.gloves,
            order_unit=order_unit,
            amount="1",
            order_date="2026-12-08T00:00:00Z",
        )

    def run_command(self):
        output = StringIO()
        call_command("list_unit_material_mismatches", stdout=output)
        return output.getvalue()

    def test_nothing_is_listed_when_all_units_match(self):
        self.create_gloves_stock(self.gloves_box_unit)
        self.create_gloves_order(self.gloves_box_unit)

        self.assertEqual(self.run_command(), NOTHING_FOUND)

    def test_stock_and_order_with_unit_of_another_material_are_listed(self):
        self.create_gloves_stock(self.gloves_box_unit)
        self.create_gloves_order(self.gloves_box_unit)
        wrong_stock = self.create_gloves_stock(self.tips_box_unit)
        wrong_order = self.create_gloves_order(self.tips_box_unit)

        output = self.run_command()

        expected_output = (
            f'Stock entry {wrong_stock.id}: material "Gloves M" (id {self.gloves.id}), '
            f'unit [tip box] belongs to "Filter tips" (id {self.tips.id})\n'
            f'Order {wrong_order.id}: material "Gloves M" (id {self.gloves.id}), '
            f'unit [tip box] belongs to "Filter tips" (id {self.tips.id})\n'
            "Found 1 stock entries and 1 orders with a unit of another material. Nothing was changed.\n"
        )
        self.assertEqual(output, expected_output)

    def test_command_changes_nothing(self):
        wrong_stock = self.create_gloves_stock(self.tips_box_unit)
        wrong_order = self.create_gloves_order(self.tips_box_unit)
        stock_updated_at = wrong_stock.updated_at
        order_updated_at = wrong_order.updated_at

        self.run_command()

        wrong_stock.refresh_from_db()
        wrong_order.refresh_from_db()
        self.assertEqual(wrong_stock.stock_unit, self.tips_box_unit)
        self.assertEqual(wrong_order.order_unit, self.tips_box_unit)
        self.assertEqual(wrong_stock.updated_at, stock_updated_at)
        self.assertEqual(wrong_order.updated_at, order_updated_at)
