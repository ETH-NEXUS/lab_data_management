import csv
import tempfile
from decimal import Decimal
from importlib import import_module
from pathlib import Path

from django.contrib.auth import get_user_model
from django.db import transaction
from django.test import TestCase
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APIClient

from core.models import Project
from inventory.dynamic_models import InventoryStock
from inventory.static_models import MaterialUnit
from inventory.stock_adjustment import DIRECTION_ADD, DIRECTION_REMOVE, adjust_stock_quantity

User = get_user_model()

# "import" is a Python keyword, so the package cannot be imported with a normal statement.
units = import_module("inventory.import.utils.units")
import_inventory_csv = import_module("inventory.import.services.inventory_csv_importer").import_inventory_csv

CSV_COLUMNS = [
    "Product Name",
    "Cat# Manufacturer",
    "Cat# Vendor",
    "Room",
    "Sector",
    "Item Type",
    "Single Pieces",
    "Units per Box",
    "Boxes in Stock",
    "Total Pieces",
    "Minimum Amount",
    "Inventory Status",
]


def make_row(product_name, item_type, single_pieces, units_per_box, boxes, total_pieces, minimum, sector="1.1"):
    """
    Builds one row the way the Excel export has it.

    Example:
    - make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96")
    """
    return {
        "Product Name": product_name,
        "Cat# Manufacturer": "",
        "Cat# Vendor": "",
        "Room": "C75",
        "Sector": sector,
        "Item Type": item_type,
        "Single Pieces": single_pieces,
        "Units per Box": units_per_box,
        "Boxes in Stock": boxes,
        "Total Pieces": total_pieces,
        "Minimum Amount": minimum,
        "Inventory Status": "",
    }


class PackagingUnitRuleTests(TestCase):
    """
    Covers when a material gets a packaging unit next to its base unit.
    """

    def test_whole_and_identical_packaging_gives_a_packaging_unit(self):
        rows = [
            make_row("Tubes", "tube", "50", "10", "1", "500", "100"),
            make_row("Tubes", "tube", "50", "10", "2", "1000", "100", sector="1.2"),
        ]

        packaging_unit = units.decide_packaging_unit(rows)

        self.assertEqual(packaging_unit["unit_name"], "box")
        self.assertEqual(packaging_unit["base_units_per_unit"], Decimal("500"))

    def test_tip_box_packaging_is_a_carton(self):
        rows = [make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96")]

        packaging_unit = units.decide_packaging_unit(rows)

        self.assertEqual(packaging_unit["unit_name"], "carton")
        self.assertEqual(packaging_unit["base_units_per_unit"], Decimal("24"))

    def test_fractional_packaging_gives_no_packaging_unit(self):
        # The lab writes an open box as a fraction: 10 x 0.7 = 7 tip boxes left.
        rows = [make_row("MCA96 Tips", "tip box", "10", "0.7", "1", "7", "7")]

        self.assertIsNone(units.decide_packaging_unit(rows))

    def test_packaging_that_differs_between_rows_gives_no_packaging_unit(self):
        rows = [
            make_row("LoBind Tubes", "tube", "250", "1", "1", "250", "150"),
            make_row("LoBind Tubes", "tube", "50", "1", "3", "150", "150", sector="1.2"),
        ]

        self.assertIsNone(units.decide_packaging_unit(rows))

    def test_empty_or_zero_packaging_gives_no_packaging_unit(self):
        self.assertIsNone(units.decide_packaging_unit([make_row("FBS", "reagent", "", "", "", "0", "1")]))
        self.assertIsNone(units.decide_packaging_unit([make_row("Pipette", "serological pipette", "50", "0", "1", "0", "1")]))

    def test_package_of_one_piece_gives_no_packaging_unit(self):
        rows = [make_row("Power cable", "spare part", "1", "1", "2", "2", "1")]

        self.assertIsNone(units.decide_packaging_unit(rows))

    def test_base_unit_of_tips_is_the_tip_box(self):
        rows = [make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96")]

        unit_plans = units.build_material_unit_plans(rows)

        self.assertEqual(unit_plans[("LiHa Tips", None, None)]["base_unit_name"], "tip box")


class ImportedQuantityTests(TestCase):
    """
    Imports a small file and checks the stock entries the way the stock table shows them.
    """

    def _import_rows(self, rows):
        with tempfile.TemporaryDirectory() as folder:
            csv_path = Path(folder) / "inventory.csv"
            with csv_path.open("w", encoding="utf-8", newline="") as csv_file:
                writer = csv.DictWriter(csv_file, fieldnames=CSV_COLUMNS, delimiter=";")
                writer.writeheader()
                writer.writerows(rows)

            return import_inventory_csv(csv_path)

    def _stock(self, product_name, sector_name="1.1"):
        return InventoryStock.objects.get(material__product_name=product_name, sector__name=sector_name)

    def test_quantity_and_minimum_are_total_pieces_and_minimum_amount_in_the_base_unit(self):
        self._import_rows([make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "50")])

        stock = self._stock("LiHa Tips")

        self.assertEqual(stock.quantity, Decimal("96"))
        self.assertEqual(stock.minimum_quantity, Decimal("50"))
        self.assertEqual(stock.stock_unit.unit.name, "tip box")
        self.assertTrue(stock.stock_unit.is_base_unit)
        self.assertEqual(stock.stock_unit.base_units_per_unit, Decimal("1"))
        self.assertEqual(stock.quantity_in_base_units, Decimal("96"))

    def test_total_pieces_wins_over_the_packaging_columns(self):
        # Excel row 33 of the lab file: 10 x 0.7 x 1 would be 7, the lab counted 6.
        self._import_rows([make_row("Filter Tips", "tip box", "10", "0.7", "1", "6", "7")])

        self.assertEqual(self._stock("Filter Tips").quantity, Decimal("6"))

    def test_status_follows_the_excel_rule(self):
        self._import_rows(
            [
                make_row("Enough", "plate", "10", "10", "1", "100", "100"),
                make_row("Low", "plate", "10", "9", "0.9", "81", "90"),
                make_row("Empty", "plate", "10", "10", "0", "0", "20"),
            ]
        )

        self.assertEqual(self._stock("Enough").inventory_status, "in stock")
        self.assertEqual(self._stock("Low").inventory_status, "low")
        self.assertEqual(self._stock("Empty").inventory_status, "out_of_stock")

    def test_every_row_of_a_material_keeps_its_own_quantity(self):
        # Before, the packaging of the last row overwrote the factor of the first row.
        self._import_rows(
            [
                make_row("LoBind Tubes", "tube", "250", "1", "1", "250", "150"),
                make_row("LoBind Tubes", "tube", "50", "1", "3", "150", "150", sector="1.2"),
            ]
        )

        self.assertEqual(self._stock("LoBind Tubes", "1.1").quantity, Decimal("250"))
        self.assertEqual(self._stock("LoBind Tubes", "1.2").quantity, Decimal("150"))
        self.assertEqual(MaterialUnit.objects.filter(material__product_name="LoBind Tubes").count(), 1)

    def test_material_units_with_and_without_packaging(self):
        self._import_rows(
            [
                make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96"),
                make_row("MCA96 Tips", "tip box", "10", "0.7", "1", "7", "7"),
            ]
        )

        carton = MaterialUnit.objects.get(material__product_name="LiHa Tips", unit__name="carton")
        tip_box = MaterialUnit.objects.get(material__product_name="LiHa Tips", unit__name="tip box")
        self.assertEqual(carton.base_units_per_unit, Decimal("24"))
        self.assertTrue(carton.is_order_unit)
        self.assertFalse(carton.is_stock_unit)
        self.assertTrue(tip_box.is_stock_unit)
        self.assertFalse(tip_box.is_order_unit)

        only_unit = MaterialUnit.objects.get(material__product_name="MCA96 Tips")
        self.assertEqual(only_unit.unit.name, "tip box")
        self.assertTrue(only_unit.is_order_unit)

    def test_importing_the_same_file_twice_changes_nothing(self):
        rows = [make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96")]

        self._import_rows(rows)
        self._import_rows(rows)

        self.assertEqual(InventoryStock.objects.count(), 1)
        self.assertEqual(MaterialUnit.objects.count(), 2)
        self.assertEqual(self._stock("LiHa Tips").quantity, Decimal("96"))

    def test_adjust_stock_converts_units_of_an_imported_stock_entry(self):
        self._import_rows([make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96")])
        stock = self._stock("LiHa Tips")
        carton = MaterialUnit.objects.get(material=stock.material, unit__name="carton")

        with transaction.atomic():
            adjust_stock_quantity(stock.id, DIRECTION_ADD, Decimal("2"), carton)
            adjust_stock_quantity(stock.id, DIRECTION_REMOVE, Decimal("10"), stock.stock_unit)

        stock.refresh_from_db()
        # 96 + 2 cartons of 24 - 10 tip boxes
        self.assertEqual(stock.quantity, Decimal("134"))

    def test_record_usage_converts_units_of_an_imported_stock_entry(self):
        self._import_rows([make_row("LiHa Tips", "tip box", "2", "12", "4", "96", "96")])
        stock = self._stock("LiHa Tips")
        carton = MaterialUnit.objects.get(material=stock.material, unit__name="carton")
        project = Project.objects.create(name="Import usage project")
        client = APIClient()
        client.force_authenticate(user=User.objects.create_user(username="import-usage-user", password="test-password"))

        def record_usage(quantity_used, usage_unit):
            payload = {
                "project_id": project.id,
                "inventory_stock_id": stock.id,
                "usage_unit_id": usage_unit.id,
                "quantity_used": quantity_used,
            }
            return client.post(reverse("inventory-material-usage-list"), payload, format="json")

        self.assertEqual(record_usage("1", carton).status_code, status.HTTP_201_CREATED)
        self.assertEqual(record_usage("5", stock.stock_unit).status_code, status.HTTP_201_CREATED)

        stock.refresh_from_db()
        # 96 - 1 carton of 24 - 5 tip boxes
        self.assertEqual(stock.quantity, Decimal("67"))
