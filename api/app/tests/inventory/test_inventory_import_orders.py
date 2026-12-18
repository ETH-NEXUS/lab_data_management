import csv
import tempfile
from datetime import date
from decimal import Decimal
from importlib import import_module
from pathlib import Path

from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse
from django.utils import timezone
from rest_framework.test import APIClient

from core.models import Project
from inventory.dynamic_models import InventoryStock, Order

User = get_user_model()

# "import" is a Python keyword, so the package cannot be imported with a normal statement.
order_notes = import_module("inventory.import.utils.order_notes")
import_inventory_csv = import_module("inventory.import.services.inventory_csv_importer").import_inventory_csv

CSV_COLUMNS = [
    "Product Name",
    "Lot#",
    "Room",
    "Sector",
    "Item Type",
    "Boxes in Stock",
    "Total Pieces",
    "Minimum Amount",
    "Order Status",
    "Who Ordered",
    "Assigned Project",
    "Order Date",
    "Notes",
]


def make_row(product_name, order_status="", who="", project="", order_date="", notes="", lot="", sector="5.1"):
    """
    Builds one row the way the Excel export has it.

    Example:
    - make_row("Prime Tips", order_status="product arrived", who="AG", order_date="20.11.2026")
    """
    return {
        "Product Name": product_name,
        "Lot#": lot,
        "Room": "C75 (Consumable Storage)",
        "Sector": sector,
        "Item Type": "other",
        "Boxes in Stock": "3",
        "Total Pieces": "3",
        "Minimum Amount": "1",
        "Order Status": order_status,
        "Who Ordered": who,
        "Assigned Project": project,
        "Order Date": order_date,
        "Notes": notes,
    }


class OrderOriginNoteTests(TestCase):
    """
    Covers the note line that keeps the Excel texts.
    """

    def test_note_line_for_each_combination(self):
        self.assertEqual(order_notes.describe_order_origin("AG", "Ruef"), "Who ordered: AG; Project: Ruef")
        self.assertEqual(order_notes.describe_order_origin("AG", None), "Who ordered: AG")
        self.assertEqual(order_notes.describe_order_origin(None, "Ruef"), "Project: Ruef")
        self.assertIsNone(order_notes.describe_order_origin(None, None))


class ImportedOrderTests(TestCase):
    """
    Imports a small file and checks the orders and their stock entries.
    """

    def _import_rows(self, rows):
        with tempfile.TemporaryDirectory() as folder:
            csv_path = Path(folder) / "inventory.csv"
            with csv_path.open("w", encoding="utf-8", newline="") as csv_file:
                writer = csv.DictWriter(csv_file, fieldnames=CSV_COLUMNS, delimiter=";")
                writer.writeheader()
                writer.writerows(rows)

            return import_inventory_csv(csv_path)

    def test_stock_entry_is_linked_to_the_order_of_its_row(self):
        self._import_rows([make_row("Prime Tips", order_status="product arrived", order_date="20.11.2026")])

        order = Order.objects.get()
        stock = InventoryStock.objects.get()
        self.assertEqual(stock.source_order, order)
        self.assertEqual(order.status, Order.STATUS_PRODUCT_ARRIVED)
        self.assertEqual(order.order_date.date(), date(2026, 11, 20))

    def test_arrived_order_does_not_wait_for_check_in(self):
        self._import_rows([make_row("Prime Tips", order_status="product arrived", order_date="20.11.2026")])
        client = APIClient()
        client.force_authenticate(user=User.objects.create_user(username="import-order-user", password="test-password"))

        response = client.get(reverse("inventory-order-awaiting-check-in"))

        self.assertEqual(response.status_code, 200)
        self.assertNotContains(response, "Prime Tips")

    def test_ordered_order_is_not_linked_and_waits_for_check_in_once_it_arrives(self):
        self._import_rows([make_row("Gloves", order_status="ordered", order_date="08.12.2026")])
        client = APIClient()
        client.force_authenticate(user=User.objects.create_user(username="import-order-user", password="test-password"))

        order = Order.objects.get()
        self.assertEqual(order.status, Order.STATUS_ORDERED)
        self.assertIsNone(InventoryStock.objects.get().source_order)

        order.status = Order.STATUS_PRODUCT_ARRIVED
        order.save()
        response = client.get(reverse("inventory-order-awaiting-check-in"))

        self.assertContains(response, "Gloves")

    def test_unknown_user_and_project_go_into_the_order_notes(self):
        self._import_rows(
            [make_row("Prime Tips", order_status="ordered", who="AG", project="Ruef", notes="2 boxes open")]
        )

        order = Order.objects.get()
        self.assertIsNone(order.who_ordered)
        self.assertIsNone(order.project)
        self.assertEqual(order.notes, "2 boxes open\nWho ordered: AG; Project: Ruef")

    def test_known_user_and_project_are_stored_and_not_written_into_the_notes(self):
        user = User.objects.create_user(username="AG", password="test-password")
        project = Project.objects.create(name="2026_snl_riniker_kinaseselectivity")

        self._import_rows(
            [make_row("Prime Tips", order_status="ordered", who="AG", project="2026_snl_riniker_kinaseselectivity")]
        )

        order = Order.objects.get()
        self.assertEqual(order.who_ordered, user)
        self.assertEqual(order.project, project)
        self.assertIsNone(order.notes)

    def test_only_the_unknown_value_goes_into_the_notes(self):
        User.objects.create_user(username="AG", password="test-password")

        self._import_rows([make_row("Prime Tips", order_status="ordered", who="AG", project="Ruef")])

        self.assertEqual(Order.objects.get().notes, "Project: Ruef")

    def test_rows_of_one_material_keep_separate_orders(self):
        # Before, rows with the same material, amount, date and status became one order.
        self._import_rows(
            [
                make_row("Prime Tips", order_status="product arrived", who="AG", order_date="20.11.2026", lot="6089"),
                make_row("Prime Tips", order_status="product arrived", who="AG", order_date="20.11.2026", lot="6090"),
            ]
        )

        self.assertEqual(Order.objects.count(), 2)
        self.assertEqual(InventoryStock.objects.filter(source_order__isnull=False).count(), 2)

    def test_row_without_order_status_gets_no_order_and_keeps_the_texts_in_the_stock_notes(self):
        self._import_rows([make_row("Wide Bore Tips", who="SFH", project="Focal Biosciences", notes="1 open box")])

        self.assertEqual(Order.objects.count(), 0)
        stock = InventoryStock.objects.get()
        self.assertEqual(stock.notes, "1 open box\nWho ordered: SFH; Project: Focal Biosciences")

    def test_project_of_a_row_with_an_order_also_goes_to_the_stock_entry(self):
        project = Project.objects.create(name="2026_snl_riniker_kinaseselectivity")
        rows = [
            make_row(
                "Prime Tips",
                order_status="product arrived",
                who="AG",
                project="2026_snl_riniker_kinaseselectivity",
                order_date="20.11.2026",
                notes="1 open box",
            )
        ]

        self._import_rows(rows)
        self._import_rows(rows)

        stock = InventoryStock.objects.get()
        order = Order.objects.get()
        # The project is stored in the field of the stock entry, not in its notes.
        self.assertEqual(stock.project, project)
        self.assertEqual(stock.notes, "1 open box")
        self.assertEqual(order.project, project)
        self.assertEqual(order.notes, "1 open box\nWho ordered: AG")

    def test_order_without_date_gets_the_import_date_and_keeps_it(self):
        rows = [make_row("Gloves", order_status="product arrived", who="DK")]

        before_import = timezone.now()
        self._import_rows(rows)
        first_date = Order.objects.get().order_date
        self.assertGreaterEqual(first_date, before_import)

        self._import_rows(rows)
        self.assertEqual(Order.objects.get().order_date, first_date)

    def test_importing_the_same_file_twice_changes_nothing(self):
        rows = [
            make_row("Prime Tips", order_status="product arrived", who="AG", project="Ruef", order_date="20.11.2026"),
            make_row("Gloves", order_status="product arrived", who="DK"),
        ]

        self._import_rows(rows)
        self._import_rows(rows)

        self.assertEqual(Order.objects.count(), 2)
        self.assertEqual(InventoryStock.objects.count(), 2)
        order = Order.objects.get(material__product_name="Prime Tips")
        self.assertEqual(order.notes, "Who ordered: AG; Project: Ruef")
        self.assertEqual(order.amount, Decimal("3"))

    def test_two_rows_added_up_into_one_stock_entry_give_one_order_with_both_amounts(self):
        rows = [
            make_row("Prime Tips", order_status="product arrived", order_date="20.11.2026", lot="6092"),
            make_row("Prime Tips", order_status="product arrived", order_date="20.11.2026", lot="6092"),
        ]

        self._import_rows(rows)
        self._import_rows(rows)

        self.assertEqual(InventoryStock.objects.get().quantity, Decimal("6"))
        self.assertEqual(Order.objects.get().amount, Decimal("6"))
