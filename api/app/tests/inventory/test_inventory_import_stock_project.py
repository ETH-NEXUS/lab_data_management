import csv
import tempfile
from importlib import import_module
from pathlib import Path

from django.test import TestCase

from core.models import Project
from inventory.dynamic_models import InventoryStock, Order

# "import" is a Python keyword, so the package cannot be imported with a normal statement.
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


def make_row(product_name, project="", order_status="", who="", notes="", lot=""):
    """
    Builds one row the way the Excel export has it.

    Example:
    - make_row("Prime Tips", project="Aceto", notes="1 open box")
    """
    return {
        "Product Name": product_name,
        "Lot#": lot,
        "Room": "C75 (Consumable Storage)",
        "Sector": "5.1",
        "Item Type": "other",
        "Boxes in Stock": "3",
        "Total Pieces": "3",
        "Minimum Amount": "1",
        "Order Status": order_status,
        "Who Ordered": who,
        "Assigned Project": project,
        "Order Date": "",
        "Notes": notes,
    }


class ImportedStockProjectTests(TestCase):
    """
    The "Assigned Project" of a row goes into the project field of its stock
    entry. Only a name without a project in the app stays in the notes.
    """

    def setUp(self):
        self.aceto_project = Project.objects.create(name="Aceto")
        self.ruef_project = Project.objects.create(name="Ruef")

    def _import_rows(self, rows):
        """
        Imports the rows and returns the import report.
        """
        with tempfile.TemporaryDirectory() as folder:
            csv_path = Path(folder) / "inventory.csv"
            with csv_path.open("w", encoding="utf-8", newline="") as csv_file:
                writer = csv.DictWriter(csv_file, fieldnames=CSV_COLUMNS, delimiter=";")
                writer.writeheader()
                writer.writerows(rows)

            return import_inventory_csv(csv_path)

    def test_known_project_goes_into_the_field_and_not_into_the_notes(self):
        report = self._import_rows([make_row("Prime Tips", project="Aceto", notes="1 open box")])

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertEqual(stock.notes, "1 open box")
        self.assertEqual(report["unknown_projects"], {})

    def test_known_project_without_other_notes_leaves_the_notes_empty(self):
        self._import_rows([make_row("Prime Tips", project="Aceto")])

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertIsNone(stock.notes)

    def test_unknown_project_stays_in_the_notes_and_is_reported(self):
        report = self._import_rows([make_row("Prime Tips", project="Focal Biosciences", notes="1 open box")])

        stock = InventoryStock.objects.get()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "1 open box\nProject: Focal Biosciences")
        # The row has no order: the unknown name is reported all the same.
        self.assertEqual(report["unknown_projects"], {"Focal Biosciences": 1})

    def test_who_ordered_of_a_row_without_an_order_stays_in_the_notes(self):
        self._import_rows([make_row("Prime Tips", project="Aceto", who="SFH")])

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertEqual(stock.notes, "Who ordered: SFH")

    def test_row_with_an_order_sets_the_project_of_the_order_and_of_the_stock_entry(self):
        self._import_rows([make_row("Prime Tips", project="Aceto", order_status="product arrived")])

        self.assertEqual(Order.objects.get().project, self.aceto_project)
        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertIsNone(stock.notes)

    def test_row_without_a_project_leaves_the_field_empty(self):
        self._import_rows([make_row("Prime Tips", notes="1 open box")])

        stock = InventoryStock.objects.get()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "1 open box")

    def test_rows_of_one_material_with_different_lots_keep_their_own_projects(self):
        self._import_rows(
            [
                make_row("Prime Tips", project="Aceto", lot="6089"),
                make_row("Prime Tips", project="Ruef", lot="6090"),
                make_row("Prime Tips", lot="6091"),
            ]
        )

        project_by_lot = {stock.lot_number: stock.project for stock in InventoryStock.objects.all()}
        self.assertEqual(
            project_by_lot,
            {"6089": self.aceto_project, "6090": self.ruef_project, "6091": None},
        )

    def test_two_rows_added_up_with_different_projects_keep_the_first_project(self):
        report = self._import_rows(
            [
                make_row("Prime Tips", project="Aceto", lot="6092"),
                make_row("Prime Tips", project="Ruef", lot="6092"),
            ]
        )

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        # The second project is not lost: it stays as text and the row is listed for checking.
        self.assertEqual(stock.notes, "Project: Ruef")
        texts_to_check = [entry["text"] for entry in report["rows_to_check"]]
        self.assertIn(
            "project 'Ruef' was kept in the stock notes: the stock entry already has the project 'Aceto'",
            texts_to_check,
        )
        # "Ruef" exists in the app, so it is not an unknown project.
        self.assertEqual(report["unknown_projects"], {})

    def test_two_rows_added_up_with_the_same_project_are_not_reported(self):
        report = self._import_rows(
            [
                make_row("Prime Tips", project="Aceto", lot="6092"),
                make_row("Prime Tips", project="Aceto", lot="6092"),
            ]
        )

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertIsNone(stock.notes)
        texts_to_check = [entry["text"] for entry in report["rows_to_check"]]
        self.assertFalse(any("project" in text for text in texts_to_check), texts_to_check)

    def test_second_row_gives_its_project_to_an_entry_that_has_none(self):
        self._import_rows(
            [
                make_row("Prime Tips", lot="6092"),
                make_row("Prime Tips", project="Aceto", lot="6092"),
            ]
        )

        self.assertEqual(InventoryStock.objects.get().project, self.aceto_project)

    def test_importing_again_does_not_replace_a_project_set_in_the_app(self):
        rows = [make_row("Prime Tips", project="Aceto")]
        self._import_rows(rows)
        stock = InventoryStock.objects.get()
        stock.project = self.ruef_project
        stock.save()

        report = self._import_rows(rows)

        stock.refresh_from_db()
        self.assertEqual(stock.project, self.ruef_project)
        self.assertEqual(stock.notes, "Project: Aceto")
        texts_to_check = [entry["text"] for entry in report["rows_to_check"]]
        self.assertIn(
            "project 'Aceto' was kept in the stock notes: the stock entry already has the project 'Ruef'",
            texts_to_check,
        )

    def test_importing_the_same_file_twice_changes_nothing(self):
        rows = [make_row("Prime Tips", project="Aceto", notes="1 open box")]

        self._import_rows(rows)
        self._import_rows(rows)

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertEqual(stock.notes, "1 open box")
