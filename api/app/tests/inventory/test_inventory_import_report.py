import csv
import tempfile
from datetime import date
from importlib import import_module
from io import StringIO
from pathlib import Path

from django.core.management import call_command
from django.core.management.base import CommandError
from django.test import TestCase

from inventory.dynamic_models import InventoryStock, Order

# "import" is a Python keyword, so the package cannot be imported with a normal statement.
dates = import_module("inventory.import.utils.dates")
row_checks = import_module("inventory.import.utils.row_checks")
import_inventory_csv = import_module("inventory.import.services.inventory_csv_importer").import_inventory_csv

CSV_COLUMNS = [
    "Product Name",
    "Expiry Date",
    "Room",
    "Sector",
    "Item Type",
    "Single Pieces",
    "Units per Box",
    "Boxes in Stock",
    "Total Pieces",
    "Minimum Amount",
    "Inventory Status",
    "Order Status",
    "Who Ordered",
    "Assigned Project",
]


def make_row(product_name="Tubes", **changes):
    """
    Builds one correct row the way the Excel export has it; `changes` replace single cells.

    Example:
    - make_row("Tubes", **{"Expiry Date": "a"})
    """
    row = {
        "Product Name": product_name,
        "Expiry Date": "",
        "Room": "C75 (Consumable Storage)",
        "Sector": "4.2",
        "Item Type": "tube",
        "Single Pieces": "50",
        "Units per Box": "1",
        "Boxes in Stock": "3",
        "Total Pieces": "150",
        "Minimum Amount": "100",
        "Inventory Status": "in stock",
        "Order Status": "",
        "Who Ordered": "",
        "Assigned Project": "",
    }
    row.update(changes)
    return row


def write_csv(folder, rows):
    csv_path = Path(folder) / "inventory.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as csv_file:
        writer = csv.DictWriter(csv_file, fieldnames=CSV_COLUMNS, delimiter=";")
        writer.writeheader()
        writer.writerows(rows)
    return csv_path


class ExpiryDateRuleTests(TestCase):
    """
    Covers every expiry date format of the lab file.
    """

    def test_full_dates_are_kept(self):
        self.assertEqual(dates.parse_flexible_date("27.07.2028"), date(2028, 7, 27))
        self.assertEqual(dates.parse_flexible_date("2023-01-28"), date(2023, 1, 28))
        self.assertEqual(dates.parse_flexible_date("20280610"), date(2028, 6, 10))

    def test_month_and_year_give_the_last_day_of_the_month(self):
        self.assertEqual(dates.parse_flexible_date("2019-11"), date(2019, 11, 30))
        self.assertEqual(dates.parse_flexible_date("06/2030"), date(2030, 6, 30))
        self.assertEqual(dates.parse_flexible_date("Sep 28"), date(2028, 9, 30))
        self.assertEqual(dates.parse_flexible_date("Dez 28"), date(2028, 12, 31))
        self.assertEqual(dates.parse_flexible_date("Mär 28"), date(2028, 3, 31))
        # February of a leap year
        self.assertEqual(dates.parse_flexible_date("2028-02"), date(2028, 2, 29))

    def test_text_that_is_no_date_gives_no_date(self):
        self.assertIsNone(dates.parse_flexible_date("a"))
        self.assertIsNone(dates.parse_flexible_date(""))


class RowCheckRuleTests(TestCase):
    """
    Covers what the import report asks the lab to check in a row.
    """

    def test_correct_row_has_no_problems(self):
        self.assertEqual(row_checks.find_row_problems(make_row()), [])

    def test_open_box_written_as_fraction_is_no_problem(self):
        row = make_row(**{"Single Pieces": "30", "Units per Box": "1.666666667", "Boxes in Stock": "1", "Total Pieces": "50"})

        self.assertEqual(row_checks.find_row_problems(row), [])

    def test_row_without_sector(self):
        problems = row_checks.find_row_problems(make_row(Sector=""))

        self.assertEqual(problems, ["no sector: stored in sector 'unsorted'"])

    def test_expiry_date_that_was_not_understood(self):
        problems = row_checks.find_row_problems(make_row(**{"Expiry Date": "a"}))

        self.assertEqual(problems, ["expiry date 'a' was not understood: stored without expiry date"])

    def test_total_pieces_that_is_not_the_product_of_the_packaging_columns(self):
        row = make_row(**{"Single Pieces": "10", "Units per Box": "0.7", "Boxes in Stock": "1", "Total Pieces": "6"})

        self.assertEqual(
            row_checks.find_row_problems(row),
            ["Total Pieces 6 is not Single Pieces x Units per Box x Boxes in Stock (= 7): Total Pieces was stored"],
        )

    def test_empty_packaging_columns(self):
        row = make_row(**{"Single Pieces": "", "Units per Box": "", "Boxes in Stock": "", "Total Pieces": "1"})

        self.assertEqual(
            row_checks.find_row_problems(row),
            ["packaging columns are empty: Total Pieces 1 was stored as it is"],
        )

    def test_empty_minimum_amount(self):
        problems = row_checks.find_row_problems(make_row(**{"Minimum Amount": ""}))

        self.assertEqual(problems, ["Minimum Amount is empty: stored as 0"])

    def test_tip_box_row_counted_in_single_tips(self):
        row = make_row(
            **{"Item Type": "tip box", "Single Pieces": "384", "Units per Box": "10", "Boxes in Stock": "7", "Total Pieces": "26880"}
        )

        self.assertEqual(
            row_checks.find_row_problems(row),
            ["Total Pieces 26880 looks like single tips: stored as 26880 tip boxes"],
        )

    def test_status_comparison_with_the_excel_column(self):
        self.assertEqual(row_checks.compare_status_with_excel(make_row()), "equal")
        self.assertEqual(
            row_checks.compare_status_with_excel(make_row(**{"Total Pieces": "81", "Inventory Status": "low"})),
            "equal",
        )
        self.assertEqual(
            row_checks.compare_status_with_excel(make_row(**{"Total Pieces": "0", "Inventory Status": "low"})),
            "out_of_stock",
        )
        self.assertEqual(
            row_checks.compare_status_with_excel(make_row(**{"Total Pieces": "81", "Inventory Status": "in stock"})),
            "different",
        )


class ImportReportTests(TestCase):
    """
    Imports a small file and checks the report the command prints.
    """

    ROWS = [
        make_row("Tubes"),
        make_row("Plates", Sector="", **{"Expiry Date": "a"}),
        make_row("Tubing", **{"Item Type": "accessory", "Single Pieces": "1", "Total Pieces": "3", "Minimum Amount": "0"}),
        make_row("Tubing", **{"Item Type": "accessory", "Single Pieces": "1", "Total Pieces": "3", "Minimum Amount": "0"}),
        make_row("Gloves", **{"Total Pieces": "0", "Boxes in Stock": "0", "Inventory Status": "low", "Order Status": "ordered", "Who Ordered": "DK", "Assigned Project": "Ruef"}),
        make_row("Towels", Sector="6.6", **{"Order Status": "product arrived", "Who Ordered": "DK"}),
    ]

    def test_report_counts_what_was_written(self):
        with tempfile.TemporaryDirectory() as folder:
            report = import_inventory_csv(write_csv(folder, self.ROWS))

        self.assertEqual(report["imported_rows"], 6)
        self.assertEqual(
            report["written"],
            {"materials": 5, "stock_entries": 5, "orders": 2, "rooms": 1, "sectors": 3},
        )
        self.assertEqual(report["status_check"], {"equal": 5, "out_of_stock": 1, "different": 0})
        self.assertEqual(report["unknown_users"], {"DK": 2})
        self.assertEqual(report["unknown_projects"], {"Ruef": 1})

    def test_report_lists_the_excel_rows_to_check(self):
        with tempfile.TemporaryDirectory() as folder:
            report = import_inventory_csv(write_csv(folder, self.ROWS))

        # The header is Excel row 1, so "Plates" is row 3 and the second "Tubing" is row 5.
        self.assertEqual(
            report["rows_to_check"],
            [
                {"excel_row": 3, "text": "no sector: stored in sector 'unsorted'"},
                {"excel_row": 3, "text": "expiry date 'a' was not understood: stored without expiry date"},
                {"excel_row": 5, "text": "same material, place, lot and expiry as row 4: added to that stock entry"},
            ],
        )

    def test_command_prints_the_report(self):
        output = StringIO()
        with tempfile.TemporaryDirectory() as folder:
            call_command("import_inventory_from_csv", str(write_csv(folder, self.ROWS)), stdout=output)

        text = output.getvalue()
        self.assertIn("Written: 5 materials, 5 stock entries, 2 orders, 1 rooms, 3 sectors", text)
        self.assertIn("5 equal, 1 'out of stock' (Total Pieces is 0), 0 different", text)
        self.assertIn("  DK: 2 orders", text)
        self.assertIn("  Ruef: 1 orders", text)
        self.assertIn("  row 3: no sector: stored in sector 'unsorted'", text)
        self.assertEqual(InventoryStock.objects.count(), 5)

    def test_dry_run_prints_the_report_and_writes_nothing(self):
        output = StringIO()
        with tempfile.TemporaryDirectory() as folder:
            call_command("import_inventory_from_csv", str(write_csv(folder, self.ROWS)), "--dry-run", stdout=output)

        self.assertIn("Written: 5 materials, 5 stock entries, 2 orders, 1 rooms, 3 sectors", output.getvalue())
        self.assertEqual(InventoryStock.objects.count(), 0)
        self.assertEqual(Order.objects.count(), 0)

    def test_command_refuses_to_import_into_an_inventory_that_is_not_empty(self):
        with tempfile.TemporaryDirectory() as folder:
            csv_path = str(write_csv(folder, self.ROWS))
            call_command("import_inventory_from_csv", csv_path, stdout=StringIO())

            with self.assertRaises(CommandError):
                call_command("import_inventory_from_csv", csv_path, stdout=StringIO())

        self.assertEqual(InventoryStock.objects.count(), 5)
