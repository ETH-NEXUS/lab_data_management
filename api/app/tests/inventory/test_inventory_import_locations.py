import csv
import tempfile
from decimal import Decimal
from importlib import import_module
from pathlib import Path

from django.test import TestCase

from inventory.dynamic_models import InventoryStock, Room, Sector

# "import" is a Python keyword, so the package cannot be imported with a normal statement.
locations = import_module("inventory.import.utils.locations")
import_inventory_csv = import_module("inventory.import.services.inventory_csv_importer").import_inventory_csv

CSV_COLUMNS = ["Product Name", "Lot#", "Room", "Sector", "Item Type", "Total Pieces", "Minimum Amount", "Notes"]


def make_row(product_name, room, sector, total_pieces="1", minimum="0", notes="", lot=""):
    """
    Builds one row the way the Excel export has it.

    Example:
    - make_row("Stackers", "C41 (Device Storage)", "1.5;2.6")
    """
    return {
        "Product Name": product_name,
        "Lot#": lot,
        "Room": room,
        "Sector": sector,
        "Item Type": "accessory",
        "Total Pieces": total_pieces,
        "Minimum Amount": minimum,
        "Notes": notes,
    }


class LocationTextRuleTests(TestCase):
    """
    Covers how the Excel room and sector cells are read.
    """

    def test_room_text_is_split_into_code_and_description(self):
        self.assertEqual(
            locations.split_room_text("C75 (Consumable Storage)"),
            {"name": "C75", "description": "Consumable Storage"},
        )

    def test_room_text_without_description_stays_the_name(self):
        self.assertEqual(locations.split_room_text("C75"), {"name": "C75", "description": ""})

    def test_empty_room_text_gives_no_room(self):
        self.assertIsNone(locations.split_room_text("  "))

    def test_sector_text_with_several_sectors_is_split(self):
        self.assertEqual(locations.split_sector_text("1.5;2.6"), ["1.5", "2.6"])
        self.assertEqual(locations.split_sector_text("11.2"), ["11.2"])

    def test_empty_sector_text_gives_the_unsorted_sector(self):
        self.assertEqual(locations.split_sector_text(""), ["unsorted"])


class ImportedLocationTests(TestCase):
    """
    Imports a small file and checks rooms, sectors and stock entries.
    """

    def _import_rows(self, rows):
        with tempfile.TemporaryDirectory() as folder:
            csv_path = Path(folder) / "inventory.csv"
            with csv_path.open("w", encoding="utf-8", newline="") as csv_file:
                writer = csv.DictWriter(csv_file, fieldnames=CSV_COLUMNS, delimiter=";")
                writer.writeheader()
                writer.writerows(rows)

            return import_inventory_csv(csv_path)

    def test_room_gets_code_as_name_and_text_as_description(self):
        self._import_rows(
            [
                make_row("Tubing", "C41 (Device Storage)", "2.2"),
                make_row("Cable", "C41 (Device Storage)", "2.3"),
            ]
        )

        room = Room.objects.get()
        self.assertEqual(room.name, "C41")
        self.assertEqual(room.description, "Device Storage")

    def test_description_written_in_the_app_is_kept(self):
        Room.objects.create(name="C41", description="Robot room")

        self._import_rows([make_row("Tubing", "C41 (Device Storage)", "2.2")])

        self.assertEqual(Room.objects.get().description, "Robot room")

    def test_several_sectors_become_main_and_additional_sectors(self):
        self._import_rows([make_row("Stackers", "C41 (Device Storage)", "1.5;2.6", total_pieces="21")])

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.sector.name, "1.5")
        self.assertEqual([sector.name for sector in stock.additional_sectors.all()], ["2.6"])
        self.assertEqual(stock.quantity, Decimal("21"))
        self.assertFalse(Sector.objects.filter(name="1.5;2.6").exists())

    def test_row_without_sector_goes_to_the_unsorted_sector_of_its_room(self):
        self._import_rows([make_row("LN tank lids", "A88 (Liquid Nitrogen Room)", "", total_pieces="2")])

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.sector.name, "unsorted")
        self.assertEqual(stock.sector.room.name, "A88")
        self.assertEqual(stock.quantity, Decimal("2"))

    def test_two_rows_for_the_same_stock_entry_are_added_up(self):
        # Excel rows 254 and 256 of the lab file: same material, place, lot and expiry.
        rows = [
            make_row("Supply Tubing", "C41 (Device Storage)", "2.2", notes="Used with PBS and water"),
            make_row("Supply Tubing", "C41 (Device Storage)", "2.2", notes="In BioTek Accessories box"),
        ]

        self._import_rows(rows)

        stock = InventoryStock.objects.get()
        self.assertEqual(stock.quantity, Decimal("2"))
        self.assertEqual(stock.notes, "Used with PBS and water\nIn BioTek Accessories box")

        # Importing the file again must not add the rows a second time.
        self._import_rows(rows)

        stock.refresh_from_db()
        self.assertEqual(InventoryStock.objects.count(), 1)
        self.assertEqual(stock.quantity, Decimal("2"))
        self.assertEqual(stock.notes, "Used with PBS and water\nIn BioTek Accessories box")

    def test_rows_with_different_lots_stay_separate_stock_entries(self):
        self._import_rows(
            [
                make_row("Prime Tips", "C75 (Consumable Storage)", "5.1", lot="6089"),
                make_row("Prime Tips", "C75 (Consumable Storage)", "5.1", lot="6090"),
            ]
        )

        self.assertEqual(InventoryStock.objects.count(), 2)
