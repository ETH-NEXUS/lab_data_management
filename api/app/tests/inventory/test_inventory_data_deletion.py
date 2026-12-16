from datetime import datetime
from io import StringIO

from django.contrib.auth import get_user_model
from django.core.management import call_command
from django.core.management.base import CommandError
from django.db import connection
from django.test import TestCase

from core.models import Experiment, Project
from inventory.dynamic_models import (
    InventoryDashboardTile,
    InventoryDashboardTilePreference,
    InventoryStock,
    InventoryStockTablePreference,
    MaterialUsage,
    Order,
    Room,
    Sector,
)
from inventory.history_models import InventoryChangeRecord
from inventory.inventory_data_deletion import count_inventory_data, delete_inventory_data
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class InventoryDataDeletionTests(TestCase):
    """
    One small but complete inventory: a material with a unit, a stock entry in two
    sectors that came from an order, a usage on a project and a history record.
    """

    def setUp(self):
        self.user = User.objects.create_user(username="deletion-user", password="test-password")
        self.project = Project.objects.create(name="Deletion project")
        self.experiment = Experiment.objects.create(name="Deletion experiment", project=self.project)

        self.item_type = ItemType.objects.create(name="Consumable")
        self.unit_of_measure = UnitOfMeasure.objects.create(name="piece")
        self.material = MaterialMaster.objects.create(product_name="Filter tips", item_type=self.item_type)
        self.material_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=self.unit_of_measure,
            base_units_per_unit="1",
            is_base_unit=True,
            is_stock_unit=True,
            is_order_unit=True,
        )

        self.room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=self.room, name="3.1")
        self.second_sector = Sector.objects.create(room=self.room, name="3.2")

        self.order = Order.objects.create(
            material=self.material,
            order_unit=self.material_unit,
            amount="2",
            order_date=datetime(2026, 12, 1),
            who_ordered=self.user,
            project=self.project,
        )
        self.stock = InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.material_unit,
            quantity="2",
            minimum_quantity="1",
            source_order=self.order,
        )
        self.stock.additional_sectors.add(self.second_sector)
        self.stock.favorite_users.add(self.user)

        self.usage = MaterialUsage.objects.create(
            project=self.project,
            experiment=self.experiment,
            inventory_stock=self.stock,
            usage_unit=self.material_unit,
            quantity_used="1",
        )
        InventoryChangeRecord.objects.create(
            performed_action=InventoryChangeRecord.ACTION_STOCK_CREATED,
            performed_by=self.user,
            inventory_stock=self.stock,
        )

        self.table_preference = InventoryStockTablePreference.objects.create(user=self.user)
        # The dashboard tiles are created by a migration, so one already exists here.
        self.tile = InventoryDashboardTile.objects.first()
        self.tile_preference = InventoryDashboardTilePreference.objects.create(
            user=self.user,
            tile=self.tile,
            position=1,
        )

    def test_count_shows_what_would_be_deleted(self):
        counts = count_inventory_data()

        self.assertEqual(
            counts,
            {
                "History records": 1,
                "Material usages": 1,
                "Stock entries": 1,
                "Orders": 1,
                "Sectors": 2,
                "Rooms": 1,
                "Material units": 1,
                "Materials": 1,
            },
        )

    def test_delete_removes_all_inventory_data(self):
        deleted_counts = delete_inventory_data()

        self.assertEqual(deleted_counts["Stock entries"], 1)
        self.assertEqual(deleted_counts["Sectors"], 2)
        for count in count_inventory_data().values():
            self.assertEqual(count, 0)

    def test_delete_keeps_everything_outside_the_inventory_data(self):
        delete_inventory_data()

        self.assertTrue(User.objects.filter(pk=self.user.pk).exists())
        self.assertTrue(Project.objects.filter(pk=self.project.pk).exists())
        self.assertTrue(Experiment.objects.filter(pk=self.experiment.pk).exists())

    def test_delete_keeps_lookups_tiles_and_user_preferences(self):
        tile_count_before = InventoryDashboardTile.objects.count()

        delete_inventory_data()

        self.assertTrue(ItemType.objects.filter(pk=self.item_type.pk).exists())
        self.assertTrue(UnitOfMeasure.objects.filter(pk=self.unit_of_measure.pk).exists())
        self.assertEqual(InventoryDashboardTile.objects.count(), tile_count_before)
        self.assertTrue(InventoryStockTablePreference.objects.filter(pk=self.table_preference.pk).exists())
        self.assertTrue(InventoryDashboardTilePreference.objects.filter(pk=self.tile_preference.pk).exists())

    def test_command_without_delete_option_changes_nothing(self):
        output = StringIO()

        call_command("delete_inventory_data", stdout=output)

        self.assertEqual(InventoryStock.objects.count(), 1)
        self.assertEqual(MaterialMaster.objects.count(), 1)
        self.assertIn("Nothing is deleted", output.getvalue())
        self.assertIn("Stock entries: 1", output.getvalue())

    def test_command_with_dry_run_changes_nothing_even_with_delete(self):
        output = StringIO()

        call_command(
            "delete_inventory_data",
            "--delete",
            "--dry-run",
            "--database-name",
            connection.settings_dict["NAME"],
            stdout=output,
        )

        self.assertEqual(InventoryStock.objects.count(), 1)
        self.assertEqual(MaterialMaster.objects.count(), 1)
        self.assertIn("Nothing is deleted", output.getvalue())
        self.assertIn("Stock entries: 1", output.getvalue())

    def test_command_refuses_to_delete_without_database_name(self):
        with self.assertRaises(CommandError):
            call_command("delete_inventory_data", "--delete", stdout=StringIO())

        self.assertEqual(InventoryStock.objects.count(), 1)

    def test_command_refuses_to_delete_with_wrong_database_name(self):
        with self.assertRaises(CommandError):
            call_command(
                "delete_inventory_data",
                "--delete",
                "--database-name",
                "some_other_database",
                stdout=StringIO(),
            )

        self.assertEqual(InventoryStock.objects.count(), 1)
        self.assertEqual(MaterialMaster.objects.count(), 1)

    def test_command_deletes_with_matching_database_name(self):
        output = StringIO()

        call_command(
            "delete_inventory_data",
            "--delete",
            "--database-name",
            connection.settings_dict["NAME"],
            stdout=output,
        )

        self.assertEqual(InventoryStock.objects.count(), 0)
        self.assertEqual(MaterialMaster.objects.count(), 0)
        self.assertEqual(Room.objects.count(), 0)
        self.assertIn("Deleted rows:", output.getvalue())
        self.assertTrue(Project.objects.filter(pk=self.project.pk).exists())
