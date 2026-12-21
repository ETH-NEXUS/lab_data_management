from django.core.management import call_command
from django.test import TestCase

from inventory.static_models import UnitOfMeasure, Vendor


class StaticInventorySeedTests(TestCase):
    """
    The seed command fills empty lookup tables and leaves filled ones unchanged.

    It runs on every start of the API container, so it must not bring back
    values that a user deleted in the admin.
    """

    def test_empty_tables_are_seeded(self):
        call_command("import_static_inventory_seed")

        self.assertTrue(UnitOfMeasure.objects.filter(name="piece").exists())
        self.assertTrue(Vendor.objects.filter(name="Tecan").exists())

    def test_deleted_values_do_not_come_back(self):
        call_command("import_static_inventory_seed")
        UnitOfMeasure.objects.filter(name="blister").delete()
        unit_count_after_delete = UnitOfMeasure.objects.count()

        call_command("import_static_inventory_seed")

        self.assertFalse(UnitOfMeasure.objects.filter(name="blister").exists())
        self.assertEqual(UnitOfMeasure.objects.count(), unit_count_after_delete)

    def test_filled_table_is_skipped_while_empty_table_is_seeded(self):
        UnitOfMeasure.objects.create(name="Box")

        call_command("import_static_inventory_seed")

        self.assertEqual(UnitOfMeasure.objects.count(), 1)
        self.assertTrue(Vendor.objects.filter(name="Tecan").exists())
