from importlib import import_module

from django.test import TestCase

from inventory.static_models import Manufacturer, UnitOfMeasure

# "import" is a Python keyword, so the package cannot be imported with a normal statement.
get_or_create_named = import_module("inventory.import.utils.lookups").get_or_create_named
bulk_seed_named_values = import_module("inventory.import.utils.seed_data").bulk_seed_named_values


class ImportNameCaseTests(TestCase):
    """
    The inventory import reuses a lookup name that differs only in upper/lower case
    instead of creating a second row.
    """

    def test_existing_unit_is_reused_when_only_the_case_differs(self):
        bag = UnitOfMeasure.objects.create(name="bag")

        found = get_or_create_named(UnitOfMeasure, "Bag")

        self.assertEqual(found, bag)
        self.assertEqual(UnitOfMeasure.objects.count(), 1)

    def test_new_name_is_created_as_written(self):
        UnitOfMeasure.objects.create(name="bag")

        created = get_or_create_named(UnitOfMeasure, "Tip Box")

        self.assertEqual(created.name, "Tip Box")
        self.assertEqual(UnitOfMeasure.objects.count(), 2)

    def test_empty_name_gives_nothing(self):
        self.assertIsNone(get_or_create_named(UnitOfMeasure, None))
        self.assertIsNone(get_or_create_named(UnitOfMeasure, ""))
        self.assertEqual(UnitOfMeasure.objects.count(), 0)

    def test_exact_spelling_wins_when_two_spellings_exist(self):
        # Manufacturers have no case rule in the database yet, so both can exist.
        upper = Manufacturer.objects.create(name="Greiner Bio-One")
        lower = Manufacturer.objects.create(name="Greiner bio-one")

        self.assertEqual(get_or_create_named(Manufacturer, "Greiner bio-one"), lower)
        self.assertEqual(get_or_create_named(Manufacturer, "Greiner Bio-One"), upper)
        # A third spelling uses the older of the two rows and creates nothing.
        self.assertEqual(get_or_create_named(Manufacturer, "GREINER BIO-ONE"), upper)
        self.assertEqual(Manufacturer.objects.count(), 2)

    def test_seed_skips_names_that_differ_only_in_case(self):
        UnitOfMeasure.objects.create(name="bag")

        created_count = bulk_seed_named_values(UnitOfMeasure, ["Bag", "box", "BOX"])

        self.assertEqual(created_count, 1)
        self.assertEqual(sorted(UnitOfMeasure.objects.values_list("name", flat=True)), ["bag", "box"])
