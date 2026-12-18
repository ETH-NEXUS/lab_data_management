from io import StringIO

from django.core.management import call_command
from django.test import TestCase

from inventory.static_models import Manufacturer, UnitOfMeasure, Vendor


class ListCaseDuplicateNamesTests(TestCase):
    """
    The command lists lookup names that differ only in upper/lower case.
    """

    def run_command(self):
        output = StringIO()
        call_command("list_case_duplicate_names", stdout=output)
        return output.getvalue()

    def test_nothing_is_listed_when_all_names_differ(self):
        Manufacturer.objects.create(name="Tecan")
        Manufacturer.objects.create(name="Eppendorf")
        # The same name in two different tables is not a duplicate.
        Vendor.objects.create(name="Tecan")

        self.assertEqual(
            self.run_command(),
            "Found 0 groups of names that differ only in case. Nothing was changed.\n",
        )

    def test_names_that_differ_only_in_case_are_listed(self):
        Manufacturer.objects.create(name="Greiner Bio-One")
        Manufacturer.objects.create(name="Greiner bio-one")
        Manufacturer.objects.create(name="Tecan")
        Vendor.objects.create(name="D-BIOL shop")
        Vendor.objects.create(name="D-BIOL Shop")
        Vendor.objects.create(name="D-BIOL SHOP")

        output = self.run_command()

        self.assertEqual(
            output,
            'Manufacturer: "Greiner Bio-One", "Greiner bio-one"\n'
            'Vendor: "D-BIOL SHOP", "D-BIOL Shop", "D-BIOL shop"\n'
            "Found 2 groups of names that differ only in case. Nothing was changed.\n",
        )

    def test_command_changes_nothing(self):
        Manufacturer.objects.create(name="Greiner Bio-One")
        Manufacturer.objects.create(name="Greiner bio-one")

        self.run_command()

        self.assertEqual(
            sorted(Manufacturer.objects.values_list("name", flat=True)),
            ["Greiner Bio-One", "Greiner bio-one"],
        )
