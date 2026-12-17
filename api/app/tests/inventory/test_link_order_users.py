from datetime import datetime
from io import StringIO

from django.contrib.auth import get_user_model
from django.core.management import call_command
from django.core.management.base import CommandError
from django.test import TestCase

from inventory.dynamic_models import Order
from inventory.static_models import MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class LinkOrderUsersTests(TestCase):
    """
    Orders the way the inventory import leaves them: no user, the Excel text in the notes.
    """

    def setUp(self):
        self.material = MaterialMaster.objects.create(product_name="Filter tips")
        self.unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="piece"),
            base_units_per_unit="1",
            is_base_unit=True,
        )
        self.anna = User.objects.create_user(username="anna", email="Anna@example.org", password="test-password")

    def _create_order(self, notes, who_ordered=None):
        return Order.objects.create(
            material=self.material,
            order_unit=self.unit,
            amount="1",
            order_date=datetime(2026, 12, 1),
            who_ordered=who_ordered,
            notes=notes,
        )

    def _run(self, *arguments):
        output = StringIO()
        call_command("link_order_users", *arguments, stdout=output)
        return output.getvalue()

    def test_orders_are_linked_by_email(self):
        first = self._create_order("Who ordered: AG")
        second = self._create_order("2 boxes open\nWho ordered: AG; Project: Ruef")

        output = self._run("AG=anna@example.org")

        first.refresh_from_db()
        second.refresh_from_db()
        self.assertEqual(first.who_ordered, self.anna)
        self.assertEqual(second.who_ordered, self.anna)
        self.assertEqual(second.notes, "2 boxes open\nWho ordered: AG; Project: Ruef")
        self.assertIn("AG: 2 orders linked to anna", output)

    def test_other_texts_are_not_linked(self):
        longer_text = self._create_order("Who ordered: AGX")
        other_person = self._create_order("Who ordered: DK")
        no_text = self._create_order("just a note")

        self._run("AG=anna@example.org")

        for order in (longer_text, other_person, no_text):
            order.refresh_from_db()
            self.assertIsNone(order.who_ordered)

    def test_order_that_already_has_a_user_is_not_changed(self):
        other_user = User.objects.create_user(username="dan", email="dan@example.org", password="test-password")
        order = self._create_order("Who ordered: AG", who_ordered=other_user)

        self._run("AG=anna@example.org")

        order.refresh_from_db()
        self.assertEqual(order.who_ordered, other_user)

    def test_unknown_email_is_skipped_and_the_other_pairs_go_on(self):
        unknown = self._create_order("Who ordered: DK")
        known = self._create_order("Who ordered: AG")

        output = self._run("DK=nobody@example.org", "AG=anna@example.org")

        unknown.refresh_from_db()
        known.refresh_from_db()
        self.assertIsNone(unknown.who_ordered)
        self.assertEqual(known.who_ordered, self.anna)
        self.assertIn("DK: 0 users with e-mail nobody@example.org, 1 orders left unchanged", output)

    def test_dry_run_changes_nothing(self):
        order = self._create_order("Who ordered: AG")

        output = self._run("AG=anna@example.org", "--dry-run")

        order.refresh_from_db()
        self.assertIsNone(order.who_ordered)
        self.assertIn("AG: 1 orders linked to anna", output)
        self.assertIn("Dry run: nothing was changed.", output)

    def test_argument_without_equals_sign_is_refused(self):
        with self.assertRaises(CommandError):
            self._run("AG")
