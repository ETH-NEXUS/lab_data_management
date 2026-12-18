from django.contrib.auth import get_user_model
from django.core.exceptions import ValidationError
from django.db import IntegrityError, transaction
from django.test import TestCase
from django.urls import reverse

from inventory.static_models import UnitOfMeasure

User = get_user_model()

SAME_NAME_MESSAGE = "A unit with this name already exists. Upper and lower case are treated as the same."


class UnitOfMeasureNameCaseTests(TestCase):
    """
    Two units of measure cannot have names that differ only in upper/lower case.
    """

    def setUp(self):
        self.bag = UnitOfMeasure.objects.create(name="bag")

    def test_database_rejects_name_that_differs_only_in_case(self):
        # atomic(): after the database error the test can go on using the database.
        with self.assertRaises(IntegrityError), transaction.atomic():
            UnitOfMeasure.objects.create(name="Bag")

        self.assertEqual(UnitOfMeasure.objects.count(), 1)

    def test_validation_rejects_name_that_differs_only_in_case(self):
        with self.assertRaises(ValidationError) as raised:
            UnitOfMeasure(name="BAG").full_clean()

        self.assertIn(SAME_NAME_MESSAGE, raised.exception.messages)

    def test_different_name_is_accepted(self):
        UnitOfMeasure(name="bag large").full_clean()
        UnitOfMeasure.objects.create(name="bag large")

        self.assertEqual(UnitOfMeasure.objects.count(), 2)

    def test_case_of_an_existing_name_can_be_changed(self):
        self.bag.name = "Bag"
        self.bag.full_clean()
        self.bag.save()

        self.bag.refresh_from_db()
        self.assertEqual(self.bag.name, "Bag")

    def test_admin_rejects_name_that_differs_only_in_case(self):
        superuser = User.objects.create_superuser(username="unit-name-admin", password="test-password")
        self.client.force_login(superuser)

        response = self.client.post(reverse("admin:inventory_unitofmeasure_add"), {"name": "Bag"})

        # 200 = the page is shown again with an error, nothing was saved.
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, SAME_NAME_MESSAGE)
        self.assertEqual(UnitOfMeasure.objects.count(), 1)

    def test_admin_accepts_different_name(self):
        superuser = User.objects.create_superuser(username="unit-name-admin", password="test-password")
        self.client.force_login(superuser)

        response = self.client.post(reverse("admin:inventory_unitofmeasure_add"), {"name": "rack"})

        self.assertEqual(response.status_code, 302)
        self.assertTrue(UnitOfMeasure.objects.filter(name="rack").exists())
