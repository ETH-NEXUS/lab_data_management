from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.static_models import (
    ItemType,
    MaterialAttribute,
    MaterialMaster,
    MaterialUnit,
    UnitOfMeasure,
    Vendor,
)

User = get_user_model()

UPDATE_MESSAGE = "The first unit can only be set when a material is created."


class MaterialInitialUnitApiTests(APITestCase):
    """
    A material can be created together with its first unit, so it can be
    used for a stock entry right away.
    """

    def setUp(self):
        self.user = User.objects.create_user(username="material-api-user", password="test-password")
        self.client.force_authenticate(user=self.user)

        self.item_type = ItemType.objects.create(name="tip box")
        self.box = UnitOfMeasure.objects.create(name="Box")
        self.materials_url = reverse("inventory-material-list")

    def test_material_is_created_with_its_first_unit(self):
        vendor = Vendor.objects.create(name="Tecan")
        sterile = MaterialAttribute.objects.create(name="sterile")

        response = self.client.post(
            self.materials_url,
            {
                "product_name": "Filter tips 200ul",
                "item_type_id": self.item_type.id,
                "vendor_id": vendor.id,
                "vendor_catalog_number": "30038609",
                "attribute_ids": [sterile.id],
                "initial_unit_id": self.box.id,
            },
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)

        material = MaterialMaster.objects.get(product_name="Filter tips 200ul")
        self.assertEqual(material.item_type, self.item_type)
        self.assertEqual(material.vendor, vendor)
        self.assertEqual(material.vendor_catalog_number, "30038609")
        self.assertEqual(list(material.attributes.all()), [sterile])

        unit = MaterialUnit.objects.get(material=material)
        self.assertEqual(unit.unit, self.box)
        self.assertTrue(unit.is_base_unit)
        self.assertTrue(unit.is_stock_unit)
        self.assertTrue(unit.is_order_unit)
        self.assertEqual(unit.base_units_per_unit, 1)

        # The response carries the new unit, so the caller can use its id for a stock entry.
        self.assertEqual(len(response.data["units"]), 1)
        self.assertEqual(response.data["units"][0]["id"], unit.id)
        self.assertNotIn("initial_unit_id", response.data)

    def test_material_without_first_unit_is_created_as_before(self):
        response = self.client.post(
            self.materials_url,
            {"product_name": "Filter tips 200ul", "item_type_id": self.item_type.id},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        self.assertEqual(MaterialMaster.objects.count(), 1)
        self.assertEqual(MaterialUnit.objects.count(), 0)

    def test_material_with_empty_first_unit_is_created_without_unit(self):
        response = self.client.post(
            self.materials_url,
            {
                "product_name": "Filter tips 200ul",
                "item_type_id": self.item_type.id,
                "initial_unit_id": None,
            },
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        self.assertEqual(MaterialMaster.objects.count(), 1)
        self.assertEqual(MaterialUnit.objects.count(), 0)

    def test_unknown_unit_is_rejected_and_no_material_is_created(self):
        response = self.client.post(
            self.materials_url,
            {"product_name": "Filter tips 200ul", "initial_unit_id": 999999},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn("initial_unit_id", response.data)
        self.assertEqual(MaterialMaster.objects.count(), 0)

    def test_first_unit_cannot_be_set_on_an_existing_material(self):
        material = MaterialMaster.objects.create(product_name="Filter tips 200ul", item_type=self.item_type)

        response = self.client.patch(
            reverse("inventory-material-detail", args=[material.id]),
            {"initial_unit_id": self.box.id},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(response.data["initial_unit_id"], [UPDATE_MESSAGE])
        self.assertEqual(MaterialUnit.objects.count(), 0)

    def test_empty_first_unit_is_accepted_on_an_existing_material(self):
        material = MaterialMaster.objects.create(product_name="Filter tips 200ul", item_type=self.item_type)

        response = self.client.patch(
            reverse("inventory-material-detail", args=[material.id]),
            {"product_name": "Filter tips 300ul", "initial_unit_id": None},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        material.refresh_from_db()
        self.assertEqual(material.product_name, "Filter tips 300ul")
        self.assertEqual(MaterialUnit.objects.count(), 0)
