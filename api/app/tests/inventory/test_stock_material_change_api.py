from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from core.models import Project
from inventory.dynamic_models import InventoryStock, MaterialUsage, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()

MESSAGE_START = "The material cannot be changed: 1 usage record(s) were already booked"


class StockMaterialChangeApiTests(APITestCase):
    """
    The API does not move a stock entry with usage records to another material.
    """

    def setUp(self):
        user = User.objects.create_user(username="material-change-api-user", password="test-password")
        self.client.force_authenticate(user=user)

        item_type = ItemType.objects.create(name="Consumable")
        bag = UnitOfMeasure.objects.create(name="bag")

        self.plates = MaterialMaster.objects.create(product_name="PCR plates", item_type=item_type)
        self.plate_bag = MaterialUnit.objects.create(material=self.plates, unit=bag, base_units_per_unit="10")
        self.pipettes = MaterialMaster.objects.create(product_name="Pipettes 10mL", item_type=item_type)
        self.pipette_bag = MaterialUnit.objects.create(material=self.pipettes, unit=bag, base_units_per_unit="50")

        room = Room.objects.create(name="C75")
        self.stock = InventoryStock.objects.create(
            material=self.plates,
            sector=Sector.objects.create(room=room, name="3.1"),
            stock_unit=self.plate_bag,
            quantity="5",
            minimum_quantity="0",
        )
        self.stock_url = reverse("inventory-stock-detail", args=[self.stock.id])

    def add_usage(self):
        MaterialUsage.objects.create(
            project=Project.objects.create(name="Aceto"),
            inventory_stock=self.stock,
            usage_unit=self.plate_bag,
            quantity_used="1",
        )

    def patch_stock_to_pipettes(self):
        payload = {"material_id": self.pipettes.id, "stock_unit_id": self.pipette_bag.id}
        return self.client.patch(self.stock_url, payload, format="json")

    def test_stock_without_usages_is_moved(self):
        response = self.patch_stock_to_pipettes()

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.material, self.pipettes)

    def test_stock_with_usages_is_not_moved(self):
        self.add_usage()

        response = self.patch_stock_to_pipettes()

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(list(response.data), ["material_id"])
        self.assertIn(MESSAGE_START, response.data["material_id"][0])
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.material, self.plates)

    def test_stock_with_usages_accepts_other_changes(self):
        self.add_usage()

        response = self.client.patch(self.stock_url, {"notes": "open bag"}, format="json")

        self.assertEqual(response.status_code, status.HTTP_200_OK)

    def test_stock_with_usages_accepts_its_own_material(self):
        self.add_usage()

        response = self.client.patch(self.stock_url, {"material_id": self.plates.id}, format="json")

        self.assertEqual(response.status_code, status.HTTP_200_OK)
