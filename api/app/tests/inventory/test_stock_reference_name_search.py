from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.static_models import (
    Brand,
    DeviceType,
    ItemType,
    Manufacturer,
    MaterialMaster,
    MaterialUnit,
    UnitOfMeasure,
    Vendor,
)

User = get_user_model()


class StockReferenceNameSearchTests(APITestCase):
    """
    Covers the stock list search by the names of the material's reference data:
    item type, device type, brand, manufacturer and vendor.

    Example: searching "consumable" finds stock whose material has the
    item type "cell culture consumable".
    """

    def setUp(self):
        self.user = User.objects.create_user(
            username="reference-search-user",
            password="test-password",
        )
        self.client.force_authenticate(user=self.user)

        room = Room.objects.create(name="C41")
        self.sector = Sector.objects.create(room=room, name="1.1")
        self.unit_of_measure = UnitOfMeasure.objects.create(name="box")

        # A stock without any reference data, so every test also checks
        # that unrelated stock is left out of the results.
        self.create_stock("Plain buffer")

    def create_stock(self, product_name, **material_fields):
        """
        Creates a material with the given reference data and one stock of it.

        Example: `self.create_stock("Tips", brand=Brand.objects.create(name="Acme"))`
        """
        material = MaterialMaster.objects.create(
            product_name=product_name,
            **material_fields,
        )
        stock_unit = MaterialUnit.objects.create(
            material=material,
            unit=self.unit_of_measure,
            base_units_per_unit="1",
            is_stock_unit=True,
        )
        return InventoryStock.objects.create(
            material=material,
            sector=self.sector,
            stock_unit=stock_unit,
            quantity="2",
            minimum_quantity="1",
        )

    def search_stock_ids(self, search):
        """
        Returns the ids found by the stock list search, e.g. `[12, 15]`.
        """
        response = self.client.get(reverse("inventory-stock-list"), {"search": search})
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        return [stock["id"] for stock in response.data["results"]]

    def test_search_finds_stock_by_item_type_name(self):
        item_type = ItemType.objects.create(name="cell culture consumable")
        stock = self.create_stock("Flask", item_type=item_type)

        self.assertEqual(self.search_stock_ids("consumable"), [stock.id])

    def test_search_finds_stock_by_device_type_name(self):
        device_type = DeviceType.objects.create(name="Liquid handler")
        stock = self.create_stock("Reservoir", device_type=device_type)

        self.assertEqual(self.search_stock_ids("liquid handler"), [stock.id])

    def test_search_finds_stock_by_brand_name(self):
        brand = Brand.objects.create(name="Greiner")
        stock = self.create_stock("Plate", brand=brand)

        self.assertEqual(self.search_stock_ids("greiner"), [stock.id])

    def test_search_finds_stock_by_manufacturer_name(self):
        manufacturer = Manufacturer.objects.create(name="Eppendorf")
        stock = self.create_stock("Tube", manufacturer=manufacturer)

        self.assertEqual(self.search_stock_ids("eppendorf"), [stock.id])

    def test_search_finds_stock_by_vendor_name(self):
        vendor = Vendor.objects.create(name="Huberlab")
        stock = self.create_stock("Pipette", vendor=vendor)

        self.assertEqual(self.search_stock_ids("huberlab"), [stock.id])

    def test_stock_matching_several_fields_is_returned_once(self):
        brand = Brand.objects.create(name="Sarstedt")
        manufacturer = Manufacturer.objects.create(name="Sarstedt AG")
        stock = self.create_stock(
            "Sarstedt tube",
            brand=brand,
            manufacturer=manufacturer,
        )

        self.assertEqual(self.search_stock_ids("sarstedt"), [stock.id])
