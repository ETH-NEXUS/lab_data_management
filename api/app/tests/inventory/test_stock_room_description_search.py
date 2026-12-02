from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.static_models import (
    ItemType,
    MaterialMaster,
    MaterialUnit,
    UnitOfMeasure,
)

User = get_user_model()


class StockRoomDescriptionSearchTests(APITestCase):
    """
    Covers the stock list search by the readable room title.

    Example: searching "consumable" finds stock stored in room
    "C75" whose description is "Consumable Storage".
    """

    def setUp(self):
        self.user = User.objects.create_user(
            username="room-search-user",
            password="test-password",
        )
        self.client.force_authenticate(user=self.user)

        described_room = Room.objects.create(
            name="C75", description="Consumable Storage"
        )
        plain_room = Room.objects.create(name="C41")
        self.described_sector = Sector.objects.create(room=described_room, name="3.1")
        self.plain_sector = Sector.objects.create(room=plain_room, name="1.1")

        item_type = ItemType.objects.create(name="Tips")
        unit_of_measure = UnitOfMeasure.objects.create(name="box")
        self.material = MaterialMaster.objects.create(
            product_name="Reservoir tips",
            item_type=item_type,
        )
        self.stock_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=unit_of_measure,
            base_units_per_unit="1",
            is_stock_unit=True,
        )

    def create_stock(self, primary_sector, additional_sectors=()):
        stock = InventoryStock.objects.create(
            material=self.material,
            sector=primary_sector,
            stock_unit=self.stock_unit,
            quantity="2",
            minimum_quantity="1",
        )
        stock.additional_sectors.set(additional_sectors)
        return stock

    def search_stock_ids(self, search):
        """
        Returns the ids found by the stock list search, e.g. `[12, 15]`.
        """
        response = self.client.get(reverse("inventory-stock-list"), {"search": search})
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        return [stock["id"] for stock in response.data["results"]]

    def test_search_finds_stock_by_room_description(self):
        described_stock = self.create_stock(self.described_sector)
        self.create_stock(self.plain_sector)

        self.assertEqual(self.search_stock_ids("consumable"), [described_stock.id])

    def test_search_finds_stock_by_additional_sector_room_description(self):
        # The stock is found once, even though the search joins the additional sectors.
        split_stock = self.create_stock(self.plain_sector, [self.described_sector])

        self.assertEqual(self.search_stock_ids("Consumable Storage"), [split_stock.id])

    def test_search_by_room_code_still_works(self):
        described_stock = self.create_stock(self.described_sector)
        self.create_stock(self.plain_sector)

        self.assertEqual(self.search_stock_ids("C75"), [described_stock.id])

    def test_search_finds_nothing_for_unknown_room_description(self):
        self.create_stock(self.described_sector)

        self.assertEqual(self.search_stock_ids("freezer room"), [])
