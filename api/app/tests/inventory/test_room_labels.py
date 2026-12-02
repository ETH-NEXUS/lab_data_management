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


class RoomLabelTests(APITestCase):
    """
    Covers the room label with and without a room description.

    Example labels:
    - room with description: "C75 (Consumable Storage)"
    - room without description: "C41"
    """

    def setUp(self):
        self.user = User.objects.create_user(
            username="room-label-user",
            password="test-password",
        )
        self.client.force_authenticate(user=self.user)

        self.described_room = Room.objects.create(
            name="C75", description="Consumable Storage"
        )
        self.plain_room = Room.objects.create(name="C41")
        self.described_sector = Sector.objects.create(
            room=self.described_room, name="3.1"
        )
        self.second_described_sector = Sector.objects.create(
            room=self.described_room, name="3.2"
        )
        self.plain_sector = Sector.objects.create(room=self.plain_room, name="1.1")

        item_type = ItemType.objects.create(name="Consumable")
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

    def get_stock_detail(self, stock):
        response = self.client.get(reverse("inventory-stock-detail", args=[stock.id]))
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        return response.data

    def test_room_label_includes_description_when_set(self):
        response = self.client.get(
            reverse("inventory-room-detail", args=[self.described_room.id])
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(response.data["name"], "C75")
        self.assertEqual(response.data["description"], "Consumable Storage")
        self.assertEqual(response.data["label"], "C75 (Consumable Storage)")

    def test_room_label_is_only_the_name_without_description(self):
        response = self.client.get(
            reverse("inventory-room-detail", args=[self.plain_room.id])
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(response.data["description"], "")
        self.assertEqual(response.data["label"], "C41")

    def test_room_label_ignores_description_with_only_spaces(self):
        self.plain_room.description = "   "
        self.plain_room.save()

        response = self.client.get(
            reverse("inventory-room-detail", args=[self.plain_room.id])
        )

        self.assertEqual(response.data["label"], "C41")

    def test_location_label_writes_the_description_once_for_several_sectors(self):
        stock = self.create_stock(
            self.described_sector, [self.second_described_sector]
        )

        stock_data = self.get_stock_detail(stock)

        self.assertEqual(
            stock_data["location_label"], "C75 (Consumable Storage) / 3.1, 3.2"
        )

    def test_location_label_is_unchanged_without_description(self):
        stock = self.create_stock(self.plain_sector)

        stock_data = self.get_stock_detail(stock)

        self.assertEqual(stock_data["location_label"], "C41 / 1.1")

    def test_location_label_mixes_rooms_with_and_without_description(self):
        stock = self.create_stock(self.described_sector, [self.plain_sector])

        stock_data = self.get_stock_detail(stock)

        self.assertEqual(
            stock_data["location_label"],
            "C41 / 1.1; C75 (Consumable Storage) / 3.1",
        )

    def test_sector_label_stays_short(self):
        # The sector label is "room code / sector": the description is shown once,
        # on the room, so it must not repeat inside every sector label.
        stock = self.create_stock(self.described_sector)

        stock_data = self.get_stock_detail(stock)

        self.assertEqual(stock_data["sector"]["label"], "C75 / 3.1")
        self.assertEqual(
            stock_data["sector"]["room"]["label"], "C75 (Consumable Storage)"
        )
