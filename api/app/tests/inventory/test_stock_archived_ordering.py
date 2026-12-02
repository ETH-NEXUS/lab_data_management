from datetime import timedelta

from django.contrib.auth import get_user_model
from django.urls import reverse
from django.utils import timezone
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


class InventoryArchivedStockOrderingTests(APITestCase):
    """
    Covers the order of the archived stock list.

    Stocks archived before the archive date was recorded have no `archived_at`.
    They must come after the dated ones, never on top of the list.
    """

    def setUp(self):
        self.user = User.objects.create_user(
            username="archive-ordering-user", password="test-password"
        )
        self.client.force_authenticate(user=self.user)
        item_type = ItemType.objects.create(name="Consumable")
        unit_of_measure = UnitOfMeasure.objects.create(name="box")
        self.material = MaterialMaster.objects.create(
            product_name="Reservoir tips", item_type=item_type
        )
        self.stock_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=unit_of_measure,
            base_units_per_unit="1",
            is_stock_unit=True,
        )
        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="3.1")

        now = timezone.now()
        # Created in an order that differs from the expected result,
        # so the test cannot pass through the creation order.
        self.archived_long_ago = self.create_archived_stock(
            archived_at=now - timedelta(days=30)
        )
        self.archived_without_date = self.create_archived_stock(archived_at=None)
        self.archived_yesterday = self.create_archived_stock(
            archived_at=now - timedelta(days=1)
        )

    def create_archived_stock(self, archived_at):
        return InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.stock_unit,
            quantity="2",
            minimum_quantity="1",
            is_archived=True,
            archived_at=archived_at,
        )

    def get_archived_stock_ids(self, query_params):
        response = self.client.get(reverse("inventory-stock-archived"), query_params)

        self.assertEqual(response.status_code, status.HTTP_200_OK)

        return [stock_data["id"] for stock_data in response.data["results"]]

    def test_default_order_is_last_archived_first_with_undated_stocks_at_the_end(self):
        self.assertEqual(
            self.get_archived_stock_ids({}),
            [
                self.archived_yesterday.id,
                self.archived_long_ago.id,
                self.archived_without_date.id,
            ],
        )

    def test_descending_archive_date_keeps_undated_stocks_at_the_end(self):
        self.assertEqual(
            self.get_archived_stock_ids({"ordering": "-archivedAt"}),
            [
                self.archived_yesterday.id,
                self.archived_long_ago.id,
                self.archived_without_date.id,
            ],
        )

    def test_ascending_archive_date_keeps_undated_stocks_at_the_end(self):
        self.assertEqual(
            self.get_archived_stock_ids({"ordering": "archivedAt"}),
            [
                self.archived_long_ago.id,
                self.archived_yesterday.id,
                self.archived_without_date.id,
            ],
        )
