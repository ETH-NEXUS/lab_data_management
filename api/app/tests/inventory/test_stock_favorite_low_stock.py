from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class InventoryStockFavoriteLowStockTests(APITestCase):
    """
    Covers the request behind the "Favorite items empty or low in stock"
    dashboard tile: the low-stock list narrowed to the current user's favorites.

    Request example:
    - GET /inventory/stocks/low_stock/?is_favorite=true&ordering=-inventoryStatus
    """

    def setUp(self):
        self.first_user = User.objects.create_user(
            username="first-favorite-user",
            password="test-password",
        )
        self.second_user = User.objects.create_user(
            username="second-favorite-user",
            password="test-password",
        )
        self.client.force_authenticate(user=self.first_user)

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
        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="3.1")

    def _create_stock(self, quantity, minimum_quantity, favorite_of=None):
        """
        Creates one stock entry and optionally marks it as a favorite.

        Input example:
        - quantity="0", minimum_quantity="2", favorite_of=[self.first_user]
        """
        stock = InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.stock_unit,
            quantity=quantity,
            minimum_quantity=minimum_quantity,
        )

        for user in favorite_of or []:
            stock.favorite_users.add(user)

        return stock

    def _get_favorite_low_stock_ids(self):
        response = self.client.get(
            reverse("inventory-stock-low-stock"),
            {"is_favorite": "true", "ordering": "-inventoryStatus"},
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        return [stock["id"] for stock in response.data["results"]]

    def test_returns_only_the_current_users_empty_or_low_favorites(self):
        low_favorite = self._create_stock("1", "2", favorite_of=[self.first_user])
        empty_favorite = self._create_stock("0", "2", favorite_of=[self.first_user])
        self._create_stock("5", "2", favorite_of=[self.first_user])
        self._create_stock("0", "2")
        other_users_empty_favorite = self._create_stock(
            "0", "2", favorite_of=[self.second_user]
        )

        # Empty entries come before low ones.
        self.assertEqual(
            self._get_favorite_low_stock_ids(),
            [empty_favorite.id, low_favorite.id],
        )

        self.client.force_authenticate(user=self.second_user)

        self.assertEqual(
            self._get_favorite_low_stock_ids(),
            [other_users_empty_favorite.id],
        )

    def test_entry_leaves_after_restock_and_returns_when_empty_again(self):
        stock = self._create_stock("0", "2", favorite_of=[self.first_user])
        self.assertEqual(self._get_favorite_low_stock_ids(), [stock.id])

        stock.quantity = "5"
        stock.save(update_fields=["quantity"])
        self.assertEqual(self._get_favorite_low_stock_ids(), [])

        stock.quantity = "0"
        stock.save(update_fields=["quantity"])
        self.assertEqual(self._get_favorite_low_stock_ids(), [stock.id])

    def test_archived_favorites_are_left_out(self):
        stock = self._create_stock("0", "2", favorite_of=[self.first_user])
        stock.is_archived = True
        stock.save(update_fields=["is_archived"])

        self.assertEqual(self._get_favorite_low_stock_ids(), [])
