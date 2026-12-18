from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class InventoryStockOrderingPagesTests(APITestCase):
    """
    A sorted stock list must show every row exactly once across its pages,
    also when many rows have the same value in the sorted column.

    Request example:
    - GET /inventory/stocks/?ordering=project&page=2&page_size=50
    """

    NUMBER_OF_STOCKS = 400

    def setUp(self):
        user = User.objects.create_user(username="ordering-pages-user", password="test-password")
        self.client.force_authenticate(user=user)

        material = MaterialMaster.objects.create(
            product_name="PCR plates",
            item_type=ItemType.objects.create(name="Consumable"),
        )
        stock_unit = MaterialUnit.objects.create(
            material=material,
            unit=UnitOfMeasure.objects.create(name="piece"),
            base_units_per_unit="1",
            is_stock_unit=True,
        )
        sector = Sector.objects.create(room=Room.objects.create(name="C75"), name="3.1")

        # Every row has the same product name and no project, lot number or expiry date.
        for _ in range(self.NUMBER_OF_STOCKS):
            InventoryStock.objects.create(
                material=material,
                sector=sector,
                stock_unit=stock_unit,
                quantity="1",
                minimum_quantity="0",
            )

    def _get_stock_ids_of_all_pages(self, ordering):
        stock_ids = []
        page = 1

        while True:
            response = self.client.get(
                reverse("inventory-stock-list"),
                {"ordering": ordering, "page": page, "page_size": 50},
            )
            stock_ids.extend(stock["id"] for stock in response.data["results"])

            if not response.data["next"]:
                return stock_ids

            page += 1

    def test_every_row_is_on_exactly_one_page(self):
        for ordering in ["project", "-project", "lotNumber", "expiryDate", "productName"]:
            stock_ids = self._get_stock_ids_of_all_pages(ordering)

            self.assertEqual(len(stock_ids), self.NUMBER_OF_STOCKS, ordering)
            self.assertEqual(len(set(stock_ids)), self.NUMBER_OF_STOCKS, ordering)

    def test_rows_with_the_same_value_are_listed_newest_first(self):
        stock_ids = self._get_stock_ids_of_all_pages("project")

        self.assertEqual(stock_ids, sorted(stock_ids, reverse=True))
