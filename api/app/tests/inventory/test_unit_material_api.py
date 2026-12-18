from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()

WRONG_MATERIAL_MESSAGE = "This unit belongs to a different material."


class UnitMaterialApiTests(APITestCase):
    """
    The API rejects a stock entry or an order whose unit belongs to another material.
    """

    def setUp(self):
        self.user = User.objects.create_user(username="unit-api-user", password="test-password")
        self.client.force_authenticate(user=self.user)

        item_type = ItemType.objects.create(name="Consumable")
        bag = UnitOfMeasure.objects.create(name="bag")
        carton = UnitOfMeasure.objects.create(name="carton")

        self.pipette = MaterialMaster.objects.create(product_name="Serological_pipette_10mL", item_type=item_type)
        self.pipette_bag_unit = MaterialUnit.objects.create(
            material=self.pipette,
            unit=bag,
            base_units_per_unit="50",
        )

        self.tips = MaterialMaster.objects.create(product_name="Filter tips", item_type=item_type)
        self.tips_carton_unit = MaterialUnit.objects.create(
            material=self.tips,
            unit=carton,
            base_units_per_unit="960",
        )

        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="7.4")

    def create_pipette_stock(self):
        return InventoryStock.objects.create(
            material=self.pipette,
            sector=self.sector,
            stock_unit=self.pipette_bag_unit,
            quantity="2",
            minimum_quantity="1",
        )

    def create_pipette_order(self):
        return Order.objects.create(
            material=self.pipette,
            order_unit=self.pipette_bag_unit,
            amount="1",
            order_date="2026-12-08T00:00:00Z",
        )

    def post_stock(self, stock_unit):
        payload = {
            "material_id": self.pipette.id,
            "sector_ids": [self.sector.id],
            "stock_unit_id": stock_unit.id,
            "quantity": "2",
            "minimum_quantity": "1",
        }
        return self.client.post(reverse("inventory-stock-list"), payload, format="json")

    def post_order(self, order_unit):
        payload = {
            "material_id": self.pipette.id,
            "order_unit_id": order_unit.id,
            "amount": "1",
            "order_date": "2026-12-08T00:00:00Z",
        }
        return self.client.post(reverse("inventory-order-list"), payload, format="json")

    def assert_rejected(self, response, error_key):
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(response.data[error_key], [WRONG_MATERIAL_MESSAGE])

    # Stock entries

    def test_stock_is_created_with_own_unit(self):
        response = self.post_stock(self.pipette_bag_unit)

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)

    def test_stock_is_not_created_with_unit_of_another_material(self):
        response = self.post_stock(self.tips_carton_unit)

        self.assert_rejected(response, "stock_unit_id")
        self.assertFalse(InventoryStock.objects.exists())

    def test_stock_unit_cannot_be_changed_to_unit_of_another_material(self):
        stock = self.create_pipette_stock()

        response = self.client.patch(
            reverse("inventory-stock-detail", args=[stock.id]),
            {"stock_unit_id": self.tips_carton_unit.id},
            format="json",
        )

        self.assert_rejected(response, "stock_unit_id")
        stock.refresh_from_db()
        self.assertEqual(stock.stock_unit, self.pipette_bag_unit)

    def test_stock_material_cannot_be_changed_while_the_unit_stays(self):
        stock = self.create_pipette_stock()

        response = self.client.patch(
            reverse("inventory-stock-detail", args=[stock.id]),
            {"material_id": self.tips.id},
            format="json",
        )

        self.assert_rejected(response, "stock_unit_id")
        stock.refresh_from_db()
        self.assertEqual(stock.material, self.pipette)

    def test_stock_can_still_be_changed_without_touching_the_unit(self):
        stock = self.create_pipette_stock()

        response = self.client.patch(
            reverse("inventory-stock-detail", args=[stock.id]),
            {"quantity": "5"},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)

    # Orders

    def test_order_is_created_with_own_unit(self):
        response = self.post_order(self.pipette_bag_unit)

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)

    def test_order_is_not_created_with_unit_of_another_material(self):
        response = self.post_order(self.tips_carton_unit)

        self.assert_rejected(response, "order_unit_id")
        self.assertFalse(Order.objects.exists())

    def test_order_unit_cannot_be_changed_to_unit_of_another_material(self):
        order = self.create_pipette_order()

        response = self.client.patch(
            reverse("inventory-order-detail", args=[order.id]),
            {"order_unit_id": self.tips_carton_unit.id},
            format="json",
        )

        self.assert_rejected(response, "order_unit_id")
        order.refresh_from_db()
        self.assertEqual(order.order_unit, self.pipette_bag_unit)

    def test_order_material_cannot_be_changed_while_the_unit_stays(self):
        order = self.create_pipette_order()

        response = self.client.patch(
            reverse("inventory-order-detail", args=[order.id]),
            {"material_id": self.tips.id},
            format="json",
        )

        self.assert_rejected(response, "order_unit_id")
        order.refresh_from_db()
        self.assertEqual(order.material, self.pipette)

    def test_order_can_still_be_changed_without_touching_the_unit(self):
        order = self.create_pipette_order()

        response = self.client.patch(
            reverse("inventory-order-detail", args=[order.id]),
            {"amount": "3"},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)
