from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import Order
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class OrderWhoOrderedTests(APITestCase):
    """
    An order created through the API gets the current user as "who ordered",
    unless the request says something else itself.
    """

    def setUp(self):
        self.user = User.objects.create_user(username="order-api-user", password="test-password")
        self.client.force_authenticate(user=self.user)

        item_type = ItemType.objects.create(name="Consumable")
        carton = UnitOfMeasure.objects.create(name="carton")
        self.tips = MaterialMaster.objects.create(product_name="Filter tips", item_type=item_type)
        self.tips_carton_unit = MaterialUnit.objects.create(
            material=self.tips,
            unit=carton,
            base_units_per_unit="960",
        )

    def create_order_through_api(self, extra_fields, order_status=Order.STATUS_ORDERED):
        """
        Posts one order and returns it from the database.

        Accepted data examples:
        - `extra_fields = {}`
        - `extra_fields = {"who_ordered_id": 4}`
        - `extra_fields = {"who_ordered_id": None}`
        """
        payload = {
            "material_id": self.tips.id,
            "order_unit_id": self.tips_carton_unit.id,
            "amount": "2",
            "order_date": "2026-12-18T00:00:00Z",
            "status": order_status,
            "notes": "",
        }
        payload.update(extra_fields)

        response = self.client.post(reverse("inventory-order-list"), payload, format="json")

        self.assertEqual(response.status_code, status.HTTP_201_CREATED, response.data)
        return Order.objects.get(id=response.data["id"])

    def test_order_without_who_ordered_gets_the_current_user(self):
        order = self.create_order_through_api({})

        self.assertEqual(order.who_ordered, self.user)

    def test_tentative_order_also_gets_the_current_user(self):
        order = self.create_order_through_api({}, order_status=Order.STATUS_TENTATIVE)

        self.assertEqual(order.who_ordered, self.user)

    def test_explicit_who_ordered_is_kept(self):
        colleague = User.objects.create_user(username="colleague", password="test-password")

        order = self.create_order_through_api({"who_ordered_id": colleague.id})

        self.assertEqual(order.who_ordered, colleague)

    def test_explicit_null_stays_empty(self):
        order = self.create_order_through_api({"who_ordered_id": None})

        self.assertIsNone(order.who_ordered)
