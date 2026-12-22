from django.contrib.auth import get_user_model
from django.core.exceptions import ValidationError
from django.test import TestCase
from django.urls import reverse

from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()

WRONG_MATERIAL_MESSAGE = "This unit belongs to a different material."
# The admin pages only list the units of the chosen material, so Django itself
# refuses any other unit before the model check runs.
NOT_IN_LIST_MESSAGE = "Select a valid choice. That choice is not one of the available choices."


class UnitMaterialCheckTests(TestCase):
    """
    A stock entry or an order cannot use a unit that is defined for another material.
    """

    def setUp(self):
        self.superuser = User.objects.create_superuser(username="unit-check-admin", password="test-password")
        self.client.force_login(self.superuser)

        item_type = ItemType.objects.create(name="Consumable")
        bag = UnitOfMeasure.objects.create(name="bag")
        carton = UnitOfMeasure.objects.create(name="carton")

        self.pipette = MaterialMaster.objects.create(product_name="Serological_pipette_10mL", item_type=item_type)
        self.pipette_bag_unit = MaterialUnit.objects.create(
            material=self.pipette,
            unit=bag,
            base_units_per_unit="50",
        )

        tips = MaterialMaster.objects.create(product_name="Filter tips", item_type=item_type)
        self.tips_carton_unit = MaterialUnit.objects.create(material=tips, unit=carton, base_units_per_unit="960")

        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="7.4")

    def build_stock(self, stock_unit):
        return InventoryStock(
            material=self.pipette,
            sector=self.sector,
            stock_unit=stock_unit,
            quantity="2",
            minimum_quantity="1",
        )

    def build_order(self, order_unit):
        return Order(
            material=self.pipette,
            order_unit=order_unit,
            amount="1",
            order_date="2026-12-08T00:00:00Z",
        )

    def inline_management_data(self, add_page_url):
        """
        Returns the hidden counters Django expects for every inline of an admin page.

        Returned example:
        - {"usages-TOTAL_FORMS": "0", "usages-INITIAL_FORMS": "0"}
        """
        response = self.client.get(add_page_url)
        data = {}
        for inline_admin_formset in response.context["inline_admin_formsets"]:
            prefix = inline_admin_formset.formset.prefix
            data[f"{prefix}-TOTAL_FORMS"] = "0"
            data[f"{prefix}-INITIAL_FORMS"] = "0"
        return data

    def post_stock_add_page(self, stock_unit):
        add_page_url = reverse("admin:inventory_inventorystock_add")
        data = self.inline_management_data(add_page_url)
        data["material"] = self.pipette.id
        data["sector"] = self.sector.id
        data["stock_unit"] = stock_unit.id
        data["quantity"] = "2"
        data["minimum_quantity"] = "1"
        return self.client.post(add_page_url, data)

    def post_order_add_page(self, order_unit):
        add_page_url = reverse("admin:inventory_order_add")
        data = self.inline_management_data(add_page_url)
        data["material"] = self.pipette.id
        data["order_unit"] = order_unit.id
        data["amount"] = "1"
        data["order_date_0"] = "2026-12-08"
        data["order_date_1"] = "00:00:00"
        data["status"] = Order.STATUS_ORDERED
        return self.client.post(add_page_url, data)

    def test_stock_with_own_unit_passes_validation(self):
        self.build_stock(self.pipette_bag_unit).full_clean()

    def test_stock_with_unit_of_another_material_fails_validation(self):
        with self.assertRaises(ValidationError) as raised:
            self.build_stock(self.tips_carton_unit).full_clean()

        self.assertEqual(raised.exception.message_dict, {"stock_unit": [WRONG_MATERIAL_MESSAGE]})

    def test_order_with_own_unit_passes_validation(self):
        self.build_order(self.pipette_bag_unit).full_clean()

    def test_order_with_unit_of_another_material_fails_validation(self):
        with self.assertRaises(ValidationError) as raised:
            self.build_order(self.tips_carton_unit).full_clean()

        self.assertEqual(raised.exception.message_dict, {"order_unit": [WRONG_MATERIAL_MESSAGE]})

    def test_stock_admin_page_saves_own_unit(self):
        response = self.post_stock_add_page(self.pipette_bag_unit)

        self.assertEqual(response.status_code, 302)
        self.assertEqual(InventoryStock.objects.get().stock_unit, self.pipette_bag_unit)

    def test_stock_admin_page_rejects_unit_of_another_material(self):
        response = self.post_stock_add_page(self.tips_carton_unit)

        # 200 = the page is shown again with an error, nothing was saved.
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, NOT_IN_LIST_MESSAGE)
        self.assertFalse(InventoryStock.objects.exists())

    def test_order_admin_page_saves_own_unit(self):
        response = self.post_order_add_page(self.pipette_bag_unit)

        self.assertEqual(response.status_code, 302)
        self.assertEqual(Order.objects.get().order_unit, self.pipette_bag_unit)

    def test_order_admin_page_rejects_unit_of_another_material(self):
        response = self.post_order_add_page(self.tips_carton_unit)

        self.assertEqual(response.status_code, 200)
        self.assertContains(response, NOT_IN_LIST_MESSAGE)
        self.assertFalse(Order.objects.exists())
