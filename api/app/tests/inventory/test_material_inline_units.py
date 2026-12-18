from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse

from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class MaterialPageUnitDropdownTests(TestCase):
    """
    On the material page in the admin, the unit dropdowns of "Stock entries" and
    "Orders" only offer the units of that material.
    """

    def setUp(self):
        self.superuser = User.objects.create_superuser(username="material-admin", password="test-password")
        self.client.force_login(self.superuser)

        item_type = ItemType.objects.create(name="Consumable")
        piece = UnitOfMeasure.objects.create(name="piece")
        bag = UnitOfMeasure.objects.create(name="bag")
        carton = UnitOfMeasure.objects.create(name="carton")

        self.pipette = MaterialMaster.objects.create(product_name="Serological_pipette_10mL", item_type=item_type)
        self.pipette_piece_unit = MaterialUnit.objects.create(material=self.pipette, unit=piece, is_base_unit=True)
        self.pipette_bag_unit = MaterialUnit.objects.create(
            material=self.pipette,
            unit=bag,
            base_units_per_unit="50",
        )

        tips = MaterialMaster.objects.create(product_name="Filter tips", item_type=item_type)
        self.tips_carton_unit = MaterialUnit.objects.create(material=tips, unit=carton, base_units_per_unit="960")

        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="7.4")

        self.pipette_page_url = reverse("admin:inventory_materialmaster_change", args=[self.pipette.id])

    def unit_ids_offered(self, response, formset_prefix, field_name):
        """
        Reads the unit ids a dropdown offers from a rendered admin page.

        Example: unit_ids_offered(response, "orders", "order_unit") -> {3, 4}
        """
        for inline_admin_formset in response.context["inline_admin_formsets"]:
            formset = inline_admin_formset.formset
            if formset.prefix == formset_prefix:
                queryset = formset.empty_form.fields[field_name].queryset
                return set(queryset.values_list("id", flat=True))

        self.fail(f"The page has no inline with the prefix {formset_prefix!r}.")

    def post_pipette_page(self, stock_unit=None, order_unit=None):
        """
        Saves the material page, optionally with one new stock entry or one new order.
        """
        data = {
            "product_name": self.pipette.product_name,
            "item_type": self.pipette.item_type_id,
            "is_active": "on",
            # The existing unit rows are left out: this test does not change them.
            "units-TOTAL_FORMS": "0",
            "units-INITIAL_FORMS": "0",
            "stock_entries-TOTAL_FORMS": "0",
            "stock_entries-INITIAL_FORMS": "0",
            "orders-TOTAL_FORMS": "0",
            "orders-INITIAL_FORMS": "0",
        }

        if stock_unit is not None:
            data["stock_entries-TOTAL_FORMS"] = "1"
            data["stock_entries-0-sector"] = self.sector.id
            data["stock_entries-0-stock_unit"] = stock_unit.id
            data["stock_entries-0-quantity"] = "2"
            data["stock_entries-0-minimum_quantity"] = "1"

        if order_unit is not None:
            data["orders-TOTAL_FORMS"] = "1"
            data["orders-0-order_date_0"] = "2026-12-08"
            data["orders-0-order_date_1"] = "00:00:00"
            data["orders-0-status"] = Order.STATUS_ORDERED
            data["orders-0-order_unit"] = order_unit.id
            data["orders-0-amount"] = "1"

        return self.client.post(self.pipette_page_url, data)

    def test_dropdowns_offer_only_units_of_this_material(self):
        response = self.client.get(self.pipette_page_url)

        own_unit_ids = {self.pipette_piece_unit.id, self.pipette_bag_unit.id}
        self.assertEqual(self.unit_ids_offered(response, "stock_entries", "stock_unit"), own_unit_ids)
        self.assertEqual(self.unit_ids_offered(response, "orders", "order_unit"), own_unit_ids)

    def test_dropdowns_are_empty_on_the_add_material_page(self):
        response = self.client.get(reverse("admin:inventory_materialmaster_add"))

        self.assertEqual(self.unit_ids_offered(response, "stock_entries", "stock_unit"), set())
        self.assertEqual(self.unit_ids_offered(response, "orders", "order_unit"), set())

    def test_stock_entry_with_own_unit_is_saved(self):
        response = self.post_pipette_page(stock_unit=self.pipette_bag_unit)

        self.assertEqual(response.status_code, 302)
        stock = InventoryStock.objects.get(material=self.pipette)
        self.assertEqual(stock.stock_unit, self.pipette_bag_unit)

    def test_stock_entry_with_unit_of_another_material_is_rejected(self):
        response = self.post_pipette_page(stock_unit=self.tips_carton_unit)

        # 200 = the page is shown again with an error, nothing was saved.
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, "Select a valid choice")
        self.assertFalse(InventoryStock.objects.exists())

    def test_order_with_own_unit_is_saved(self):
        response = self.post_pipette_page(order_unit=self.pipette_bag_unit)

        self.assertEqual(response.status_code, 302)
        order = Order.objects.get(material=self.pipette)
        self.assertEqual(order.order_unit, self.pipette_bag_unit)

    def test_order_with_unit_of_another_material_is_rejected(self):
        response = self.post_pipette_page(order_unit=self.tips_carton_unit)

        self.assertEqual(response.status_code, 200)
        self.assertContains(response, "Select a valid choice")
        self.assertFalse(Order.objects.exists())
