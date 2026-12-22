from datetime import date

from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse

from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class MaterialUnitFormChoicesAdminTests(TestCase):
    """
    The own admin page of a stock entry and of an order offers only the units
    of that record's material, without the icons that edit the unit itself.
    """

    def setUp(self):
        superuser = User.objects.create_superuser(username="unit-choices-admin", password="test-password")
        self.client.force_login(superuser)

        item_type = ItemType.objects.create(name="Consumable")
        bag = UnitOfMeasure.objects.create(name="bag")

        self.pipettes = MaterialMaster.objects.create(product_name="Pipettes 10mL", item_type=item_type)
        self.pipette_bag = MaterialUnit.objects.create(
            material=self.pipettes, unit=bag, base_units_per_unit="50", is_stock_unit=True
        )
        self.plates = MaterialMaster.objects.create(product_name="PCR plates", item_type=item_type)
        self.plate_bag = MaterialUnit.objects.create(
            material=self.plates, unit=bag, base_units_per_unit="10", is_stock_unit=True
        )

        room = Room.objects.create(name="C75")
        self.stock = InventoryStock.objects.create(
            material=self.plates,
            sector=Sector.objects.create(room=room, name="3.1"),
            stock_unit=self.plate_bag,
            quantity="5",
            minimum_quantity="0",
        )
        self.stock_url = reverse("admin:inventory_inventorystock_change", args=[self.stock.id])

    def _build_stock_form_data(self):
        """
        Returns the data the stock entry page would send unchanged.

        Returned data example:
        - {"material": 3, "stock_unit": 8, "quantity": Decimal("5"), "usages-TOTAL_FORMS": 0, ...}
        """
        response = self.client.get(self.stock_url)
        form_data = {}

        form = response.context["adminform"].form
        for field_name in form.fields:
            value = form[field_name].value()
            form_data[field_name] = "" if value is None else value

        # Every inline needs its counters, also when it has no rows.
        for inline_admin_formset in response.context["inline_admin_formsets"]:
            management_form = inline_admin_formset.formset.management_form
            for field_name in management_form.fields:
                value = management_form[field_name].value()
                form_data[management_form.add_prefix(field_name)] = "" if value is None else value

        return form_data

    def test_stock_page_offers_only_units_of_its_material(self):
        response = self.client.get(self.stock_url)

        unit_field = response.context["adminform"].form.fields["stock_unit"]
        self.assertEqual(list(unit_field.queryset), [self.plate_bag])

    def test_stock_page_has_no_icons_that_edit_the_unit(self):
        response = self.client.get(self.stock_url)

        self.assertNotContains(response, 'id="change_id_stock_unit"')
        self.assertNotContains(response, 'id="add_id_stock_unit"')
        self.assertNotContains(response, 'id="delete_id_stock_unit"')

    def test_stock_entry_is_moved_to_another_material(self):
        form_data = self._build_stock_form_data()

        # First save: only the material is changed. The old unit is refused,
        # and the page comes back with the units of the new material.
        form_data["material"] = self.pipettes.id
        response = self.client.post(self.stock_url, form_data)

        self.assertEqual(response.status_code, 200)
        unit_field = response.context["adminform"].form.fields["stock_unit"]
        self.assertEqual(list(unit_field.queryset), [self.pipette_bag])

        # Second save: with the unit of the new material.
        form_data["stock_unit"] = self.pipette_bag.id
        response = self.client.post(self.stock_url, form_data)

        self.assertEqual(response.status_code, 302)
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.material, self.pipettes)
        self.assertEqual(self.stock.stock_unit, self.pipette_bag)

    def test_new_stock_page_opens_without_a_material(self):
        response = self.client.get(reverse("admin:inventory_inventorystock_add"))

        self.assertEqual(response.status_code, 200)
        self.assertNotContains(response, 'id="change_id_stock_unit"')

    def test_order_page_offers_only_units_of_its_material(self):
        order = Order.objects.create(
            material=self.plates, order_unit=self.plate_bag, amount="2", order_date=date(2026, 12, 1)
        )

        response = self.client.get(reverse("admin:inventory_order_change", args=[order.id]))

        self.assertEqual(response.status_code, 200)
        unit_field = response.context["adminform"].form.fields["order_unit"]
        self.assertEqual(list(unit_field.queryset), [self.plate_bag])
        self.assertNotContains(response, 'id="change_id_order_unit"')
