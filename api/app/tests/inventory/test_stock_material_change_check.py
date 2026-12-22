from django.contrib.auth import get_user_model
from django.core.exceptions import ValidationError
from django.test import TestCase
from django.urls import reverse

from core.models import Project
from inventory.dynamic_models import InventoryStock, MaterialUsage, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()

MESSAGE_START = "The material cannot be changed: 1 usage record(s) were already booked"


class StockMaterialChangeCheckTests(TestCase):
    """
    A stock entry that already has usage records cannot be moved to another material.
    """

    def setUp(self):
        superuser = User.objects.create_superuser(username="material-change-admin", password="test-password")
        self.client.force_login(superuser)

        item_type = ItemType.objects.create(name="Consumable")
        bag = UnitOfMeasure.objects.create(name="bag")

        self.plates = MaterialMaster.objects.create(product_name="PCR plates", item_type=item_type)
        self.plate_bag = MaterialUnit.objects.create(
            material=self.plates, unit=bag, base_units_per_unit="10", is_stock_unit=True
        )
        self.pipettes = MaterialMaster.objects.create(product_name="Pipettes 10mL", item_type=item_type)
        self.pipette_bag = MaterialUnit.objects.create(
            material=self.pipettes, unit=bag, base_units_per_unit="50", is_stock_unit=True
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

    def add_usage(self):
        MaterialUsage.objects.create(
            project=Project.objects.create(name="Aceto"),
            inventory_stock=self.stock,
            usage_unit=self.plate_bag,
            quantity_used="1",
        )

    def move_stock_to_pipettes(self):
        self.stock.material = self.pipettes
        self.stock.stock_unit = self.pipette_bag

    def build_stock_form_data(self):
        """
        Returns the data the stock entry page would send unchanged.

        Returned data example:
        - {"material": 3, "stock_unit": 8, "quantity": Decimal("5"), "usages-TOTAL_FORMS": 1, ...}
        """
        response = self.client.get(self.stock_url)
        form_data = {}

        form = response.context["adminform"].form
        for field_name in form.fields:
            value = form[field_name].value()
            form_data[field_name] = "" if value is None else value

        # Every inline needs its counters and the ids of its rows.
        for inline_admin_formset in response.context["inline_admin_formsets"]:
            formset = inline_admin_formset.formset
            for inline_form in [formset.management_form, *formset.forms]:
                for field_name in inline_form.fields:
                    value = inline_form[field_name].value()
                    form_data[inline_form.add_prefix(field_name)] = "" if value is None else value

        return form_data

    def test_stock_without_usages_can_change_material(self):
        self.move_stock_to_pipettes()

        self.stock.full_clean()

    def test_stock_with_usages_cannot_change_material(self):
        self.add_usage()
        self.move_stock_to_pipettes()

        with self.assertRaises(ValidationError) as raised:
            self.stock.full_clean()

        self.assertEqual(list(raised.exception.message_dict), ["material"])
        self.assertIn(MESSAGE_START, raised.exception.message_dict["material"][0])

    def test_stock_with_usages_can_change_other_fields(self):
        self.add_usage()
        self.stock.quantity = "4"

        self.stock.full_clean()

    def test_admin_page_shows_the_reason_and_saves_nothing(self):
        self.add_usage()
        form_data = self.build_stock_form_data()
        form_data["material"] = self.pipettes.id
        form_data["stock_unit"] = self.pipette_bag.id

        response = self.client.post(self.stock_url, form_data)

        # 200 = the page is shown again with an error, nothing was saved.
        self.assertEqual(response.status_code, 200)
        self.assertContains(response, MESSAGE_START)
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.material, self.plates)

    def test_admin_page_moves_stock_without_usages(self):
        form_data = self.build_stock_form_data()
        form_data["material"] = self.pipettes.id
        form_data["stock_unit"] = self.pipette_bag.id

        response = self.client.post(self.stock_url, form_data)

        self.assertEqual(response.status_code, 302)
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.material, self.pipettes)
