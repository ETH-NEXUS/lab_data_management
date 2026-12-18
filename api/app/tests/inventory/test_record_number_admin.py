from datetime import date

from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse

from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class RecordNumberAdminTests(TestCase):
    """
    The number of an order, a stock entry and a material (the one the LDM
    shows, e.g. "Order #130") is visible in the admin and can be searched for.
    """

    def setUp(self):
        superuser = User.objects.create_superuser(username="record-number-admin", password="test-password")
        self.client.force_login(superuser)

        item_type = ItemType.objects.create(name="Consumable")
        self.material = MaterialMaster.objects.create(product_name="PCR plates", item_type=item_type)
        self.other_material = MaterialMaster.objects.create(product_name="Tips", item_type=item_type)
        unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="piece"),
            base_units_per_unit="1",
            is_stock_unit=True,
            is_order_unit=True,
        )
        # No digits in the names: the search also looks at room and sector names,
        # so a digit there could match the number of a record by accident.
        sector = Sector.objects.create(room=Room.objects.create(name="Cold room"), name="Shelf")

        # Two orders and two stock entries that look the same, apart from their number.
        self.order = Order.objects.create(
            material=self.material, order_unit=unit, amount="2", order_date=date(2026, 12, 1)
        )
        self.similar_order = Order.objects.create(
            material=self.material, order_unit=unit, amount="2", order_date=date(2026, 12, 1)
        )
        self.stock_from_order = InventoryStock.objects.create(
            material=self.material,
            sector=sector,
            stock_unit=unit,
            quantity="5",
            minimum_quantity="0",
            source_order=self.order,
        )
        self.similar_stock = InventoryStock.objects.create(
            material=self.material,
            sector=sector,
            stock_unit=unit,
            quantity="5",
            minimum_quantity="0",
        )

    def _get_listed_ids(self, list_url_name, search_text=None):
        query_params = {}
        if search_text is not None:
            query_params["q"] = search_text
        response = self.client.get(reverse(list_url_name), query_params)

        self.assertEqual(response.status_code, 200)
        return sorted(record.id for record in response.context["cl"].result_list)

    def test_the_number_is_the_first_column_of_the_three_lists(self):
        for list_url_name in (
            "admin:inventory_order_changelist",
            "admin:inventory_inventorystock_changelist",
            "admin:inventory_materialmaster_changelist",
        ):
            response = self.client.get(reverse(list_url_name))

            self.assertEqual(response.status_code, 200)
            self.assertEqual(response.context["cl"].list_display[1], "record_number", list_url_name)
            self.assertContains(response, '<th class="field-record_number">')

    def test_search_by_number_finds_exactly_that_record(self):
        self.assertEqual(
            self._get_listed_ids("admin:inventory_order_changelist", str(self.similar_order.id)),
            [self.similar_order.id],
        )
        self.assertEqual(
            self._get_listed_ids("admin:inventory_inventorystock_changelist", str(self.similar_stock.id)),
            [self.similar_stock.id],
        )
        self.assertEqual(
            self._get_listed_ids("admin:inventory_materialmaster_changelist", str(self.other_material.id)),
            [self.other_material.id],
        )

    def test_search_by_text_still_works(self):
        self.assertEqual(
            self._get_listed_ids("admin:inventory_order_changelist", "PCR"),
            [self.order.id, self.similar_order.id],
        )
        self.assertEqual(
            self._get_listed_ids("admin:inventory_inventorystock_changelist", "PCR"),
            [self.stock_from_order.id, self.similar_stock.id],
        )
        self.assertEqual(
            self._get_listed_ids("admin:inventory_materialmaster_changelist", "Tips"),
            [self.other_material.id],
        )

    def test_the_number_is_shown_on_the_page_of_one_record(self):
        for change_url_name, record in (
            ("admin:inventory_order_change", self.order),
            ("admin:inventory_inventorystock_change", self.stock_from_order),
            ("admin:inventory_materialmaster_change", self.material),
        ):
            response = self.client.get(reverse(change_url_name, args=[record.id]))

            self.assertEqual(response.status_code, 200)
            self.assertContains(response, f'<div class="readonly">{record.id}</div>')

    def test_the_material_page_shows_the_numbers_of_its_orders_and_stock_entries(self):
        response = self.client.get(reverse("admin:inventory_materialmaster_change", args=[self.material.id]))

        self.assertEqual(response.status_code, 200)
        for record in (self.order, self.similar_order, self.stock_from_order, self.similar_stock):
            self.assertContains(response, f"<p>{record.id}</p>")

    def test_a_stock_entry_shows_the_order_it_was_created_from(self):
        order_url = reverse("admin:inventory_order_change", args=[self.order.id])
        order_link = f'<a href="{order_url}">#{self.order.id}</a>'

        page_response = self.client.get(
            reverse("admin:inventory_inventorystock_change", args=[self.stock_from_order.id])
        )
        list_response = self.client.get(reverse("admin:inventory_inventorystock_changelist"))

        self.assertContains(page_response, order_link)
        self.assertContains(list_response, order_link, count=1)

    def test_the_order_of_a_stock_entry_cannot_be_changed_in_the_admin(self):
        response = self.client.get(
            reverse("admin:inventory_inventorystock_change", args=[self.stock_from_order.id])
        )

        self.assertNotIn("source_order", response.context["adminform"].form.fields)
