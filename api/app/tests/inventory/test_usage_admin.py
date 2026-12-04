from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse

from core.models import Project
from inventory.dynamic_models import InventoryStock, MaterialUsage, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class MaterialUsageAdminReadOnlyTests(TestCase):
    """
    Usages are view-only in the admin, even for a superuser.

    Changing them there would skip the stock deduction and the history row.
    """

    def setUp(self):
        self.superuser = User.objects.create_superuser(username="usage-admin", password="test-password")
        self.client.force_login(self.superuser)

        item_type = ItemType.objects.create(name="Consumable")
        material = MaterialMaster.objects.create(product_name="Filter tips", item_type=item_type)
        self.box_unit = MaterialUnit.objects.create(
            material=material,
            unit=UnitOfMeasure.objects.create(name="box"),
            base_units_per_unit="96",
            is_stock_unit=True,
        )
        room = Room.objects.create(name="C75")
        sector = Sector.objects.create(room=room, name="3.1")
        self.stock = InventoryStock.objects.create(
            material=material,
            sector=sector,
            stock_unit=self.box_unit,
            quantity="2",
            minimum_quantity="1",
        )
        self.project = Project.objects.create(name="Usage admin project")
        self.usage = MaterialUsage.objects.create(
            project=self.project,
            inventory_stock=self.stock,
            usage_unit=self.box_unit,
            quantity_used="1",
        )

    def test_usage_list_and_detail_can_be_viewed(self):
        list_response = self.client.get(reverse("admin:inventory_materialusage_changelist"))
        detail_response = self.client.get(reverse("admin:inventory_materialusage_change", args=[self.usage.id]))

        self.assertEqual(list_response.status_code, 200)
        self.assertEqual(detail_response.status_code, 200)

    def test_usage_cannot_be_added(self):
        response = self.client.get(reverse("admin:inventory_materialusage_add"))

        self.assertEqual(response.status_code, 403)

    def test_usage_cannot_be_changed(self):
        response = self.client.post(
            reverse("admin:inventory_materialusage_change", args=[self.usage.id]),
            {"quantity_used": "5"},
        )

        self.assertEqual(response.status_code, 403)
        self.usage.refresh_from_db()
        self.assertEqual(self.usage.quantity_used, 1)

    def test_usage_cannot_be_deleted(self):
        response = self.client.post(
            reverse("admin:inventory_materialusage_delete", args=[self.usage.id]),
            {"post": "yes"},
        )

        self.assertEqual(response.status_code, 403)
        self.assertTrue(MaterialUsage.objects.filter(id=self.usage.id).exists())

    def test_stock_page_shows_usages_without_edit_fields(self):
        response = self.client.get(reverse("admin:inventory_inventorystock_change", args=[self.stock.id]))

        self.assertEqual(response.status_code, 200)
        # A read-only inline renders no input for the quantity and no delete checkbox.
        self.assertNotContains(response, 'name="usages-0-quantity_used"')
        self.assertNotContains(response, 'name="usages-0-DELETE"')
