from decimal import Decimal

from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from core.models import Project
from inventory.dynamic_models import InventoryStock, MaterialUsage, Room, Sector
from inventory.history_models import InventoryChangeRecord
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class MaterialUsageStockQuantityTests(APITestCase):
    """
    Covers how recording, editing and deleting a usage changes the stock quantity.

    The stock is kept in boxes of 96 pieces and starts with 2 boxes (192 pieces).
    """

    def setUp(self):
        self.user = User.objects.create_user(username="usage-stock-user", password="test-password")
        self.client.force_authenticate(user=self.user)

        self.item_type = ItemType.objects.create(name="Consumable")
        self.material = MaterialMaster.objects.create(product_name="Filter tips", item_type=self.item_type)
        self.piece_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="piece"),
            base_units_per_unit="1",
            is_base_unit=True,
        )
        self.box_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="box"),
            base_units_per_unit="96",
            is_stock_unit=True,
        )

        self.room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=self.room, name="3.1")
        self.stock = InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.box_unit,
            quantity="2",
            minimum_quantity="1",
        )
        self.project = Project.objects.create(name="Usage stock project")

    def _create_usage(self, quantity_used, usage_unit=None, stock=None):
        """
        Records one usage through the API and returns the response.
        """
        payload = {
            "project_id": self.project.id,
            "inventory_stock_id": (stock or self.stock).id,
            "usage_unit_id": (usage_unit or self.piece_unit).id,
            "quantity_used": quantity_used,
        }
        return self.client.post(reverse("inventory-material-usage-list"), payload, format="json")

    def _update_usage(self, usage_id, payload):
        return self.client.patch(
            reverse("inventory-material-usage-detail", args=[usage_id]), payload, format="json"
        )

    def _delete_usage(self, usage_id):
        return self.client.delete(reverse("inventory-material-usage-detail", args=[usage_id]))

    def _stock_quantity(self, stock=None):
        stock = stock or self.stock
        stock.refresh_from_db()
        return stock.quantity

    def _archive_stock(self, stock):
        # A direct update, because `stock.save()` would also write back the
        # quantity this test object loaded before the usage changed it.
        InventoryStock.objects.filter(id=stock.id).update(is_archived=True)

    def _create_other_stock(self, quantity):
        """
        A second stock entry of the same material on another shelf.
        """
        other_sector = Sector.objects.create(room=self.room, name="3.2")
        return InventoryStock.objects.create(
            material=self.material,
            sector=other_sector,
            stock_unit=self.box_unit,
            quantity=quantity,
            minimum_quantity="1",
        )

    # ---------- create ----------

    def test_create_in_another_unit_reduces_stock_by_converted_quantity(self):
        response = self._create_usage("12")

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        # 12 pieces / 96 pieces per box = 0.125 box
        self.assertEqual(self._stock_quantity(), Decimal("1.875"))

        usage = MaterialUsage.objects.get(id=response.data["id"])
        self.assertEqual(usage.stock_quantity_deducted, Decimal("0.125"))
        # The response already shows the reduced stock.
        self.assertEqual(Decimal(response.data["inventory_stock"]["quantity"]), Decimal("1.875"))

    def test_create_in_stock_unit_reduces_stock_by_same_quantity(self):
        response = self._create_usage("1", usage_unit=self.box_unit)

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        self.assertEqual(self._stock_quantity(), Decimal("1"))

    def test_create_rounds_converted_quantity_to_six_decimals(self):
        response = self._create_usage("1")

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        # 1 / 96 = 0.0104166... -> 0.010417
        usage = MaterialUsage.objects.get(id=response.data["id"])
        self.assertEqual(usage.stock_quantity_deducted, Decimal("0.010417"))
        self.assertEqual(self._stock_quantity(), Decimal("1.989583"))

    def test_create_writes_stock_change_into_history_note(self):
        response = self._create_usage("12")

        record = InventoryChangeRecord.objects.get(
            performed_action=InventoryChangeRecord.ACTION_USAGE_CREATED,
            material_usage_id=response.data["id"],
        )
        # The delta stays in the usage unit; the note says what happened to the stock.
        self.assertEqual(record.quantity_delta, Decimal("12"))
        self.assertEqual(record.quantity_unit_id, self.piece_unit.id)
        self.assertIn("Stock: 2 -> 1.875 [box].", record.notes)

    def test_create_updates_inventory_status(self):
        # 120 pieces = 1.25 boxes -> 0.75 box left, below the minimum of 1 box
        self._create_usage("120")
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.inventory_status, "low")

        # the remaining 72 pieces -> nothing left
        response = self._create_usage("72")
        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        self.stock.refresh_from_db()
        self.assertEqual(self.stock.quantity, Decimal("0"))
        self.assertEqual(self.stock.inventory_status, "out_of_stock")

    def test_create_more_than_available_is_rejected(self):
        # 2 boxes hold 192 pieces
        response = self._create_usage("193")

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn("Not enough stock: 2 [box] available", response.data["quantity_used"][0])
        self.assertEqual(self._stock_quantity(), Decimal("2"))
        self.assertEqual(MaterialUsage.objects.count(), 0)
        self.assertEqual(InventoryChangeRecord.objects.count(), 0)

    def test_create_with_unit_of_another_material_is_rejected(self):
        other_material = MaterialMaster.objects.create(product_name="Gloves M", item_type=self.item_type)
        foreign_unit = MaterialUnit.objects.create(
            material=other_material,
            unit=UnitOfMeasure.objects.create(name="glove"),
            base_units_per_unit="1",
        )

        response = self._create_usage("1", usage_unit=foreign_unit)

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn("usage_unit_id", response.data)
        self.assertEqual(self._stock_quantity(), Decimal("2"))
        self.assertEqual(MaterialUsage.objects.count(), 0)

    def test_create_with_zero_or_negative_quantity_is_rejected(self):
        for quantity_used in ("0", "-12"):
            response = self._create_usage(quantity_used)

            self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
            self.assertIn("quantity_used", response.data)

        self.assertEqual(self._stock_quantity(), Decimal("2"))
        self.assertEqual(MaterialUsage.objects.count(), 0)

    def test_create_on_archived_stock_is_rejected(self):
        self._archive_stock(self.stock)

        response = self._create_usage("12")

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn("inventory_stock_id", response.data)
        self.assertEqual(self._stock_quantity(), Decimal("2"))

    # ---------- update ----------

    def test_update_quantity_applies_only_the_difference(self):
        usage_id = self._create_usage("12").data["id"]

        response = self._update_usage(usage_id, {"quantity_used": "24"})

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        # 24 pieces = 0.25 box in total
        self.assertEqual(self._stock_quantity(), Decimal("1.75"))
        self.assertEqual(MaterialUsage.objects.get(id=usage_id).stock_quantity_deducted, Decimal("0.25"))

        record = InventoryChangeRecord.objects.get(performed_action=InventoryChangeRecord.ACTION_USAGE_UPDATED)
        self.assertIn("Stock: 1.875 -> 1.75 [box].", record.notes)

    def test_update_unit_recalculates_the_deduction(self):
        usage_id = self._create_usage("1").data["id"]

        response = self._update_usage(usage_id, {"usage_unit_id": self.box_unit.id})

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        # 1 piece became 1 box; the rounded 0.010417 box came back exactly.
        self.assertEqual(self._stock_quantity(), Decimal("1"))

    def test_update_to_another_stock_returns_to_old_and_takes_from_new(self):
        other_stock = self._create_other_stock("3")
        usage_id = self._create_usage("12").data["id"]

        response = self._update_usage(usage_id, {"inventory_stock_id": other_stock.id})

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("2"))
        self.assertEqual(self._stock_quantity(other_stock), Decimal("2.875"))

    def test_update_to_more_than_available_is_rejected_and_changes_nothing(self):
        usage_id = self._create_usage("12").data["id"]

        # 192 pieces exist in total, 12 of them are already in this usage
        response = self._update_usage(usage_id, {"quantity_used": "193"})

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(self._stock_quantity(), Decimal("1.875"))
        usage = MaterialUsage.objects.get(id=usage_id)
        self.assertEqual(usage.quantity_used, Decimal("12"))
        self.assertEqual(usage.stock_quantity_deducted, Decimal("0.125"))

    def test_update_can_use_the_quantity_it_gives_back(self):
        usage_id = self._create_usage("12").data["id"]

        # all 192 pieces: possible only because the old 12 pieces come back first
        response = self._update_usage(usage_id, {"quantity_used": "192"})

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("0"))

    def test_update_on_archived_stock_is_allowed_as_a_correction(self):
        usage_id = self._create_usage("12").data["id"]
        self._archive_stock(self.stock)

        response = self._update_usage(usage_id, {"quantity_used": "6"})

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("1.9375"))

    def test_update_moving_usage_onto_archived_stock_is_rejected(self):
        archived_stock = self._create_other_stock("3")
        self._archive_stock(archived_stock)
        usage_id = self._create_usage("12").data["id"]

        response = self._update_usage(usage_id, {"inventory_stock_id": archived_stock.id})

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(self._stock_quantity(), Decimal("1.875"))
        self.assertEqual(self._stock_quantity(archived_stock), Decimal("3"))

    # ---------- delete ----------

    def test_delete_returns_the_deducted_quantity(self):
        usage_id = self._create_usage("12").data["id"]

        response = self._delete_usage(usage_id)

        self.assertEqual(response.status_code, status.HTTP_204_NO_CONTENT)
        self.assertEqual(self._stock_quantity(), Decimal("2"))

        record = InventoryChangeRecord.objects.get(performed_action=InventoryChangeRecord.ACTION_USAGE_DELETED)
        self.assertIn("Stock: 1.875 -> 2 [box].", record.notes)

    def test_delete_returns_exactly_what_was_taken_after_unit_factor_changed(self):
        usage_id = self._create_usage("12").data["id"]
        self.box_unit.base_units_per_unit = "100"
        self.box_unit.save()

        self._delete_usage(usage_id)

        # 0.125 box was taken, so 0.125 box comes back (not 12 / 100 = 0.12).
        self.assertEqual(self._stock_quantity(), Decimal("2"))

    def test_delete_on_archived_stock_is_allowed(self):
        usage_id = self._create_usage("12").data["id"]
        self._archive_stock(self.stock)

        response = self._delete_usage(usage_id)

        self.assertEqual(response.status_code, status.HTTP_204_NO_CONTENT)
        self.assertEqual(self._stock_quantity(), Decimal("2"))

    # ---------- usages recorded before automatic deduction ----------

    def _create_old_usage(self):
        """
        A usage as it was stored before this feature: nothing was taken from the stock.
        """
        return MaterialUsage.objects.create(
            project=self.project,
            inventory_stock=self.stock,
            usage_unit=self.piece_unit,
            quantity_used="12",
        )

    def test_updating_an_old_usage_never_changes_stock(self):
        old_usage = self._create_old_usage()
        other_stock = self._create_other_stock("3")

        quantity_response = self._update_usage(old_usage.id, {"quantity_used": "96"})
        move_response = self._update_usage(old_usage.id, {"inventory_stock_id": other_stock.id})

        self.assertEqual(quantity_response.status_code, status.HTTP_200_OK)
        self.assertEqual(move_response.status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("2"))
        self.assertEqual(self._stock_quantity(other_stock), Decimal("3"))

        old_usage.refresh_from_db()
        self.assertIsNone(old_usage.stock_quantity_deducted)
        record = InventoryChangeRecord.objects.filter(
            performed_action=InventoryChangeRecord.ACTION_USAGE_UPDATED
        ).first()
        self.assertNotIn("Stock", record.notes)

    def test_deleting_an_old_usage_never_changes_stock(self):
        old_usage = self._create_old_usage()

        response = self._delete_usage(old_usage.id)

        self.assertEqual(response.status_code, status.HTTP_204_NO_CONTENT)
        self.assertEqual(self._stock_quantity(), Decimal("2"))
