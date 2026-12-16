from decimal import Decimal
from unittest.mock import patch

from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.history_models import InventoryChangeRecord
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure
from inventory.stock_adjustment import adjust_stock_quantity

User = get_user_model()


class InventoryStockQuantityAdjustmentTests(APITestCase):
    """
    Covers "Adjust stock" with a quantity that is added or removed in any unit of the material.

    One box holds 96 pieces, one carton holds 10 boxes (960 pieces).
    The stock is kept in boxes and starts with 5 boxes.
    """

    def setUp(self):
        self.user = User.objects.create_user(username="stock-adjust-user", password="test-password")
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
        self.carton_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="carton"),
            base_units_per_unit="960",
        )

        self.room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=self.room, name="3.1")
        self.stock = InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.box_unit,
            quantity="5",
            minimum_quantity="1",
        )

    def _adjust(self, direction, quantity, unit, stock=None):
        """
        Sends one adjustment through the API and returns the response.
        """
        payload = {"direction": direction, "quantity": quantity, "unit_id": unit.id}
        url = reverse("inventory-stock-adjust-quantity", args=[(stock or self.stock).id])
        return self.client.post(url, payload, format="json")

    def _stock_quantity(self):
        self.stock.refresh_from_db()
        return self.stock.quantity

    def _last_history_record(self):
        return InventoryChangeRecord.objects.filter(
            performed_action=InventoryChangeRecord.ACTION_STOCK_UPDATED,
            inventory_stock=self.stock,
        ).latest("id")

    # ---------- conversion ----------

    def test_add_cartons_increases_stock_by_converted_quantity(self):
        response = self._adjust("add", "2", self.carton_unit)

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        # 2 cartons * 10 boxes per carton = 20 boxes
        self.assertEqual(self._stock_quantity(), Decimal("25"))
        # The response already shows the new stock.
        self.assertEqual(Decimal(response.data["quantity"]), Decimal("25"))

    def test_remove_pieces_reduces_stock_by_converted_quantity(self):
        response = self._adjust("remove", "12", self.piece_unit)

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        # 12 pieces / 96 pieces per box = 0.125 box
        self.assertEqual(self._stock_quantity(), Decimal("4.875"))

    def test_remove_one_piece_rounds_to_six_decimals(self):
        response = self._adjust("remove", "1", self.piece_unit)

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        # 1 / 96 = 0.0104166... -> 0.010417
        self.assertEqual(self._stock_quantity(), Decimal("4.989583"))

    def test_removing_a_box_piece_by_piece_ends_at_exactly_zero(self):
        # A box holds 96 pieces, so a unit of 6.4 pieces fits 15 times into one box.
        # 1 of them is 0.066667 box, and 15 * 0.066667 = 1.000005 boxes: more than the one box in stock.
        tip_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="tip"),
            base_units_per_unit="6.4",
        )
        InventoryStock.objects.filter(id=self.stock.id).update(quantity="1")

        for _removal in range(15):
            response = self._adjust("remove", "1", tip_unit)
            self.assertEqual(response.status_code, status.HTTP_200_OK)

        self.assertEqual(self._stock_quantity(), Decimal("0"))
        self.assertIn("Stock: 0.066662 -> 0 [box].", self._last_history_record().notes)

    def test_remove_clearly_more_than_available_is_still_rejected_near_zero(self):
        InventoryStock.objects.filter(id=self.stock.id).update(quantity="0.066662")

        # 9 pieces / 96 pieces per box = 0.09375 box: far more than a rounding leftover above the stock.
        response = self._adjust("remove", "9", self.piece_unit)

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(self._stock_quantity(), Decimal("0.066662"))

    def test_adjust_in_stock_unit_changes_stock_by_same_quantity(self):
        self.assertEqual(self._adjust("add", "3", self.box_unit).status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("8"))

        self.assertEqual(self._adjust("remove", "1.5", self.box_unit).status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("6.5"))

    def test_adjust_applies_to_the_current_quantity_not_to_a_stale_one(self):
        # Someone else changed the stock after this user opened the panel.
        InventoryStock.objects.filter(id=self.stock.id).update(quantity="3")

        response = self._adjust("add", "1", self.box_unit)

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(self._stock_quantity(), Decimal("4"))

    def test_adjust_does_not_change_minimum_quantity(self):
        self._adjust("add", "2", self.carton_unit)

        self.stock.refresh_from_db()
        self.assertEqual(self.stock.minimum_quantity, Decimal("1"))

    # ---------- history ----------

    def test_add_writes_entered_quantity_and_stock_change_into_history(self):
        self._adjust("add", "2", self.carton_unit)

        record = self._last_history_record()
        # The delta stays in the entered unit; the note says what happened to the stock.
        self.assertEqual(record.quantity_delta, Decimal("2"))
        self.assertEqual(record.quantity_unit_id, self.carton_unit.id)
        self.assertEqual(record.performed_by_id, self.user.id)
        self.assertIn("Added 2 [carton]. Stock: 5 -> 25 [box].", record.notes)

    def test_remove_writes_negative_delta_into_history(self):
        self._adjust("remove", "12", self.piece_unit)

        record = self._last_history_record()
        self.assertEqual(record.quantity_delta, Decimal("-12"))
        self.assertEqual(record.quantity_unit_id, self.piece_unit.id)
        self.assertIn("Removed 12 [piece]. Stock: 5 -> 4.875 [box].", record.notes)

    # ---------- rejected input ----------

    def _assert_rejected_and_unchanged(self, response, error_field):
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn(error_field, response.data)
        self.assertEqual(self._stock_quantity(), Decimal("5"))
        self.assertFalse(
            InventoryChangeRecord.objects.filter(
                performed_action=InventoryChangeRecord.ACTION_STOCK_UPDATED,
                inventory_stock=self.stock,
            ).exists()
        )

    def test_remove_more_than_available_is_rejected(self):
        # 1 carton = 10 boxes, but only 5 boxes are in stock.
        response = self._adjust("remove", "1", self.carton_unit)

        self._assert_rejected_and_unchanged(response, "quantity")
        self.assertIn("Not enough stock", str(response.data["quantity"]))

    def test_zero_or_negative_quantity_is_rejected(self):
        self._assert_rejected_and_unchanged(self._adjust("add", "0", self.box_unit), "quantity")
        self._assert_rejected_and_unchanged(self._adjust("add", "-1", self.box_unit), "quantity")

    def test_unknown_direction_is_rejected(self):
        self._assert_rejected_and_unchanged(self._adjust("set", "1", self.box_unit), "direction")

    def test_unit_of_another_material_is_rejected(self):
        other_material = MaterialMaster.objects.create(product_name="Gloves", item_type=self.item_type)
        other_unit = MaterialUnit.objects.create(
            material=other_material,
            unit=UnitOfMeasure.objects.create(name="glove box"),
            base_units_per_unit="100",
        )

        self._assert_rejected_and_unchanged(self._adjust("add", "1", other_unit), "unit_id")

    def test_quantity_that_rounds_to_zero_in_the_stock_unit_is_rejected(self):
        # 0.00001 piece / 96 pieces per box = 0.0000001 box -> rounds to 0.000000
        response = self._adjust("add", "0.00001", self.piece_unit)

        self._assert_rejected_and_unchanged(response, "quantity")
        self.assertIn("rounds to 0", str(response.data["quantity"]))

    def test_response_is_still_returned_when_the_stock_is_archived_right_after_saving(self):
        def adjust_and_then_archive(*args, **kwargs):
            # Stands for another user archiving the entry between the save and the response.
            stock_change_note = adjust_stock_quantity(*args, **kwargs)
            InventoryStock.objects.filter(id=self.stock.id).update(is_archived=True)
            return stock_change_note

        with patch("inventory.viewsets.stocks.adjust_stock_quantity", side_effect=adjust_and_then_archive):
            response = self._adjust("add", "1", self.box_unit)

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(Decimal(response.data["quantity"]), Decimal("6"))
        self.assertEqual(self._stock_quantity(), Decimal("6"))

    def test_archived_stock_cannot_be_adjusted(self):
        InventoryStock.objects.filter(id=self.stock.id).update(is_archived=True)

        response = self._adjust("add", "1", self.box_unit)

        # Archived entries are hidden from every action except retrieve, archive and restore.
        self.assertEqual(response.status_code, status.HTTP_404_NOT_FOUND)
        self.assertEqual(self._stock_quantity(), Decimal("5"))

    def test_unauthenticated_request_is_rejected(self):
        self.client.force_authenticate(user=None)

        response = self._adjust("add", "1", self.box_unit)

        self.assertIn(response.status_code, [status.HTTP_401_UNAUTHORIZED, status.HTTP_403_FORBIDDEN])
        self.assertEqual(self._stock_quantity(), Decimal("5"))
