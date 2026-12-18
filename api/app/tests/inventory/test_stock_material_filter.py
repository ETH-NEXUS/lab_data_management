from django.contrib.auth import get_user_model
from django.urls import reverse
from rest_framework import status
from rest_framework.test import APITestCase

from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class InventoryStockMaterialFilterTests(APITestCase):
    """
    Covers the request behind the "stock entries of this material" block
    in the stock details panel.

    Request example:
    - GET /inventory/stocks/?material=902
    """

    def setUp(self):
        user = User.objects.create_user(
            username="material-filter-user",
            password="test-password",
        )
        self.client.force_authenticate(user=user)

        self.item_type = ItemType.objects.create(name="Consumable")
        self.unit_of_measure = UnitOfMeasure.objects.create(name="piece")
        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="3.1")

        self.pipette_material, self.pipette_unit = self._create_material("Serological pipette 5mL")
        self.other_material, self.other_unit = self._create_material("PCR plates")

    def _create_material(self, product_name):
        """
        Creates one material with one stock unit.

        Returned data example:
        - (<MaterialMaster: Serological pipette 5mL>, <MaterialUnit: piece>)
        """
        material = MaterialMaster.objects.create(
            product_name=product_name,
            item_type=self.item_type,
        )
        material_unit = MaterialUnit.objects.create(
            material=material,
            unit=self.unit_of_measure,
            base_units_per_unit="1",
            is_stock_unit=True,
        )
        return material, material_unit

    def _create_stock(self, material, stock_unit, quantity, is_archived=False):
        return InventoryStock.objects.create(
            material=material,
            sector=self.sector,
            stock_unit=stock_unit,
            quantity=quantity,
            minimum_quantity="0",
            is_archived=is_archived,
        )

    def _get_stock_ids(self, url_name, query_params=None):
        response = self.client.get(reverse(url_name), query_params or {})

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        return sorted(stock["id"] for stock in response.data["results"])

    def test_returns_all_entries_of_the_material_including_empty_ones(self):
        filled_entry = self._create_stock(self.pipette_material, self.pipette_unit, "400")
        second_filled_entry = self._create_stock(self.pipette_material, self.pipette_unit, "500")
        empty_entry = self._create_stock(self.pipette_material, self.pipette_unit, "0")
        self._create_stock(self.other_material, self.other_unit, "7")

        stock_ids = self._get_stock_ids(
            "inventory-stock-list",
            {"material": str(self.pipette_material.id)},
        )

        self.assertEqual(
            stock_ids,
            sorted([filled_entry.id, second_filled_entry.id, empty_entry.id]),
        )

    def test_archived_entries_are_left_out(self):
        active_entry = self._create_stock(self.pipette_material, self.pipette_unit, "400")
        self._create_stock(self.pipette_material, self.pipette_unit, "500", is_archived=True)

        stock_ids = self._get_stock_ids(
            "inventory-stock-list",
            {"material": str(self.pipette_material.id)},
        )

        self.assertEqual(stock_ids, [active_entry.id])

    def test_list_without_the_parameter_still_returns_every_material(self):
        pipette_entry = self._create_stock(self.pipette_material, self.pipette_unit, "400")
        other_entry = self._create_stock(self.other_material, self.other_unit, "7")

        stock_ids = self._get_stock_ids("inventory-stock-list")

        self.assertEqual(stock_ids, sorted([pipette_entry.id, other_entry.id]))

    def test_unknown_material_returns_an_empty_list(self):
        self._create_stock(self.pipette_material, self.pipette_unit, "400")

        stock_ids = self._get_stock_ids("inventory-stock-list", {"material": "999999"})

        self.assertEqual(stock_ids, [])

    def test_value_that_is_not_a_number_returns_an_empty_list(self):
        self._create_stock(self.pipette_material, self.pipette_unit, "400")

        # "²" is a digit character but not a number: it must not cause a server error either.
        for value in ["abc", "-5", "²"]:
            stock_ids = self._get_stock_ids("inventory-stock-list", {"material": value})

            self.assertEqual(stock_ids, [], value)

    def test_parameter_also_narrows_the_low_stock_list(self):
        # The low-stock list shares the same filter function, so the parameter works there too.
        empty_pipette_entry = self._create_stock(self.pipette_material, self.pipette_unit, "0")
        self._create_stock(self.other_material, self.other_unit, "0")

        stock_ids = self._get_stock_ids(
            "inventory-stock-low-stock",
            {"material": str(self.pipette_material.id)},
        )

        self.assertEqual(stock_ids, [empty_pipette_entry.id])
