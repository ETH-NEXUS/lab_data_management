from django.contrib.auth import get_user_model
from django.urls import reverse
from django.utils import timezone
from rest_framework import status
from rest_framework.test import APITestCase

from core.models import Project
from inventory.dynamic_models import InventoryStock, Order, Room, Sector
from inventory.history_models import InventoryChangeRecord
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class StockProjectTestCase(APITestCase):
    """
    Shared test data: one material with a stock unit, one sector and two projects.
    It holds no tests itself.
    """

    def setUp(self):
        user = User.objects.create_user(
            username="stock-project-user",
            password="test-password",
        )
        self.client.force_authenticate(user=user)

        item_type = ItemType.objects.create(name="Consumable")
        unit_of_measure = UnitOfMeasure.objects.create(name="piece")
        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="3.1")
        self.material = MaterialMaster.objects.create(
            product_name="PCR plates",
            item_type=item_type,
        )
        self.stock_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=unit_of_measure,
            base_units_per_unit="1",
            is_stock_unit=True,
        )

        self.aceto_project = Project.objects.create(name="Aceto")
        self.ruef_project = Project.objects.create(name="Ruef")

    def _create_stock(self, project=None):
        return InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.stock_unit,
            quantity="5",
            minimum_quantity="0",
            project=project,
        )

    def _patch_project(self, stock, project_id):
        return self.client.patch(
            reverse("inventory-stock-detail", args=[stock.id]),
            {"project_id": project_id},
            format="json",
        )


class InventoryStockProjectTests(StockProjectTestCase):
    """
    Covers the project of one stock entry: it is set, changed and removed
    through the stock endpoint, and the stock list can be filtered and sorted by it.

    Request examples:
    - PATCH /inventory/stocks/14/ {"project_id": 4}
    - PATCH /inventory/stocks/14/ {"project_id": null}
    - GET /inventory/stocks/?project=4
    - GET /inventory/stocks/?ordering=project
    """

    def _get_stock_ids(self, query_params):
        """
        Returns the stock ids of the list in the order the server sent them.
        """
        response = self.client.get(reverse("inventory-stock-list"), query_params)

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        return [stock["id"] for stock in response.data["results"]]

    def test_project_is_set_changed_and_removed(self):
        stock = self._create_stock()

        response = self._patch_project(stock, self.aceto_project.id)
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertEqual(response.data["project"], {"id": self.aceto_project.id, "name": "Aceto"})
        stock.refresh_from_db()
        self.assertEqual(stock.project, self.aceto_project)

        response = self._patch_project(stock, self.ruef_project.id)
        self.assertEqual(response.data["project"]["name"], "Ruef")
        stock.refresh_from_db()
        self.assertEqual(stock.project, self.ruef_project)

        response = self._patch_project(stock, None)
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertIsNone(response.data["project"])
        stock.refresh_from_db()
        self.assertIsNone(stock.project)

    def test_patch_of_another_field_keeps_the_project(self):
        stock = self._create_stock(project=self.aceto_project)

        response = self.client.patch(
            reverse("inventory-stock-detail", args=[stock.id]),
            {"notes": "1 open box"},
            format="json",
        )

        self.assertEqual(response.status_code, status.HTTP_200_OK)
        stock.refresh_from_db()
        self.assertEqual(stock.project, self.aceto_project)

    def test_unknown_project_is_rejected(self):
        stock = self._create_stock()

        response = self._patch_project(stock, 999999)

        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn("project_id", response.data)

    def test_list_shows_the_project(self):
        stock = self._create_stock(project=self.aceto_project)
        stock_without_project = self._create_stock()

        response = self.client.get(reverse("inventory-stock-list"))

        project_by_stock_id = {entry["id"]: entry["project"] for entry in response.data["results"]}
        self.assertEqual(project_by_stock_id[stock.id], {"id": self.aceto_project.id, "name": "Aceto"})
        self.assertIsNone(project_by_stock_id[stock_without_project.id])

    def test_two_entries_of_one_material_keep_different_projects(self):
        aceto_stock = self._create_stock(project=self.aceto_project)
        ruef_stock = self._create_stock(project=self.ruef_project)

        self.assertEqual(self._get_stock_ids({"project": str(self.aceto_project.id)}), [aceto_stock.id])
        self.assertEqual(self._get_stock_ids({"project": str(self.ruef_project.id)}), [ruef_stock.id])

    def test_project_filter_with_a_value_that_is_not_a_number_returns_an_empty_list(self):
        self._create_stock(project=self.aceto_project)

        for value in ["abc", "-5", "²"]:
            self.assertEqual(self._get_stock_ids({"project": value}), [], value)

    def test_sorting_by_project_keeps_entries_without_a_project_last(self):
        ruef_stock = self._create_stock(project=self.ruef_project)
        stock_without_project = self._create_stock()
        aceto_stock = self._create_stock(project=self.aceto_project)

        self.assertEqual(
            self._get_stock_ids({"ordering": "project"}),
            [aceto_stock.id, ruef_stock.id, stock_without_project.id],
        )
        self.assertEqual(
            self._get_stock_ids({"ordering": "-project"}),
            [ruef_stock.id, aceto_stock.id, stock_without_project.id],
        )

    def test_deleting_the_project_keeps_the_stock_entry(self):
        stock = self._create_stock(project=self.aceto_project)

        self.aceto_project.delete()

        stock.refresh_from_db()
        self.assertIsNone(stock.project)


class InventoryStockProjectHistoryTests(StockProjectTestCase):
    """
    Covers the history rows written when the project of a stock entry is involved.
    """

    def _create_stock_through_the_api(self, extra_payload):
        payload = {
            "material_id": self.material.id,
            "sector_ids": [self.sector.id],
            "stock_unit_id": self.stock_unit.id,
            "quantity": "2",
            "minimum_quantity": "0",
        }
        payload.update(extra_payload)

        response = self.client.post(reverse("inventory-stock-list"), payload, format="json")

        self.assertEqual(response.status_code, status.HTTP_201_CREATED)
        return InventoryStock.objects.get(id=response.data["id"])

    def _create_order(self, project):
        return Order.objects.create(
            material=self.material,
            order_unit=self.stock_unit,
            amount="2",
            order_date=timezone.now(),
            status=Order.STATUS_PRODUCT_ARRIVED,
            project=project,
        )

    def _get_last_history_row(self, stock, performed_action):
        return (
            InventoryChangeRecord.objects.filter(inventory_stock=stock, performed_action=performed_action)
            .order_by("-id")
            .first()
        )

    def test_created_entry_records_its_own_project_not_the_one_of_the_order(self):
        order = self._create_order(project=self.ruef_project)

        stock = self._create_stock_through_the_api(
            {"source_order_id": order.id, "project_id": self.aceto_project.id}
        )

        self.assertEqual(stock.project, self.aceto_project)
        history_row = self._get_last_history_row(stock, InventoryChangeRecord.ACTION_STOCK_CREATED)
        self.assertEqual(history_row.project, self.aceto_project)

    def test_created_entry_without_a_project_does_not_take_the_project_of_the_order(self):
        order = self._create_order(project=self.ruef_project)

        stock = self._create_stock_through_the_api({"source_order_id": order.id})

        # The field stays empty: the project of the order is only a suggestion in the app.
        self.assertIsNone(stock.project)
        # The history row keeps naming the project of the order, as before.
        history_row = self._get_last_history_row(stock, InventoryChangeRecord.ACTION_STOCK_CREATED)
        self.assertEqual(history_row.project, self.ruef_project)

    def test_project_change_is_written_to_the_history_note(self):
        stock = self._create_stock()

        self._patch_project(stock, self.aceto_project.id)
        history_row = self._get_last_history_row(stock, InventoryChangeRecord.ACTION_STOCK_UPDATED)
        self.assertEqual(history_row.project, self.aceto_project)
        self.assertIn("Project set to Aceto.", history_row.notes)

        self._patch_project(stock, self.ruef_project.id)
        history_row = self._get_last_history_row(stock, InventoryChangeRecord.ACTION_STOCK_UPDATED)
        self.assertIn("Project changed from Aceto to Ruef.", history_row.notes)

        self._patch_project(stock, None)
        history_row = self._get_last_history_row(stock, InventoryChangeRecord.ACTION_STOCK_UPDATED)
        self.assertIsNone(history_row.project)
        self.assertIn("Project Ruef removed.", history_row.notes)

    def test_update_without_a_project_change_adds_nothing_about_the_project(self):
        stock = self._create_stock(project=self.aceto_project)

        self.client.patch(
            reverse("inventory-stock-detail", args=[stock.id]),
            {"notes": "1 open box"},
            format="json",
        )

        history_row = self._get_last_history_row(stock, InventoryChangeRecord.ACTION_STOCK_UPDATED)
        self.assertNotIn("Project", history_row.notes)
