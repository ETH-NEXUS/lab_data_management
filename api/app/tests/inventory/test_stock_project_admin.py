from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse

from core.models import Project
from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.static_models import ItemType, MaterialMaster, MaterialUnit, UnitOfMeasure

User = get_user_model()


class InventoryStockProjectAdminTests(TestCase):
    """
    The project of a stock entry is visible and editable in the admin:
    on the stock entry page, in the stock list and on the material page.
    """

    def setUp(self):
        superuser = User.objects.create_superuser(username="stock-project-admin", password="test-password")
        self.client.force_login(superuser)

        item_type = ItemType.objects.create(name="Consumable")
        self.material = MaterialMaster.objects.create(product_name="PCR plates", item_type=item_type)
        stock_unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="piece"),
            base_units_per_unit="1",
            is_stock_unit=True,
        )
        room = Room.objects.create(name="C75")
        sector = Sector.objects.create(room=room, name="3.1")

        self.aceto_project = Project.objects.create(name="Aceto")
        self.ruef_project = Project.objects.create(name="Ruef")

        self.aceto_stock = InventoryStock.objects.create(
            material=self.material,
            sector=sector,
            stock_unit=stock_unit,
            quantity="5",
            minimum_quantity="0",
            project=self.aceto_project,
        )
        self.stock_without_project = InventoryStock.objects.create(
            material=self.material,
            sector=sector,
            stock_unit=stock_unit,
            quantity="3",
            minimum_quantity="0",
        )

    def _get_listed_stock_ids(self, query_params):
        response = self.client.get(reverse("admin:inventory_inventorystock_changelist"), query_params)

        self.assertEqual(response.status_code, 200)
        return sorted(stock.id for stock in response.context["cl"].result_list)

    def _build_change_form_data(self, stock):
        """
        Returns the data the admin page of one stock entry would send unchanged.

        Returned data example:
        - {"material": 3, "sector": 7, "quantity": Decimal("5"), "project": 4, "notes": "",
           "usages-TOTAL_FORMS": 0, "usages-INITIAL_FORMS": 0, ...}
        """
        response = self.client.get(reverse("admin:inventory_inventorystock_change", args=[stock.id]))
        self.assertEqual(response.status_code, 200)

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

    def _save_change_form(self, stock, form_data):
        response = self.client.post(
            reverse("admin:inventory_inventorystock_change", args=[stock.id]),
            form_data,
        )

        # The admin answers a successful save with a redirect to the list.
        # A page with status 200 here means the form was shown again with errors.
        self.assertEqual(response.status_code, 302)
        stock.refresh_from_db()

    def test_stock_page_has_the_project_field(self):
        form_data = self._build_change_form_data(self.aceto_stock)

        self.assertEqual(form_data["project"], self.aceto_project.id)

    def test_project_is_changed_and_removed_on_the_stock_page(self):
        form_data = self._build_change_form_data(self.aceto_stock)

        form_data["project"] = self.ruef_project.id
        self._save_change_form(self.aceto_stock, form_data)
        self.assertEqual(self.aceto_stock.project, self.ruef_project)

        form_data["project"] = ""
        self._save_change_form(self.aceto_stock, form_data)
        self.assertIsNone(self.aceto_stock.project)

    def test_stock_list_shows_and_filters_by_project(self):
        self.assertEqual(
            self._get_listed_stock_ids({}),
            sorted([self.aceto_stock.id, self.stock_without_project.id]),
        )
        self.assertEqual(
            self._get_listed_stock_ids({"project__id__exact": self.aceto_project.id}),
            [self.aceto_stock.id],
        )
        self.assertEqual(
            self._get_listed_stock_ids({"project__isnull": "True"}),
            [self.stock_without_project.id],
        )

    def test_stock_list_search_finds_the_project_name(self):
        self.assertEqual(self._get_listed_stock_ids({"q": "Aceto"}), [self.aceto_stock.id])

    def test_material_page_shows_the_project_of_each_stock_entry(self):
        response = self.client.get(reverse("admin:inventory_materialmaster_change", args=[self.material.id]))

        self.assertEqual(response.status_code, 200)
        stock_formsets = [
            inline_admin_formset.formset
            for inline_admin_formset in response.context["inline_admin_formsets"]
            if inline_admin_formset.formset.model is InventoryStock
        ]
        self.assertEqual(len(stock_formsets), 1)

        project_by_stock_id = {
            form.instance.id: form["project"].value()
            for form in stock_formsets[0].forms
            if form.instance.id is not None
        }
        self.assertEqual(
            project_by_stock_id,
            {self.aceto_stock.id: self.aceto_project.id, self.stock_without_project.id: None},
        )
