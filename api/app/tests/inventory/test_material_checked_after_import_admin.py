from django.contrib.auth import get_user_model
from django.test import TestCase
from django.urls import reverse

from inventory.static_models import ItemType, MaterialMaster

User = get_user_model()


class MaterialCheckedAfterImportAdminTests(TestCase):
    """
    The "checked after import" box of a material is ticked directly in the
    material list of the admin, and the list can be filtered by it.
    """

    def setUp(self):
        superuser = User.objects.create_superuser(username="material-checked-admin", password="test-password")
        self.client.force_login(superuser)

        item_type = ItemType.objects.create(name="Consumable")
        self.material = MaterialMaster.objects.create(product_name="PCR plates", item_type=item_type)
        self.list_url = reverse("admin:inventory_materialmaster_changelist")

    def test_new_material_is_not_checked(self):
        self.assertFalse(self.material.checked_after_import)

    def test_box_is_ticked_in_the_material_list(self):
        # The data the list sends when the box of its only row is ticked and "Save" is pressed.
        response = self.client.post(
            self.list_url,
            {
                "form-TOTAL_FORMS": "1",
                "form-INITIAL_FORMS": "1",
                "form-0-id": self.material.id,
                "form-0-checked_after_import": "on",
                "_save": "Save",
            },
        )

        self.assertEqual(response.status_code, 302)
        self.material.refresh_from_db()
        self.assertTrue(self.material.checked_after_import)

    def test_list_is_filtered_by_the_box(self):
        response = self.client.get(self.list_url, {"checked_after_import__exact": "1"})

        self.assertEqual(response.status_code, 200)
        self.assertEqual(list(response.context["cl"].result_list), [])
