"""
Tests for moving plates into another experiment through the API, as the project
page does.
"""

from unittest import mock

from django.contrib.admin.sites import AdminSite
from django.contrib.auth import get_user_model
from django.forms.models import model_to_dict
from rest_framework import status
from rest_framework.test import APITestCase

from core.admin import PlateAdmin
from core.models import Experiment, Plate, PlateDimension, PlateInfo, Project

URL = "/api/experiments/move_plates/"


# The materialized views are refreshed concurrently, which a test transaction
# does not allow, and the views are not what is tested here
@mock.patch("core.views.experiments.ExperimentDetail.refresh")
@mock.patch("core.views.experiments.WellDetail.refresh")
@mock.patch("core.views.experiments.PlateDetail.refresh")
class MovePlatesTest(APITestCase):
    fixtures = ["plate_dimensions"]

    def setUp(self):
        self.project = Project.objects.create(name="Project")
        self.source = Experiment.objects.create(name="Source", project=self.project)
        self.target = Experiment.objects.create(name="Target", project=self.project)
        self.plate = Plate.objects.create(
            barcode="RKS_031226_1",
            experiment=self.source,
            dimension=PlateDimension.objects.get(name="dim_384_16x24"),
        )
        user = get_user_model().objects.create_user(
            username="tester", password="test-password"
        )
        self.client.force_authenticate(user=user)

    def experiment_in_database(self):
        self.plate.refresh_from_db()
        return self.plate.experiment

    def test_the_plates_are_moved_to_the_experiment_with_the_id(self, *refreshes):
        response = self.client.post(
            URL,
            {"experiment_id": self.target.id, "plate_barcodes": ["RKS_031226_1"]},
            format="json",
        )

        self.assertEqual(status.HTTP_200_OK, response.status_code)
        self.assertEqual(self.target, self.experiment_in_database())

    def add_plate_info(self, plate, experiment, label, condition):
        return PlateInfo.objects.create(
            plate=plate,
            experiment=experiment,
            label=label,
            condition=condition,
            lib_plate_barcode="NA",
            replicate="1",
            measurement_time="2026-12-03T10:00:00+01:00",
            cell_type="HeLa",
        )

    def move_the_plate_to(self, experiment):
        return self.client.post(
            URL,
            {"experiment_id": experiment.id, "plate_barcodes": ["RKS_031226_1"]},
            format="json",
        )

    def plate_info_of(self, experiment):
        """E.g. [("RKS_031226_1", "Lum", "KO")], sorted."""
        rows = PlateInfo.objects.filter(experiment=experiment)
        return sorted(rows.values_list("plate__barcode", "label", "condition"))

    def test_the_plate_information_moves_with_the_plate(self, *refreshes):
        self.add_plate_info(self.plate, self.source, "Lum", "KO")
        self.add_plate_info(self.plate, self.source, "Fluo", "WT")
        other_plate = Plate.objects.create(
            barcode="RKS_031226_2", experiment=self.source
        )
        self.add_plate_info(other_plate, self.source, "Lum", "stays")

        response = self.move_the_plate_to(self.target)

        self.assertEqual(status.HTTP_200_OK, response.status_code)
        self.assertEqual(
            [("RKS_031226_1", "Fluo", "WT"), ("RKS_031226_1", "Lum", "KO")],
            self.plate_info_of(self.target),
        )
        self.assertEqual(
            [("RKS_031226_2", "Lum", "stays")], self.plate_info_of(self.source)
        )

    def test_rows_left_behind_by_an_earlier_move_are_replaced(self, *refreshes):
        # Before, a move left the rows in the old experiment. "Lum" of the target
        # is such a row; "Fluo" of the target has no newer row and is kept.
        self.add_plate_info(self.plate, self.target, "Lum", "left behind")
        self.add_plate_info(self.plate, self.target, "Fluo", "kept")
        self.add_plate_info(self.plate, self.source, "Lum", "current")

        self.move_the_plate_to(self.target)

        self.assertEqual(
            [("RKS_031226_1", "Fluo", "kept"), ("RKS_031226_1", "Lum", "current")],
            self.plate_info_of(self.target),
        )
        self.assertEqual([], self.plate_info_of(self.source))

    def test_a_move_to_its_own_experiment_keeps_the_plate_information(self, *refreshes):
        self.add_plate_info(self.plate, self.source, "Lum", "KO")

        response = self.move_the_plate_to(self.source)

        self.assertEqual(status.HTTP_200_OK, response.status_code)
        self.assertEqual(
            [("RKS_031226_1", "Lum", "KO")], self.plate_info_of(self.source)
        )

    def test_the_same_name_in_another_project_is_not_mixed_up(self, *refreshes):
        other_project = Project.objects.create(name="Other project")
        same_name = Experiment.objects.create(name="Target", project=other_project)

        response = self.client.post(
            URL,
            {"experiment_id": same_name.id, "plate_barcodes": ["RKS_031226_1"]},
            format="json",
        )

        self.assertEqual(status.HTTP_200_OK, response.status_code)
        self.assertEqual(same_name, self.experiment_in_database())

    def test_an_unknown_experiment_id_is_not_found(self, *refreshes):
        response = self.client.post(
            URL,
            {"experiment_id": 999999, "plate_barcodes": ["RKS_031226_1"]},
            format="json",
        )

        self.assertEqual(status.HTTP_404_NOT_FOUND, response.status_code)
        self.assertEqual(self.source, self.experiment_in_database())

    def test_an_experiment_id_that_is_not_a_number_is_refused(self, *refreshes):
        for experiment_id in ("abc", "1", [1], True, 1.5, None):
            response = self.client.post(
                URL,
                {"experiment_id": experiment_id, "plate_barcodes": ["RKS_031226_1"]},
                format="json",
            )

            self.assertEqual(status.HTTP_400_BAD_REQUEST, response.status_code)
            self.assertEqual(
                {"error": "Parameter 'experiment_id' must be a number."},
                response.data,
            )
        self.assertEqual(self.source, self.experiment_in_database())

    def test_an_unknown_barcode_moves_no_plate_at_all(self, *refreshes):
        response = self.client.post(
            URL,
            {
                "experiment_id": self.target.id,
                "plate_barcodes": ["RKS_031226_1", "NOT_THERE"],
            },
            format="json",
        )

        self.assertEqual(status.HTTP_404_NOT_FOUND, response.status_code)
        self.assertEqual(
            {"error": "Plate NOT_THERE does not exist. No plate was moved."},
            response.data,
        )
        self.assertEqual(self.source, self.experiment_in_database())

    def test_barcodes_that_are_not_a_list_are_refused(self, *refreshes):
        for body in (
            {"experiment_id": self.target.id},
            {"experiment_id": self.target.id, "plate_barcodes": "RKS_031226_1"},
        ):
            response = self.client.post(URL, body, format="json")

            self.assertEqual(status.HTTP_400_BAD_REQUEST, response.status_code)
        self.assertEqual(self.source, self.experiment_in_database())

    def test_a_new_experiment_in_the_admin_takes_the_plate_information_along(
        self, *refreshes
    ):
        self.add_plate_info(self.plate, self.source, "Lum", "KO")
        plate_admin = PlateAdmin(Plate, AdminSite())
        form_class = plate_admin.get_form(request=None, obj=self.plate, change=True)
        # What the admin page sends: the saved values with another experiment
        values = model_to_dict(self.plate)
        values["experiment"] = self.target.id
        filled_in = {name: value for name, value in values.items() if value is not None}
        form = form_class(data=filled_in, instance=self.plate)
        self.assertTrue(form.is_valid(), form.errors)

        plate_admin.save_model(
            request=None, obj=form.save(commit=False), form=form, change=True
        )

        self.assertEqual(self.target, self.experiment_in_database())
        self.assertEqual(
            [("RKS_031226_1", "Lum", "KO")], self.plate_info_of(self.target)
        )
        self.assertEqual([], self.plate_info_of(self.source))

    def test_without_experiment_id_nothing_is_moved(self, *refreshes):
        # The name was sent before; it is not accepted any more
        response = self.client.post(
            URL,
            {"experiment": "Target", "plate_barcodes": ["RKS_031226_1"]},
            format="json",
        )

        self.assertEqual(status.HTTP_400_BAD_REQUEST, response.status_code)
        self.assertEqual(self.source, self.experiment_in_database())
