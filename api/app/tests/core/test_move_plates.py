"""
Tests for moving plates into another experiment through the API, as the project
page does.
"""

from unittest import mock

from django.contrib.auth import get_user_model
from rest_framework import status
from rest_framework.test import APITestCase

from core.models import Experiment, Plate, Project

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
            barcode="RKS_031226_1", experiment=self.source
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

    def test_without_experiment_id_nothing_is_moved(self, *refreshes):
        # The name was sent before; it is not accepted any more
        response = self.client.post(
            URL,
            {"experiment": "Target", "plate_barcodes": ["RKS_031226_1"]},
            format="json",
        )

        self.assertEqual(status.HTTP_400_BAD_REQUEST, response.status_code)
        self.assertEqual(self.source, self.experiment_in_database())
