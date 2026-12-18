"""
The Kimai views: the list of Kimai projects and taking over the name and
comment of a Kimai project into a project of this app.

The Kimai client is always replaced by a mock, so no test calls Kimai.
"""

from unittest import mock

import requests
from django.contrib.auth.models import User
from django.test import Client, TestCase, override_settings
from django.urls import reverse

from core.models import Project

# Shortened projects as GET <Kimai address>/api/projects lists them
SCREENING = {"id": 7, "name": "SNL Screening 2026", "comment": "Comment from Kimai"}
OTHER = {"id": 8, "name": "Other project", "comment": None}


def kimai_error(status_code):
    """The error KimaiClient.get raises when Kimai answers with this status."""
    response = requests.Response()
    response.status_code = status_code
    return requests.HTTPError(f"{status_code} from Kimai", response=response)


def kimai_answer(endpoint, params=None):
    """Answers like Kimai: "projects" lists them, "projects/7" is one project."""
    if endpoint == "projects":
        return [SCREENING, OTHER]
    for project in (SCREENING, OTHER):
        if endpoint == f"projects/{project['id']}":
            return project
    raise kimai_error(404)


@override_settings(
    KIMAI_URL="https://kimai.example.org",
    KIMAI_API_TOKEN="token",
    KIMAI_PROJECT_FILTER=None,
)
class KimaiViewsTest(TestCase):
    def setUp(self):
        self.client.force_login(User.objects.create_user("tester"))
        patcher = mock.patch("kimai.views.client.get", side_effect=kimai_answer)
        self.kimai_get = patcher.start()
        self.addCleanup(patcher.stop)

    def projects(self):
        return self.client.get(reverse("kimai_projects"))

    def update(self, project):
        return self.client.post(reverse("update_kimai_info", args=[project.id]))

    def test_the_kimai_projects_are_listed(self):
        response = self.projects()

        self.assertEqual({"projects": [SCREENING, OTHER]}, response.json())

    def test_only_id_name_and_comment_of_a_project_reach_the_ui(self):
        member = {"user": {"username": "anna", "email": "anna@example.org"}}
        project_with_team = {
            "id": 9,
            "name": "With team",
            "comment": "Comment",
            "customer": 3,
            "teams": [{"id": 1, "name": "Lab", "members": [member]}],
        }
        self.kimai_get.side_effect = None
        self.kimai_get.return_value = [project_with_team]

        response = self.projects()

        self.assertEqual(
            {"projects": [{"id": 9, "name": "With team", "comment": "Comment"}]},
            response.json(),
        )
        self.assertNotIn("anna@example.org", response.content.decode())

    @override_settings(KIMAI_PROJECT_FILTER="SNL")
    def test_only_projects_with_the_filter_text_in_their_name_are_listed(self):
        response = self.projects()

        self.assertEqual({"projects": [SCREENING]}, response.json())

    @override_settings(KIMAI_API_TOKEN=None)
    def test_without_a_token_the_list_is_empty_and_kimai_is_not_asked(self):
        response = self.projects()

        self.assertEqual({"projects": []}, response.json())
        self.kimai_get.assert_not_called()

    @override_settings(KIMAI_URL=None)
    def test_without_the_address_the_list_is_empty_and_kimai_is_not_asked(self):
        response = self.projects()

        self.assertEqual({"projects": []}, response.json())
        self.kimai_get.assert_not_called()

    def test_the_list_says_so_when_kimai_cannot_be_reached(self):
        self.kimai_get.side_effect = requests.ConnectionError("no network")

        response = self.projects()

        self.assertEqual(502, response.status_code)
        self.assertIn("Kimai could not be asked", response.json()["error"])

    def test_the_name_and_comment_are_taken_from_kimai(self):
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = self.update(project)

        self.assertEqual({"success": True}, response.json())
        project.refresh_from_db()
        self.assertEqual("SNL Screening 2026", project.name)
        self.assertEqual("Comment from Kimai", project.kimai_notes)
        self.kimai_get.assert_called_once_with("projects/7")

    def test_a_project_without_kimai_id_stays_as_it_is(self):
        project = Project.objects.create(name="Manual project")

        response = self.update(project)

        self.assertEqual({"success": True}, response.json())
        project.refresh_from_db()
        self.assertEqual("Manual project", project.name)
        self.assertIsNone(project.kimai_notes)
        self.kimai_get.assert_not_called()

    def test_a_project_that_is_no_longer_in_kimai_answers_404(self):
        project = Project.objects.create(name="Old name", kimai_id=99)

        response = self.update(project)

        self.assertEqual(404, response.status_code)
        self.assertEqual(
            {"error": "Project 99 is no longer in Kimai."}, response.json()
        )
        project.refresh_from_db()
        self.assertEqual("Old name", project.name)

    def test_an_update_says_so_when_kimai_refuses_the_token(self):
        self.kimai_get.side_effect = kimai_error(401)
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = self.update(project)

        self.assertEqual(502, response.status_code)
        project.refresh_from_db()
        self.assertEqual("Old name", project.name)

    def test_an_update_says_so_when_kimai_cannot_be_reached(self):
        self.kimai_get.side_effect = requests.Timeout("too slow")
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = self.update(project)

        self.assertEqual(502, response.status_code)

    @override_settings(KIMAI_API_TOKEN=None)
    def test_an_update_without_a_token_says_so_and_kimai_is_not_asked(self):
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = self.update(project)

        self.assertEqual(400, response.status_code)
        self.assertEqual(
            {"error": "Kimai is not set up on this server."}, response.json()
        )
        self.kimai_get.assert_not_called()

    def test_an_unknown_project_answers_404(self):
        response = self.client.post(reverse("update_kimai_info", args=[999999]))

        self.assertEqual(404, response.status_code)

    def test_without_login_both_views_are_refused_and_kimai_is_not_asked(self):
        self.client.logout()
        project = Project.objects.create(name="Old name", kimai_id=7)

        responses = [self.projects(), self.update(project)]

        self.assertEqual([403, 403], [response.status_code for response in responses])
        self.kimai_get.assert_not_called()
        project.refresh_from_db()
        self.assertEqual("Old name", project.name)

    def test_an_update_with_get_is_refused(self):
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = self.client.get(reverse("update_kimai_info", args=[project.id]))

        self.assertEqual(405, response.status_code)
        self.kimai_get.assert_not_called()

    def test_an_update_without_csrf_token_is_refused(self):
        client = Client(enforce_csrf_checks=True)
        client.force_login(User.objects.get(username="tester"))
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = client.post(reverse("update_kimai_info", args=[project.id]))

        self.assertEqual(403, response.status_code)
        self.assertIn("CSRF", response.json()["detail"])
        self.kimai_get.assert_not_called()

    def test_an_update_with_csrf_token_works_like_the_ui(self):
        # The UI gets the CSRF cookie first and sends the token in a header
        client = Client(enforce_csrf_checks=True)
        client.force_login(User.objects.get(username="tester"))
        client.get(reverse("auth-cookie"))
        token = client.cookies["csrftoken"].value
        project = Project.objects.create(name="Old name", kimai_id=7)

        response = client.post(
            reverse("update_kimai_info", args=[project.id]),
            HTTP_X_CSRFTOKEN=token,
        )

        self.assertEqual({"success": True}, response.json())
        project.refresh_from_db()
        self.assertEqual("SNL Screening 2026", project.name)
