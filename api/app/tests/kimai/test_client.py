"""
The Kimai client. requests.get is replaced by a mock, so no test calls Kimai.
"""

from unittest import mock

import requests
from django.test import SimpleTestCase

from kimai.kimai_client import TIMEOUT_SECONDS, KimaiClient


def kimai_response(status_code, text):
    response = requests.Response()
    response.status_code = status_code
    response._content = text.encode()
    return response


class KimaiClientTest(SimpleTestCase):
    def setUp(self):
        self.client = KimaiClient("https://kimai.example.org", "token")

    @mock.patch("kimai.kimai_client.requests.get")
    def test_the_answer_is_returned_as_kimai_sent_it(self, get):
        get.return_value = kimai_response(200, '{"id": 7, "name": "Screening"}')

        answer = self.client.get("projects/7")

        self.assertEqual({"id": 7, "name": "Screening"}, answer)
        get.assert_called_once_with(
            "https://kimai.example.org/api/projects/7",
            headers=self.client.headers,
            params=None,
            timeout=TIMEOUT_SECONDS,
        )

    def test_the_token_is_sent_as_bearer_token(self):
        self.assertEqual("Bearer token", self.client.headers["Authorization"])

    def test_a_slash_at_the_end_of_the_address_does_not_matter(self):
        client = KimaiClient("https://kimai.example.org/", "token")

        self.assertEqual("https://kimai.example.org/api/", client.base_url)

    @mock.patch("kimai.kimai_client.requests.get")
    def test_an_error_of_kimai_is_logged_and_raised(self, get):
        get.return_value = kimai_response(401, '{"message": "Invalid credentials"}')

        with self.assertLogs("kimai.kimai_client", "ERROR") as logs:
            with self.assertRaises(requests.HTTPError):
                self.client.get("projects")

        self.assertIn("Kimai answered 401 for projects", logs.output[0])
        self.assertIn("Invalid credentials", logs.output[0])
