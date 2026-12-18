"""
A small client for the REST API of Kimai
(https://www.kimai.org/documentation/rest-api.html).
"""

import logging

import requests

logger = logging.getLogger(__name__)

# Without a limit a request to a Kimai that does not answer would block a
# server worker forever
TIMEOUT_SECONDS = 10


class KimaiClient:
    def __init__(self, kimai_url, api_token):
        """
        kimai_url is the address of the Kimai installation without "/api",
        e.g. "https://kimai.example.org". The API token belongs to one Kimai
        user, so the client sees what this user is allowed to see.
        """
        # Every Kimai installation has its own address, the API is below /api/
        self.base_url = f"{(kimai_url or '').rstrip('/')}/api/"
        self.headers = {
            "Authorization": f"Bearer {api_token}",
            "Accept": "application/json",
        }

    def get(self, endpoint, params=None):
        """
        The answer of Kimai, a dict or a list, e.g.
        get("projects/7") -> {"id": 7, "name": "Screening 2026", "comment": "..."}
        get("projects") -> [{"id": 7, "name": "Screening 2026", ...}, ...]

        Raises requests.RequestException when Kimai cannot be reached or
        answers with an error.
        """
        response = requests.get(
            f"{self.base_url}{endpoint}",
            headers=self.headers,
            params=params,
            timeout=TIMEOUT_SECONDS,
        )
        if not response.ok:
            # The answer says what is wrong, e.g. that the token is not valid
            logger.error(
                "Kimai answered %s for %s: %s",
                response.status_code,
                endpoint,
                response.text,
            )
        response.raise_for_status()
        return response.json()
