"""
Projects of this app can be linked to a project in Kimai, the time tracking
of the lab. They then take over its name and comment.
"""

import logging

import requests
from django.conf import settings
from django.http import JsonResponse
from django.shortcuts import get_object_or_404
from rest_framework.decorators import api_view, permission_classes
from rest_framework.permissions import IsAuthenticated

from core.models import Project

from .kimai_client import KimaiClient

logger = logging.getLogger(__name__)

client = KimaiClient(settings.KIMAI_URL, settings.KIMAI_API_TOKEN)

KIMAI_UNAVAILABLE = "Kimai could not be asked, please try again later."
KIMAI_NOT_SET_UP = "Kimai is not set up on this server."


def kimai_is_set_up() -> bool:
    """Kimai needs both the address of the installation and an API token."""
    return bool(settings.KIMAI_URL) and bool(settings.KIMAI_API_TOKEN)


def kimai_unavailable(error: requests.RequestException) -> JsonResponse:
    """The answer when Kimai cannot be reached or answers with an error."""
    logger.warning("Kimai request failed: %s", error)
    return JsonResponse({"error": KIMAI_UNAVAILABLE}, status=502)


def project_for_the_ui(kimai_project: dict) -> dict:
    """
    Only what the UI needs of a Kimai project, e.g.
    {"id": 7, "name": "Screening 2026", "comment": "..."}

    Kimai also sends the teams of a project with the names and email addresses
    of their members and the contact data of customers. None of that may reach
    the browser.
    """
    return {
        "id": kimai_project["id"],
        "name": kimai_project["name"],
        "comment": kimai_project.get("comment"),
    }


# Both views are for logged in users only. As DRF views they also check the
# CSRF token of the update, which is a POST because it changes the project.
@api_view(["GET"])
@permission_classes([IsAuthenticated])
def kimai_projects(request):
    """
    The Kimai projects the user can choose from, e.g.
    {"projects": [{"id": 7, "name": "Screening 2026", "comment": "..."}]}
    """
    if not kimai_is_set_up():
        return JsonResponse({"projects": []})

    try:
        # Kimai answers with the list itself, not with a dict around it
        projects = client.get("projects")
    except requests.RequestException as error:
        return kimai_unavailable(error)

    name_filter = settings.KIMAI_PROJECT_FILTER
    if name_filter:
        projects = [project for project in projects if name_filter in project["name"]]
    return JsonResponse(
        {"projects": [project_for_the_ui(project) for project in projects]}
    )


@api_view(["POST"])
@permission_classes([IsAuthenticated])
def update_kimai_info(request, project_id):
    """Takes over the name and the comment of the linked Kimai project."""
    project = get_object_or_404(Project, id=project_id)
    if not project.kimai_id:
        return JsonResponse({"success": True})
    if not kimai_is_set_up():
        return JsonResponse({"error": KIMAI_NOT_SET_UP}, status=400)

    try:
        kimai_project = client.get(f"projects/{project.kimai_id}")
    except requests.HTTPError as error:
        if error.response.status_code == 404:
            message = f"Project {project.kimai_id} is no longer in Kimai."
            return JsonResponse({"error": message}, status=404)
        return kimai_unavailable(error)
    except requests.RequestException as error:
        return kimai_unavailable(error)

    project.name = kimai_project["name"]
    project.kimai_notes = kimai_project.get("comment")
    project.save()
    return JsonResponse({"success": True})
