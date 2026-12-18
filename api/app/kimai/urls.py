from django.urls import path
from . import views

urlpatterns = [
    path("kimai_projects/", views.kimai_projects, name="kimai_projects"),
    path(
        "update_kimai_info/<int:project_id>/",
        views.update_kimai_info,
        name="update_kimai_info",
    ),
]
