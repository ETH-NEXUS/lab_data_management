from django.db import migrations


def remove_harvest_project_links(apps, schema_editor):
    """
    The ids stored so far are ids of Harvest projects. Kimai numbers its
    projects differently, so an old id would point to a wrong Kimai project.
    The notes taken from Harvest stay as text. The lab links the projects to
    Kimai again by hand.
    """
    Project = apps.get_model("core", "Project")
    Project.objects.filter(kimai_id__isnull=False).update(kimai_id=None)


class Migration(migrations.Migration):
    dependencies = [
        ("core", "0027_rename_harvest_fields_to_kimai"),
    ]

    operations = [
        # The removed Harvest ids cannot be brought back, so going backwards
        # leaves the projects without a link
        migrations.RunPython(remove_harvest_project_links, migrations.RunPython.noop),
    ]
