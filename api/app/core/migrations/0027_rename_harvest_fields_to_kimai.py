from django.db import migrations


class Migration(migrations.Migration):
    dependencies = [
        ("core", "0026_experiment_stats_count_every_plate"),
    ]

    operations = [
        migrations.RenameField(
            model_name="project",
            old_name="harvest_id",
            new_name="kimai_id",
        ),
        migrations.RenameField(
            model_name="project",
            old_name="harvest_notes",
            new_name="kimai_notes",
        ),
    ]
