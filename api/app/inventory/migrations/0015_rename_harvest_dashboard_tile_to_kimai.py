from django.db import migrations


# The tile is renamed in place, so each user's saved position and visibility
# for it stay as they are.
OLD_TILE_KEY = "harvest_project_usages"
OLD_TILE_NAME = "Items recently linked to a Harvest project"
NEW_TILE_KEY = "kimai_project_usages"
NEW_TILE_NAME = "Items recently linked to a Kimai project"


def rename_tile_to_kimai(apps, schema_editor):
    InventoryDashboardTile = apps.get_model("inventory", "InventoryDashboardTile")
    InventoryDashboardTile.objects.filter(key=OLD_TILE_KEY).update(
        key=NEW_TILE_KEY, name=NEW_TILE_NAME
    )


def rename_tile_to_harvest(apps, schema_editor):
    InventoryDashboardTile = apps.get_model("inventory", "InventoryDashboardTile")
    InventoryDashboardTile.objects.filter(key=NEW_TILE_KEY).update(
        key=OLD_TILE_KEY, name=OLD_TILE_NAME
    )


class Migration(migrations.Migration):
    dependencies = [
        ("inventory", "0014_favorite_out_of_stock_dashboard_tile"),
    ]

    operations = [
        migrations.RunPython(rename_tile_to_kimai, rename_tile_to_harvest),
    ]
