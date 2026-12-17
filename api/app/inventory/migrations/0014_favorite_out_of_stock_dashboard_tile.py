from django.db import migrations


# The tile is visible by default, so every user gets it on their next dashboard
# load. Position 11 puts it after the ten tiles seeded in migration 0011, which
# keeps the order of tiles a user has already arranged.
TILE_KEY = "favorite_out_of_stock"
TILE_NAME = "Favorite items empty or low in stock"
TILE_DEFAULT_POSITION = 11
TILE_IS_DEFAULT_VISIBLE = True


def add_favorite_out_of_stock_tile(apps, schema_editor):
    InventoryDashboardTile = apps.get_model("inventory", "InventoryDashboardTile")

    InventoryDashboardTile.objects.update_or_create(
        key=TILE_KEY,
        defaults={
            "name": TILE_NAME,
            "default_position": TILE_DEFAULT_POSITION,
            "is_default_visible": TILE_IS_DEFAULT_VISIBLE,
        },
    )


def remove_favorite_out_of_stock_tile(apps, schema_editor):
    InventoryDashboardTile = apps.get_model("inventory", "InventoryDashboardTile")

    # Deleting the tile also deletes each user's saved preference for it (cascade).
    InventoryDashboardTile.objects.filter(key=TILE_KEY).delete()


class Migration(migrations.Migration):
    dependencies = [
        ("inventory", "0013_materialusage_stock_quantity_deducted"),
    ]

    operations = [
        migrations.RunPython(
            add_favorite_out_of_stock_tile,
            remove_favorite_out_of_stock_tile,
        ),
    ]
