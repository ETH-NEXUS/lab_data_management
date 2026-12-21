from importlib import import_module
from pathlib import Path

from django.core.management.base import BaseCommand, CommandError

from helpers.logger import logger
from inventory.static_models import (
    Brand,
    DeviceType,
    ItemType,
    Manufacturer,
    MaterialAttribute,
    UnitOfMeasure,
    Vendor,
)

seed_data_module = import_module("inventory.import.utils.seed_data")
bulk_seed_named_values = seed_data_module.bulk_seed_named_values
load_json_file = seed_data_module.load_json_file


def seed_table_if_empty(model_class, values):
    """
    Seed one lookup table, but only while it has no rows at all.
    Returns number of newly created records.

    This command runs on every start of the API container (see entrypoint.sh).
    Without this check, every value a user deleted in the admin would be
    created again on the next restart.

    Example:
    - seed_table_if_empty(UnitOfMeasure, ["piece", "box"]) on an empty table -> 2
    - the same call on a table that already has rows -> 0
    """
    if model_class.objects.exists():
        logger.info(f"Skipped seeding {model_class.__name__}: the table already has rows.")
        return 0

    return bulk_seed_named_values(model_class, values)


class Command(BaseCommand):
    help = "Seed static inventory lookup values from a JSON file. Tables that already have rows are left unchanged."

    def add_arguments(self, parser):
        parser.add_argument(
            "--file",
            type=str,
            default=None,
            help="Optional path to the JSON seed file.",
        )

    def handle(self, *args, **options):
        default_file = (
            Path(__file__).resolve().parents[2]
            / "import"
            / "initial_data"
            / "inventory_static_seed.json"
        )
        file_path = Path(options["file"]) if options["file"] else default_file

        if not file_path.exists():
            logger.error(f"Seed file does not exist: {file_path}")
            raise CommandError(f"Seed file does not exist: {file_path}")

        logger.info(f"Loading static inventory seed data from: {file_path}")
        data = load_json_file(file_path)

        created_manufacturers = seed_table_if_empty(
            Manufacturer, data.get("manufacturers", [])
        )
        created_brands = seed_table_if_empty(
            Brand, data.get("brands", [])
        )
        created_vendors = seed_table_if_empty(
            Vendor, data.get("vendors", [])
        )
        created_device_types = seed_table_if_empty(
            DeviceType, data.get("device_types", [])
        )
        created_item_types = seed_table_if_empty(
            ItemType, data.get("item_types", [])
        )
        created_attributes = seed_table_if_empty(
            MaterialAttribute, data.get("material_attributes", [])
        )
        created_units = seed_table_if_empty(
            UnitOfMeasure, data.get("units_of_measure", [])
        )

        logger.info(f"Created {created_manufacturers} manufacturers.")
        logger.info(f"Created {created_brands} brands.")
        logger.info(f"Created {created_vendors} vendors.")
        logger.info(f"Created {created_device_types} device types.")
        logger.info(f"Created {created_item_types} item types.")
        logger.info(f"Created {created_attributes} material attributes.")
        logger.info(f"Created {created_units} units of measure.")
        logger.info("Static inventory data seeded successfully.")
