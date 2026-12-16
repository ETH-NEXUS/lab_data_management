from django.core.management.base import BaseCommand, CommandError
from django.db import connection

from inventory.inventory_data_deletion import count_inventory_data, delete_inventory_data


class Command(BaseCommand):
    help = (
        "Delete the inventory data (materials, stock entries, orders, rooms, sectors, "
        "usages, history). Without --delete, or with --dry-run, it only shows what would be deleted."
    )

    def add_arguments(self, parser):
        parser.add_argument(
            "--delete",
            action="store_true",
            help="Really delete. Without this option nothing is changed.",
        )
        parser.add_argument(
            "--dry-run",
            action="store_true",
            help="Only show what would be deleted, even if --delete is given.",
        )
        parser.add_argument(
            "--database-name",
            type=str,
            default="",
            help="Name of the connected database. Must be given together with --delete.",
        )

    def handle(self, *args, **options):
        connected_database_name = connection.settings_dict["NAME"]
        self.stdout.write(f"Connected database: {connected_database_name}")

        if options["dry_run"] or not options["delete"]:
            self.stdout.write("Nothing is deleted. Rows that --delete would remove:")
            self.write_counts(count_inventory_data())
            return

        # Typing the database name is a deliberate extra step, so that the command
        # cannot delete the inventory of a database the operator did not mean.
        if options["database_name"] != connected_database_name:
            raise CommandError(
                "Nothing was deleted: --database-name must be the name of the connected "
                f"database ('{connected_database_name}')."
            )

        deleted_counts = delete_inventory_data()
        self.stdout.write("Deleted rows:")
        self.write_counts(deleted_counts)

    def write_counts(self, counts):
        for label, count in counts.items():
            self.stdout.write(f"  {label}: {count}")
