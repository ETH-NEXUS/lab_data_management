import re

from django.contrib.auth import get_user_model
from django.core.management.base import BaseCommand, CommandError
from django.db import transaction

from inventory.dynamic_models import Order


class Command(BaseCommand):
    help = (
        "Link imported orders to users. The inventory import keeps the Excel text of "
        "'Who Ordered' in the order notes ('Who ordered: AG'); this command sets the "
        "user of such orders. Example: link_order_users AG=anna@example.org DK=dan@example.org"
    )

    def add_arguments(self, parser):
        parser.add_argument(
            "pairs",
            nargs="+",
            help="One or more pairs TEXT=EMAIL, e.g. AG=anna@example.org",
        )
        parser.add_argument(
            "--dry-run",
            action="store_true",
            help="Only show what would be linked.",
        )

    @transaction.atomic
    def handle(self, *args, **options):
        for pair in options["pairs"]:
            if "=" not in pair:
                raise CommandError(f"'{pair}' is not a pair TEXT=EMAIL.")

            who_ordered_text, email = pair.split("=", 1)
            orders = find_unlinked_orders(who_ordered_text)
            users = list(get_user_model().objects.filter(email__iexact=email))

            # Without exactly one user the orders stay as they are; the other pairs go on.
            if len(users) != 1:
                self.stdout.write(
                    f"{who_ordered_text}: {len(users)} users with e-mail {email}, "
                    f"{len(orders)} orders left unchanged"
                )
                continue

            user = users[0]
            for order in orders:
                order.who_ordered = user
                order.save(update_fields=["who_ordered"])

            self.stdout.write(f"{who_ordered_text}: {len(orders)} orders linked to {user.username}")

        if options["dry_run"]:
            self.stdout.write("Dry run: nothing was changed.")
            transaction.set_rollback(True)


def find_unlinked_orders(who_ordered_text):
    """
    Returns the orders without a user whose notes hold this "Who Ordered" text.

    Example of such notes:
    - "2 boxes open\\nWho ordered: AG; Project: Ruef"

    "AG" must be the whole text: "Who ordered: AGX" is not found.
    """
    pattern = re.compile(rf"Who ordered: {re.escape(who_ordered_text)}(;|$)", re.MULTILINE)

    orders = []
    for order in Order.objects.filter(who_ordered__isnull=True, notes__contains="Who ordered: "):
        if pattern.search(order.notes):
            orders.append(order)

    return orders
