from django.core.management.base import BaseCommand

from inventory.static_models import (
    Brand,
    DeviceType,
    ItemType,
    Manufacturer,
    MaterialAttribute,
    UnitOfMeasure,
    Vendor,
)

# The lookup tables whose rows are told apart by a unique "name".
LOOKUP_MODELS = (
    UnitOfMeasure,
    Manufacturer,
    Vendor,
    Brand,
    DeviceType,
    ItemType,
    MaterialAttribute,
)


class Command(BaseCommand):
    help = (
        "List names in the inventory lookup tables that differ only in upper/lower "
        "case, e.g. 'Bag' and 'bag'. The database treats them as different names. "
        "The command only reads: it changes nothing."
    )

    def handle(self, *args, **options):
        number_of_groups = 0

        for model_class in LOOKUP_MODELS:
            for names in find_case_duplicate_names(model_class):
                number_of_groups += 1
                quoted_names = ", ".join(f'"{name}"' for name in names)
                self.stdout.write(f"{model_class.__name__}: {quoted_names}")

        self.stdout.write(
            f"Found {number_of_groups} groups of names that differ only in case. Nothing was changed."
        )


def find_case_duplicate_names(model_class):
    """
    Returns the groups of names of one lookup table that differ only in case.

    Returned example:
    - [["Bag", "bag"], ["Tip Box", "tip box"]]
    """
    names_by_lowercase_name = {}
    # Sorted here, not by the database: the database's sort order depends on its language settings.
    for name in sorted(model_class.objects.values_list("name", flat=True)):
        names_by_lowercase_name.setdefault(name.lower(), []).append(name)

    groups = []
    for names in names_by_lowercase_name.values():
        if len(names) > 1:
            groups.append(names)

    return groups
