"""
Deletes the inventory data (materials, stock entries, orders, storage places, usages, history).

Used before the inventory is imported again from the Excel export.

What is kept on purpose:
- lookup tables (item types, units of measure, manufacturers, brands, vendors,
  device types, material attributes), the import reuses them;
- dashboard tiles (they are created by a migration) and user preferences;
- everything outside the inventory app (users, projects, experiments, ...).
"""

from django.db import transaction

from inventory.dynamic_models import InventoryStock, MaterialUsage, Order, Room, Sector
from inventory.history_models import InventoryChangeRecord
from inventory.static_models import MaterialMaster, MaterialUnit

# The order matters, because some links are protected:
# - a usage blocks the deletion of its stock entry and of its unit,
# - a stock entry and an order block the deletion of their unit.
# So every model is listed before the models it points to.
INVENTORY_DATA_MODELS = [
    ("History records", InventoryChangeRecord),
    ("Material usages", MaterialUsage),
    ("Stock entries", InventoryStock),
    ("Orders", Order),
    ("Sectors", Sector),
    ("Rooms", Room),
    ("Material units", MaterialUnit),
    ("Materials", MaterialMaster),
]


def count_inventory_data():
    """
    Counts the rows that delete_inventory_data() would delete.

    Example result:
    - {"History records": 4, "Material usages": 1, "Stock entries": 294, ...}
    """
    counts = {}
    for label, model in INVENTORY_DATA_MODELS:
        counts[label] = model.objects.count()
    return counts


@transaction.atomic
def delete_inventory_data():
    """
    Deletes all inventory data in one transaction and returns what was there before.

    If anything fails, nothing is deleted.

    Example result:
    - {"History records": 4, "Material usages": 1, "Stock entries": 294, ...}
    """
    deleted_counts = {}
    for label, model in INVENTORY_DATA_MODELS:
        deleted_counts[label] = model.objects.count()
        model.objects.all().delete()
    return deleted_counts
