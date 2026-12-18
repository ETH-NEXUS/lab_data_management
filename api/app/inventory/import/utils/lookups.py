from core.models import Project
from inventory.dynamic_models import Order


def find_named(model_class, name):
    """
    Finds a row of a lookup table by its name, ignoring upper/lower case.

    A file that says "Bag" must use the existing unit "bag" instead of creating a
    second one: the names would only differ in case, and for units of measure the
    database refuses that.

    The exact spelling wins. This matters for tables that still hold two
    spellings, e.g. "Greiner Bio-One" and "Greiner bio-one": each keeps being
    found under its own spelling.

    Returns None when there is no such name.
    """
    exact_match = model_class.objects.filter(name=name).first()
    if exact_match is not None:
        return exact_match

    return model_class.objects.filter(name__iexact=name).order_by("id").first()


def get_or_create_named(model_class, name):
    """
    Generic helper for lookup tables with a 'name' field.

    Returns the existing row with this name (upper/lower case is ignored),
    or creates a new one.
    """
    if not name:
        return None

    existing = find_named(model_class, name)
    if existing is not None:
        return existing

    return model_class.objects.create(name=name)


def normalize_order_status(value):
    """
    Normalize free-text excel order status to model choices.
    """
    value = (value or "").strip().lower()

    if "tentative" in value:
        return Order.STATUS_TENTATIVE

    if "arrived" in value:
        return Order.STATUS_PRODUCT_ARRIVED

    return Order.STATUS_ORDERED


def find_project_by_name(project_name):
    """
    Try to match a project by exact name.
    """
    if not project_name:
        return None

    return Project.objects.filter(name=project_name).first()