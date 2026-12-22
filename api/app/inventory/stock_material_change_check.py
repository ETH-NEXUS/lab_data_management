from django.core.exceptions import ValidationError


def check_material_change_keeps_usages_valid(stock):
    """
    Rejects a new material for a stock entry that already has usage records.

    Every usage record keeps its own unit, and that unit belongs to the material
    the stock entry had when the usage was recorded (one bag of pipettes = 50
    pipettes). Moving the stock entry to another material would leave those usage
    records with units and conversion factors of the old material, and the
    quantities charged to projects would no longer match the stock entry.

    Called from `clean()` of InventoryStock. Django runs `clean()` for every
    admin form, so the error is shown under the material field.

    Examples:
    - new stock entry, not saved yet -> allowed
    - saved stock entry, material unchanged -> allowed
    - saved stock entry without usages, material changed -> allowed
    - saved stock entry with 3 usages, material changed -> ValidationError
    """
    if stock.pk is None:
        return

    # The model class is taken from the object itself: importing InventoryStock
    # here would be a circular import, because its file imports this function.
    saved_material_id = (
        type(stock).objects.filter(pk=stock.pk).values_list("material_id", flat=True).first()
    )
    if saved_material_id is None or saved_material_id == stock.material_id:
        return

    usage_count = stock.usages.count()
    if usage_count == 0:
        return

    raise ValidationError({"material": build_material_change_message(usage_count)})


def build_material_change_message(usage_count):
    """
    Returns the text shown to the user when the material of a stock entry
    cannot be changed. The admin and the API show the same text.

    Example:
    - build_material_change_message(3) ->
      "The material cannot be changed: 3 usage record(s) were already booked ..."
    """
    return (
        f"The material cannot be changed: {usage_count} usage record(s) were already "
        "booked from this stock entry, and they are counted in units of the current "
        "material. Changing the material would make those records wrong. "
        "Keep this stock entry as it is and create a new stock entry for the correct material."
    )
