from django.db import transaction

from inventory.static_models import MaterialMaster, MaterialUnit


def create_material_with_initial_unit(material_fields, attributes, initial_unit):
    """
    Creates a material together with its first unit.

    A stock entry or an order needs a unit of its own material. A material
    without any unit could therefore not be used, so both are saved in one
    transaction: when the unit cannot be created, the material is not kept either.

    The first unit is the only unit the material has, so it is the base unit,
    the stock unit and the order unit at the same time, with factor 1.
    Packaging units (a box of 96, a carton) can be added later in the admin.

    - material_fields: model fields of the material,
      e.g. {"product_name": "Filter tips 200ul", "item_type": <ItemType 3>, "vendor": <Vendor 2>}
    - attributes: list of MaterialAttribute objects, may be empty
    - initial_unit: the UnitOfMeasure for the first unit, e.g. <UnitOfMeasure "Box">

    Returns the new MaterialMaster.
    """
    with transaction.atomic():
        material = MaterialMaster.objects.create(**material_fields)
        material.attributes.set(attributes)

        MaterialUnit.objects.create(
            material=material,
            unit=initial_unit,
            is_base_unit=True,
            is_stock_unit=True,
            is_order_unit=True,
            base_units_per_unit=1,
        )

    return material
