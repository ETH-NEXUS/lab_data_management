from .static_models import MaterialUnit


class MaterialUnitChoicesInlineMixin:
    """
    Limits unit dropdowns of an inline on the material page to that material's units.

    Without it the dropdown offers the units of every material. A stock entry or an
    order could then be saved with a unit of another material, and with that
    material's conversion factor.

    The dropdown is a plain list instead of an autocomplete: a material only has a
    few units, and Django then also rejects any unit that is not in the list when
    the form is saved.

    On the "add material" page there is no material yet, so the list is empty.
    A unit added under "Material units" appears in the list after the page is saved.

    Put the mixin first and name the unit fields of the inline:
    - class OrderInline(MaterialUnitChoicesInlineMixin, admin.TabularInline):
          material_unit_field_names = ("order_unit",)
    """

    material_unit_field_names: tuple[str, ...] = ()

    def get_formset(self, request, obj=None, **kwargs):
        # Django builds the form fields inside get_formset(), and
        # formfield_for_foreignkey() is not told which material the page shows.
        # Django creates a new inline object for every request, so the material
        # kept here is never seen by another request.
        self.material_of_page = obj
        return super().get_formset(request, obj, **kwargs)

    def formfield_for_foreignkey(self, db_field, request, **kwargs):
        if db_field.name in self.material_unit_field_names:
            kwargs["queryset"] = units_of_material(self.material_of_page)
        return super().formfield_for_foreignkey(db_field, request, **kwargs)


def units_of_material(material):
    """
    Returns the units defined for one material, or no units when there is no material yet.
    """
    if material is None:
        return MaterialUnit.objects.none()

    # select_related: the dropdown text is the unit name, read once for the whole list.
    return MaterialUnit.objects.filter(material=material).select_related("unit")
