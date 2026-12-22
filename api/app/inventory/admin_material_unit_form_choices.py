from django import forms

from .admin_material_unit_choices import units_of_material


class MaterialUnitChoicesFormMixin:
    """
    Limits unit dropdowns on the own admin page of a stock entry or an order
    to the units of that record's material.

    Without it the field searches the units of every material, and each one is
    shown only by its unit name. The user then sees many identical "[bag]"
    entries and only one of them is valid for the material.

    The pencil / plus / cross icons next to the field are removed as well. They
    open the material unit itself, which is shared by all stock entries and
    orders of that material, so editing it there changes all of them.

    Put the mixin first and name the unit fields of the page:
    - class OrderAdmin(MaterialUnitChoicesFormMixin, admin.ModelAdmin):
          material_unit_field_names = ("order_unit",)
    """

    material_unit_field_names: tuple[str, ...] = ()

    def get_form(self, request, obj=None, **kwargs):
        # Django builds a new form class on every call, so changing its fields
        # here never affects another request.
        form_class = super().get_form(request, obj, **kwargs)
        material_id = material_id_of_form(request, obj)

        for field_name in self.material_unit_field_names:
            # The field is missing when the user may only view the page.
            unit_field = form_class.base_fields.get(field_name)
            if unit_field is None:
                continue

            if material_id is None:
                # A new record without a material yet: the search field stays,
                # only the icons are removed.
                unit_field.widget.can_add_related = False
                unit_field.widget.can_change_related = False
                unit_field.widget.can_delete_related = False
                continue

            # A plain list instead of the search field: a material only has a
            # few units, and Django rejects any unit that is not in the list.
            # The widget is set first, because setting the queryset fills the
            # choices of whatever widget the field has at that moment.
            unit_field.widget = forms.Select()
            unit_field.queryset = units_of_material(material_id)

        return form_class


def material_id_of_form(request, obj):
    """
    Returns the id of the material the form is about, or None when it is not known yet.

    The material sent with the form wins over the saved one. Otherwise a stock
    entry could never be moved to another material: the list would keep offering
    the units of the old material.

    Examples:
    - saved stock entry of material 7, page just opened -> 7
    - the same page sent with material 12 selected -> 12
    - empty "add" page -> None
    """
    submitted_material_id = request.POST.get("material", "")
    if submitted_material_id.isdigit():
        return int(submitted_material_id)

    if obj is not None:
        return obj.material_id

    return None
