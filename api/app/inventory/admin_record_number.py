from django.contrib import admin
from django.urls import reverse
from django.utils.html import format_html


class RecordNumberAdminMixin:
    """
    Shows the number (database id) of a record in the admin.

    The LDM shows this number to the user, e.g. "Order #130". With the number
    in the admin, the same record can be found there, also when several
    entries look alike.

    Works for an admin page and for an admin inline. Put the mixin first and
    add "record_number" where the number should be shown:
    - class OrderAdmin(RecordNumberAdminMixin, admin.ModelAdmin):
          list_display = ("record_number", ...)
          readonly_fields = ("record_number", ...)

    To find a record by its number, add "=id" to `search_fields`. The "="
    means an exact match: searching "13" finds record 13, not 130 or 213.
    """

    @admin.display(description="ID", ordering="id")
    def record_number(self, obj):
        # A record that is not saved yet (the "add" page, an empty inline row)
        # has no number.
        if obj is None or obj.pk is None:
            return "-"
        return obj.pk


class SourceOrderNumberAdminMixin:
    """
    Shows the order a stock entry was created from, as a link: "#152".

    The link is view-only on purpose. It is set at check-in and by the import;
    changing it by hand in the admin would no longer match the history.
    """

    # "source_order_id" sorts by the order number. Plain "source_order" would
    # sort by the default ordering of orders, which is the order date.
    @admin.display(description="Order", ordering="source_order_id")
    def source_order_number(self, obj):
        if obj is None or obj.source_order_id is None:
            return "-"
        order_url = reverse("admin:inventory_order_change", args=[obj.source_order_id])
        return format_html('<a href="{}">#{}</a>', order_url, obj.source_order_id)
