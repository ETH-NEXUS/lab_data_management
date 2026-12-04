class ReadOnlyAdminMixin:
    """
    Makes an admin page or an admin inline view-only: no add, no edit, no delete.

    Used for material usages. A usage changes the stock quantity and writes a
    history row, and that only happens through the API (see `usage_stock.py`).
    Editing a usage in the admin would skip both, so the admin only shows them.

    Put the mixin first, so it wins over the Django admin class:
    - class MaterialUsageAdmin(ReadOnlyAdminMixin, admin.ModelAdmin): ...
    """

    def has_add_permission(self, request, obj=None):
        return False

    def has_change_permission(self, request, obj=None):
        return False

    def has_delete_permission(self, request, obj=None):
        return False
