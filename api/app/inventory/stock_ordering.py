from django.db import models
from django.db.models.expressions import OrderBy


def order_with_empty_values_last(field_name: str, is_descending: bool) -> OrderBy:
    """
    Builds one ordering term that keeps rows without a value at the end.

    PostgreSQL puts empty (NULL) values first when sorting descending. For the
    archive date that would list every stock archived before the date was
    recorded above the most recently archived ones.

    Input examples:
    - `field_name="archived_at"`, `is_descending=True`
    - `field_name="archived_at"`, `is_descending=False`

    Returned examples (as SQL):
    - `"archived_at" DESC NULLS LAST`
    - `"archived_at" ASC NULLS LAST`
    """
    field = models.F(field_name)

    if is_descending:
        return field.desc(nulls_last=True)

    return field.asc(nulls_last=True)
