"""
Writes the project of one imported row to its stock entry.
"""


def save_stock_project(stock, project):
    """
    Stores the project of one row in the stock entry and says whether it was stored.

    A stock entry has one project. Two rows of the file can be added up into
    one stock entry (same material, place, lot and expiry) and name different
    projects, and a project set in the app must not be replaced by the file.
    So an entry that already has another project keeps it, and the caller
    keeps the project of this row as text in the stock notes instead.

    Examples:
    - entry without a project, row with "Aceto" -> entry gets "Aceto", returns True
    - entry with "Aceto", row with "Aceto" -> nothing changes, returns True
    - entry with "Aceto", row with "Ruef" -> entry keeps "Aceto", returns False
    """
    if stock.project_id == project.id:
        return True

    if stock.project_id is not None:
        return False

    stock.project = project
    stock.save(update_fields=["project", "updated_at"])
    return True
