"""
Builds the note that keeps the "Who Ordered" and "Assigned Project" texts of
the Excel inventory when they cannot be stored as a user or a project.

Nothing in this file touches the database.
"""


def describe_order_origin(who_ordered_text, project_text):
    """
    Returns the Excel texts as one note line, or None when both are empty.

    Example:
    - ("AG", "Ruef") -> "Who ordered: AG; Project: Ruef"
    - ("AG", None) -> "Who ordered: AG"
    - (None, "Ruef") -> "Project: Ruef"
    - (None, None) -> None
    """
    parts = []

    if who_ordered_text:
        parts.append(f"Who ordered: {who_ordered_text}")

    if project_text:
        parts.append(f"Project: {project_text}")

    if not parts:
        return None

    return "; ".join(parts)
