def describe_project_change(previous_project, new_project):
    """
    Returns one sentence for the history note of a stock entry whose project changed.

    Examples:
    - (None, <Project: Aceto>) -> "Project set to Aceto."
    - (<Project: Aceto>, <Project: Ruef>) -> "Project changed from Aceto to Ruef."
    - (<Project: Aceto>, None) -> "Project Aceto removed."
    """
    if previous_project is None:
        return f"Project set to {new_project.name}."

    if new_project is None:
        return f"Project {previous_project.name} removed."

    return f"Project changed from {previous_project.name} to {new_project.name}."
