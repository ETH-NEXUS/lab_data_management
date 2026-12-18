"""
Reads the note line the inventory import writes for the Excel texts
"Who Ordered" and "Assigned Project" (see import/utils/order_notes.py):

- "Who ordered: AG; Project: Ruef"
- "Who ordered: AG"
- "Project: Ruef"

The line stands on its own or after other notes, e.g. "2 boxes open\\nProject: Ruef".

Nothing in this file touches the database.
"""

import re

# One note line that ends with the project text. The project text runs to the
# end of the line, because project names can hold commas and spaces.
PROJECT_LINE_PATTERN = re.compile(
    r"^(?P<who_ordered>Who ordered: [^;\n]*; )?Project: (?P<project_text>[^\n]+)$",
    re.MULTILINE,
)


def has_who_ordered_text(notes, who_ordered_text):
    """
    Says whether the notes hold exactly this "Who Ordered" text.

    Examples:
    - ("2 boxes open\\nWho ordered: AG; Project: Ruef", "AG") -> True
    - ("Who ordered: AGX", "AG") -> False ("AG" must be the whole text)
    - (None, "AG") -> False
    """
    if not notes:
        return False

    pattern = re.compile(rf"Who ordered: {re.escape(who_ordered_text)}(;|$)", re.MULTILINE)
    return pattern.search(notes) is not None


def find_project_texts(notes):
    """
    Returns the different project texts of the notes, in the order they appear.

    Examples:
    - "open\\nProject: Ruef" -> ["Ruef"]
    - "Who ordered: AG; Project: Ruef" -> ["Ruef"]
    - "Project: Ruef\\nProject: Aceto" -> ["Ruef", "Aceto"]
    - "Project: Ruef\\nProject: Ruef" -> ["Ruef"]
    - "1 open box" -> []
    - None -> []
    """
    if not notes:
        return []

    project_texts = []
    for match in PROJECT_LINE_PATTERN.finditer(notes):
        project_text = match.group("project_text").strip()
        if project_text not in project_texts:
            project_texts.append(project_text)

    return project_texts


def remove_project_text(notes, project_text):
    """
    Returns the notes without the part "Project: <project_text>". Everything
    else stays exactly as it was. Returns None when nothing is left.

    Examples:
    - ("open\\nProject: Ruef", "Ruef") -> "open"
    - ("Who ordered: AG; Project: Ruef", "Ruef") -> "Who ordered: AG"
    - ("Project: Ruef", "Ruef") -> None
    - ("open\\nProject: Ruef\\nsecond shelf", "Ruef") -> "open\\nsecond shelf"
    - ("open\\nProject: Aceto", "Ruef") -> "open\\nProject: Aceto" (another project is left alone)
    """
    kept_lines = []

    for line in notes.split("\n"):
        match = PROJECT_LINE_PATTERN.match(line)

        if match is None or match.group("project_text").strip() != project_text:
            kept_lines.append(line)
            continue

        who_ordered_part = match.group("who_ordered")
        if who_ordered_part:
            # "Who ordered: AG; " -> "Who ordered: AG"
            kept_lines.append(who_ordered_part[: -len("; ")])
        # A line that only held the project is dropped completely.

    remaining_notes = "\n".join(kept_lines)
    if remaining_notes.strip() == "":
        return None

    return remaining_notes
