"""
Reads the storage location of one row of the Excel inventory.

Nothing in this file touches the database.
"""

from .parsing import clean_value

# Rows without a sector still need a place: a stock entry cannot exist without one.
# The lab moves these entries to the right sector later in the app.
UNSORTED_SECTOR_NAME = "unsorted"

SECTOR_SEPARATOR = ";"


def split_room_text(room_text):
    """
    Splits the Excel room cell into the short room code and its description.

    Example:
    - "C75 (Consumable Storage)" -> {"name": "C75", "description": "Consumable Storage"}
    - "C75" -> {"name": "C75", "description": ""}
    - "" -> None
    """
    room_text = clean_value(room_text)
    if not room_text:
        return None

    has_description = "(" in room_text and room_text.endswith(")")
    if not has_description:
        return {"name": room_text, "description": ""}

    name, description = room_text.split("(", 1)
    name = name.strip()
    description = description[:-1].strip()

    if not name:
        # Something like "(Consumable Storage)": keep the text as the name.
        return {"name": room_text, "description": ""}

    return {"name": name, "description": description}


def split_sector_text(sector_text):
    """
    Splits the Excel sector cell into single sector names.

    The first name is the main sector, the others are additional sectors.
    An empty cell gives the "unsorted" sector.

    Example:
    - "11.2" -> ["11.2"]
    - "1.5;2.6" -> ["1.5", "2.6"]
    - "" -> ["unsorted"]
    """
    sector_text = clean_value(sector_text)
    if not sector_text:
        return [UNSORTED_SECTOR_NAME]

    sector_names = []
    for part in sector_text.split(SECTOR_SEPARATOR):
        part = part.strip()
        if part and part not in sector_names:
            sector_names.append(part)

    if not sector_names:
        return [UNSORTED_SECTOR_NAME]

    return sector_names
