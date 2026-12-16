"""
Writes the room and the sectors of one imported row to the database.

The parsing of the Excel cells is in `utils/locations.py`.
"""

from inventory.dynamic_models import Room, Sector

from ..utils.locations import split_room_text, split_sector_text


def save_location(room_text, sector_text):
    """
    Creates or reuses the room and the sectors of one row.

    Returns None when the row has no room, otherwise for example:
    - {"sector": <Sector C41 / 1.5>, "additional_sectors": [<Sector C41 / 2.6>]}
    """
    room_values = split_room_text(room_text)
    if room_values is None:
        return None

    room, _ = Room.objects.get_or_create(name=room_values["name"])

    # A description somebody already wrote in the app is not replaced.
    if room_values["description"] and not room.description:
        room.description = room_values["description"]
        room.save(update_fields=["description"])

    sectors = []
    for sector_name in split_sector_text(sector_text):
        sector, _ = Sector.objects.get_or_create(room=room, name=sector_name)
        sectors.append(sector)

    return {"sector": sectors[0], "additional_sectors": sectors[1:]}
