def build_room_label(room):
    """
    Builds the readable room label shown in the UI.

    The short room code always comes first, so labels still sort and scan by code.

    Returned data examples:
    - `'C75 (Consumable Storage)'` when the room has a description
    - `'C75'` when the description is empty
    """
    description = room.description.strip()

    if description == "":
        return room.name

    return f"{room.name} ({description})"
