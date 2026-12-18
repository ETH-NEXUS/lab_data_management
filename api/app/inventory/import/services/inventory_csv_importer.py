import csv
from decimal import Decimal
from pathlib import Path

from helpers.logger import logger
from inventory.static_models import (
    Brand,
    DeviceType,
    ItemType,
    Manufacturer,
    MaterialAttribute,
    Vendor,
)
from ..utils.dates import parse_flexible_date
from ..utils.lookups import find_project_by_name, get_or_create_named
from ..utils.materials import get_or_create_material_master
from ..utils.order_notes import describe_order_origin
from ..utils.parsing import (
    clean_value,
    merge_notes,
    split_attributes,
    to_decimal,
)
from ..utils.report import (
    add_row_to_check,
    add_row_to_report,
    count_unknown_value,
    create_import_report,
)
from ..utils.row_checks import EXCEL_ROW_KEY
from ..utils.units import build_material_unit_plans, get_material_key
from .locations import save_location
from .material_units import save_material_units
from .orders import save_order_for_stock
from .stock_entries import save_stock_entry
from .stock_projects import save_stock_project


def _detect_csv_encoding(csv_path):
    """
    Detect the CSV encoding from a small byte sample.
    """
    raw_sample = csv_path.read_bytes()[:65536]

    for encoding in ("utf-8-sig", "utf-8", "cp1252", "latin-1"):
        try:
            raw_sample.decode(encoding)
            return encoding
        except UnicodeDecodeError:
            continue

    return "utf-8"


def _detect_csv_delimiter(sample_text):
    """
    Detect delimiter from text sample; fall back to a simple heuristic.
    """
    try:
        dialect = csv.Sniffer().sniff(sample_text, delimiters=",;\t|")
        return dialect.delimiter
    except csv.Error:
        if sample_text.count(";") > sample_text.count(","):
            return ";"
        return ","


def _normalize_row_keys(row):
    """
    Normalize row keys by stripping whitespace from column names.
    """
    normalized = {}

    for key, value in row.items():
        if isinstance(key, str):
            key = key.strip()
        normalized[key] = value

    return normalized


def should_skip_inventory_row(row):
    """
    Decide whether a CSV row should be skipped.
    """
    product_name = clean_value(row.get("Product Name"))

    if not product_name:
        return True

    lower_name = product_name.lower()

    helper_phrases = [
        "copy name from vendor",
        "product information",
        "stock information",
        "order information",
    ]

    return any(phrase in lower_name for phrase in helper_phrases)


def import_inventory_row(row, unit_plan, import_state, report):
    """
    Import one CSV row into the database.

    `unit_plan` says which units the material of this row gets
    (see `build_material_unit_plans`).
    `import_state` remembers what this import run has already written
    (see `save_stock_entry` and `save_order_for_stock`), e.g.
    {"stock_ids": {1, 2}, "order_ids": {1}, ...}.
    `report` collects what the command prints at the end (see `utils/report.py`).

    Helper rows (see `should_skip_inventory_row`) must already be left out.
    """
    product_name = clean_value(row.get("Product Name"))
    brand_name = clean_value(row.get("Brand"))
    manufacturer_name = clean_value(row.get("Manufacturer"))
    vendor_name = clean_value(row.get("Vendor"))
    manufacturer_cat_no = clean_value(row.get("Cat# Manufacturer"))
    vendor_cat_no = clean_value(row.get("Cat# Vendor"))
    lot_number = clean_value(row.get("Lot#"))
    expiry_date_raw = clean_value(row.get("Expiry Date"))
    room_text = row.get("Room")
    sector_text = row.get("Sector")
    capacity_unit = clean_value(row.get("Unit"))
    capacity_value = to_decimal(row.get("Capacity"))
    item_property_text = clean_value(row.get("Item Property"))
    device_name = clean_value(row.get("Pipetting Device"))
    item_type_name = clean_value(row.get("Item Type"))
    boxes_in_stock = to_decimal(row.get("Boxes in Stock"), default=Decimal("0"))
    # "Total Pieces" and "Minimum Amount" both count single pieces (base units).
    total_pieces = to_decimal(row.get("Total Pieces"), default=Decimal("0"))
    minimum_amount = to_decimal(row.get("Minimum Amount"), default=Decimal("0"))
    order_status_raw = clean_value(row.get("Order Status"))
    who_ordered = clean_value(row.get("Who Ordered"))
    assigned_project_name = clean_value(row.get("Assigned Project"))
    order_date_raw = clean_value(row.get("Order Date"))
    notes = clean_value(row.get("Notes"))

    expiry_date = parse_flexible_date(expiry_date_raw)

    brand = get_or_create_named(Brand, brand_name)
    manufacturer = get_or_create_named(Manufacturer, manufacturer_name)
    vendor = get_or_create_named(Vendor, vendor_name)
    device_type = get_or_create_named(DeviceType, device_name)
    item_type = get_or_create_named(ItemType, item_type_name)

    material = get_or_create_material_master(
        product_name=product_name,
        brand=brand,
        manufacturer=manufacturer,
        vendor=vendor,
        manufacturer_catalog_number=manufacturer_cat_no,
        vendor_catalog_number=vendor_cat_no,
        item_type=item_type,
        device_type=device_type,
        capacity_value=capacity_value,
        capacity_unit=capacity_unit,
    )

    for attribute_name in split_attributes(item_property_text):
        attribute = get_or_create_named(MaterialAttribute, attribute_name)
        if attribute:
            material.attributes.add(attribute)

    import_state["material_ids"].add(material.id)

    material_units = save_material_units(material, unit_plan)
    base_unit = material_units["base_unit"]
    # Orders are placed in packages where the file is clear about the package size.
    order_unit = material_units["packaging_unit"] or base_unit

    location = save_location(room_text, sector_text)
    if location is None:
        # The report already lists this row (see `find_row_problems`).
        return

    import_state["room_ids"].add(location["sector"].room_id)
    for sector in [location["sector"]] + location["additional_sectors"]:
        import_state["sector_ids"].add(sector.id)

    # The project says who the material is kept for, so it belongs to the stock
    # entry (also when the order of this row gets the same project). A project
    # that exists in the app is stored in the field of the stock entry; only a
    # name without a project is kept as text in the stock notes.
    stock_project = find_project_by_name(assigned_project_name)
    project_text_for_notes = None if stock_project else assigned_project_name

    has_order = order_status_raw is not None
    if has_order:
        stock_notes = merge_notes(notes, describe_order_origin(None, project_text_for_notes))
    else:
        # Without an order status the row is not an order (often a reservation
        # for a project): "Who Ordered" is kept in the stock notes instead.
        stock_notes = merge_notes(notes, describe_order_origin(who_ordered, project_text_for_notes))

    stock = save_stock_entry(
        material=material,
        location=location,
        stock_unit=base_unit,
        quantity=total_pieces,
        minimum_quantity=minimum_amount,
        lot_number=lot_number,
        expiry_date=expiry_date,
        notes=stock_notes,
        stock_ids_of_this_import=import_state["stock_ids"],
    )

    excel_row = row.get(EXCEL_ROW_KEY)
    first_excel_row = import_state["first_excel_row_of_stock"].get(stock.id)
    if first_excel_row is None:
        import_state["first_excel_row_of_stock"][stock.id] = excel_row
    else:
        add_row_to_check(
            report,
            excel_row,
            f"same material, place, lot and expiry as row {first_excel_row}: added to that stock entry",
        )

    if stock_project is not None:
        project_was_stored = save_stock_project(stock, stock_project)
        if not project_was_stored:
            stock.notes = merge_notes(stock.notes, describe_order_origin(None, assigned_project_name))
            stock.save(update_fields=["notes", "updated_at"])
            add_row_to_check(
                report,
                excel_row,
                (
                    f"project '{assigned_project_name}' was kept in the stock notes: "
                    f"the stock entry already has the project '{stock.project.name}'"
                ),
            )

    if assigned_project_name and stock_project is None:
        count_unknown_value(report["unknown_projects"], assigned_project_name)

    if has_order:
        order = save_order_for_stock(
            stock=stock,
            order_unit=order_unit,
            amount=boxes_in_stock if boxes_in_stock > 0 else Decimal("1"),
            order_status_text=order_status_raw,
            order_date_text=order_date_raw,
            who_ordered_text=who_ordered,
            project_text=assigned_project_name,
            notes=notes,
            order_ids_of_this_import=import_state["order_ids"],
        )

        if who_ordered and order.who_ordered is None:
            count_unknown_value(report["unknown_users"], who_ordered)


def import_inventory_csv(csv_path):
    """
    Import a whole CSV file.

    Returns the import report, see `create_import_report` for an example.
    """
    csv_path = Path(csv_path)

    imported_rows = 0
    skipped_rows = 0

    encoding = _detect_csv_encoding(csv_path)

    with csv_path.open("r", encoding=encoding, newline="") as csv_file:
        sample = csv_file.read(8192)
        csv_file.seek(0)

        delimiter = _detect_csv_delimiter(sample)
        reader = csv.DictReader(csv_file, delimiter=delimiter)

        fieldnames = [name.strip() for name in (reader.fieldnames or []) if name]

        logger.info(
            f"Detected CSV format for {csv_path}: encoding={encoding}, delimiter='{delimiter}'."
        )

        if "Product Name" not in fieldnames:
            raise ValueError(
                "CSV header is missing required column 'Product Name'. "
                "Make sure you pass the inventory CSV file (not the JSON seed file)."
            )

        # All rows are read first: the units of a material depend on every row
        # of that material, not only on the row being imported.
        data_rows = []
        # The header is Excel row 1, so the first row the reader returns is row 2.
        for excel_row, row in enumerate(reader, start=2):
            row = _normalize_row_keys(row)
            row[EXCEL_ROW_KEY] = excel_row

            if should_skip_inventory_row(row):
                skipped_rows += 1
            else:
                data_rows.append(row)

    unit_plans = build_material_unit_plans(data_rows)

    import_state = {
        "material_ids": set(),
        "room_ids": set(),
        "sector_ids": set(),
        "stock_ids": set(),
        "order_ids": set(),
        # Which Excel row first wrote a stock entry, e.g. {17: 254}
        "first_excel_row_of_stock": {},
    }
    report = create_import_report()

    for row in data_rows:
        add_row_to_report(report, row)
        import_inventory_row(row, unit_plans[get_material_key(row)], import_state, report)
        imported_rows += 1

    report["imported_rows"] = imported_rows
    report["skipped_rows"] = skipped_rows
    report["written"] = {
        "materials": len(import_state["material_ids"]),
        "stock_entries": len(import_state["stock_ids"]),
        "orders": len(import_state["order_ids"]),
        "rooms": len(import_state["room_ids"]),
        "sectors": len(import_state["sector_ids"]),
    }

    return report
