from django.core.management.base import BaseCommand, CommandError
from django.db import transaction

from core.models import Project
from inventory.dynamic_models import InventoryStock
from inventory.history_models import InventoryChangeRecord
from inventory.history_utils import record_inventory_action
from inventory.origin_notes import find_project_texts, remove_project_text


class Command(BaseCommand):
    help = (
        "Move the project of stock entries from the notes into the project field. "
        "The inventory import kept the Excel text of 'Assigned Project' in the stock notes "
        "('Project: Ruef'). For every such text that names a project of the app, this command "
        "sets the project of the stock entry and removes only that text from the notes. "
        "Notes that hold 'Project: ' in another form are listed and left unchanged. "
        "A text is matched to the project with the same name (upper/lower case is ignored); "
        "other texts can be given as pairs TEXT=PROJECT NAME. "
        "Example: link_stock_projects --dry-run \"Aceto=2026_snl_aceto_cloneorder\""
    )

    def add_arguments(self, parser):
        parser.add_argument(
            "pairs",
            nargs="*",
            help="Optional pairs TEXT=PROJECT NAME, e.g. \"Aceto=2026_snl_aceto_cloneorder\"",
        )
        parser.add_argument(
            "--dry-run",
            action="store_true",
            help="Only show what would be changed.",
        )

    @transaction.atomic
    def handle(self, *args, **options):
        project_by_text = read_pairs(options["pairs"])

        filled_lines = []
        unknown_text_counts = {}
        skipped_lines = []
        not_recognized_lines = []

        stocks = InventoryStock.objects.filter(notes__contains="Project: ").select_related("material", "project")
        for stock in stocks.order_by("id"):
            stock_label = f"stock entry {stock.id} ({stock.material.product_name})"

            project_texts = find_project_texts(stock.notes)
            if not project_texts:
                # "Project: " is there, but not as the note line of the import, e.g.
                # "Order #130: Who ordered: AG; Project: Ruef" from a check-in of an order.
                # Such notes are only listed, so they can be corrected by hand.
                not_recognized_lines.append(f"{stock_label}: notes {stock.notes!r}")
                continue

            if stock.project is not None:
                skipped_lines.append(f"{stock_label}: already has the project '{stock.project.name}'")
                continue

            if len(project_texts) > 1:
                skipped_lines.append(f"{stock_label}: more than one project in the notes {project_texts}")
                continue

            project_text = project_texts[0]
            project = find_project_for_text(project_text, project_by_text)
            if project is None:
                unknown_text_counts[project_text] = unknown_text_counts.get(project_text, 0) + 1
                continue

            notes_before = stock.notes
            stock.project = project
            stock.notes = remove_project_text(notes_before, project_text)
            stock.save(update_fields=["project", "notes", "updated_at"])

            # The history row keeps the notes as they were, so the change can be traced and undone by hand.
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_UPDATED,
                inventory_stock=stock,
                project=project,
                notes=(
                    f"Project {project.name} moved from the notes to the project field "
                    f"(link_stock_projects). Notes before: {notes_before!r}"
                ),
            )

            filled_lines.append(
                f"{stock_label}: project '{project.name}', notes {notes_before!r} -> {stock.notes!r}"
            )

        self.stdout.write(f"Filled: {len(filled_lines)} stock entries")
        for line in filled_lines:
            self.stdout.write(f"  {line}")

        self.stdout.write(f"Texts without a project (notes left unchanged): {len(unknown_text_counts)}")
        for project_text, count in sorted(unknown_text_counts.items()):
            self.stdout.write(f"  {project_text!r}: {count} stock entries")

        self.stdout.write(f"Skipped (nothing changed): {len(skipped_lines)} stock entries")
        for line in skipped_lines:
            self.stdout.write(f"  {line}")

        self.stdout.write(
            f"'Project: ' in the notes, but not as the line of the import (nothing changed): "
            f"{len(not_recognized_lines)} stock entries"
        )
        for line in not_recognized_lines:
            self.stdout.write(f"  {line}")

        if options["dry_run"]:
            self.stdout.write("Dry run: nothing was changed.")
            transaction.set_rollback(True)


def read_pairs(pairs):
    """
    Turns the pairs of the command line into projects.

    Example:
    - ["Aceto=2026_snl_aceto_cloneorder"] -> {"Aceto": <Project: 2026_snl_aceto_cloneorder>}

    A pair that names no project, or a name that several projects have, stops
    the command before anything is changed.
    """
    project_by_text = {}

    for pair in pairs:
        if "=" not in pair:
            raise CommandError(f"'{pair}' is not a pair TEXT=PROJECT NAME.")

        project_text, project_name = pair.split("=", 1)
        projects = list(Project.objects.filter(name=project_name.strip()))
        if len(projects) != 1:
            raise CommandError(
                f"'{pair}': {len(projects)} projects with the name '{project_name.strip()}'. Nothing was changed."
            )

        project_by_text[project_text.strip()] = projects[0]

    return project_by_text


def find_project_for_text(project_text, project_by_text):
    """
    Returns the project a note text stands for, or None.

    A pair of the command line comes first. Without one, the text must be the
    name of exactly one project; upper/lower case and spaces around it are ignored.

    Examples:
    - ("Aceto", {"Aceto": <Project: 2026_snl_aceto_cloneorder>}) -> <Project: 2026_snl_aceto_cloneorder>
    - ("ruef", {}) -> <Project: Ruef>
    - ("Hirslanden Project", {}) -> None
    """
    if project_text in project_by_text:
        return project_by_text[project_text]

    # Compared in Python, so a project name stored with spaces around it is found too.
    wanted_name = project_text.strip().casefold()
    projects = [project for project in Project.objects.all() if project.name.strip().casefold() == wanted_name]
    if len(projects) == 1:
        return projects[0]

    return None
