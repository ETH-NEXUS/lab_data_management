from io import StringIO

from django.core.management import call_command
from django.core.management.base import CommandError
from django.test import SimpleTestCase, TestCase

from core.models import Project
from inventory.dynamic_models import InventoryStock, Room, Sector
from inventory.history_models import InventoryChangeRecord
from inventory.origin_notes import find_project_texts, has_who_ordered_text, remove_project_text
from inventory.static_models import MaterialMaster, MaterialUnit, UnitOfMeasure


class OriginNotesTests(SimpleTestCase):
    """
    Covers reading the note line of the import, without the database.
    """

    def test_project_texts_are_found(self):
        self.assertEqual(find_project_texts("open\nProject: Ruef"), ["Ruef"])
        self.assertEqual(find_project_texts("Who ordered: AG; Project: Ruef"), ["Ruef"])
        self.assertEqual(find_project_texts("Project: Ruef\nProject: Aceto"), ["Ruef", "Aceto"])
        self.assertEqual(find_project_texts("Project: Ruef\nProject: Ruef"), ["Ruef"])
        self.assertEqual(find_project_texts("Project: 30 plates for A, 20 plates for B"), ["30 plates for A, 20 plates for B"])

    def test_other_notes_hold_no_project_text(self):
        self.assertEqual(find_project_texts("1 open box"), [])
        self.assertEqual(find_project_texts(None), [])
        # Only the note line of the import counts, not the word inside a sentence.
        self.assertEqual(find_project_texts("ask about Project: Ruef first"), [])

    def test_only_the_project_part_is_removed(self):
        self.assertEqual(remove_project_text("open\nProject: Ruef", "Ruef"), "open")
        self.assertEqual(remove_project_text("Who ordered: AG; Project: Ruef", "Ruef"), "Who ordered: AG")
        self.assertEqual(remove_project_text("open\nProject: Ruef\nsecond shelf", "Ruef"), "open\nsecond shelf")
        self.assertEqual(
            remove_project_text("1 open\nWho ordered: AG; Project: Ruef", "Ruef"),
            "1 open\nWho ordered: AG",
        )

    def test_notes_that_only_held_the_project_become_empty(self):
        self.assertIsNone(remove_project_text("Project: Ruef", "Ruef"))

    def test_another_project_and_longer_names_are_left_alone(self):
        self.assertEqual(remove_project_text("open\nProject: Aceto", "Ruef"), "open\nProject: Aceto")
        self.assertEqual(remove_project_text("Project: Ruef 2", "Ruef"), "Project: Ruef 2")

    def test_who_ordered_text_must_be_the_whole_text(self):
        self.assertTrue(has_who_ordered_text("2 boxes open\nWho ordered: AG; Project: Ruef", "AG"))
        self.assertTrue(has_who_ordered_text("Who ordered: AG", "AG"))
        self.assertFalse(has_who_ordered_text("Who ordered: AGX", "AG"))
        self.assertFalse(has_who_ordered_text(None, "AG"))


class LinkStockProjectsTests(TestCase):
    """
    Stock entries the way the inventory import left them: no project, the Excel text in the notes.
    """

    def setUp(self):
        self.material = MaterialMaster.objects.create(product_name="Filter tips")
        self.unit = MaterialUnit.objects.create(
            material=self.material,
            unit=UnitOfMeasure.objects.create(name="piece"),
            base_units_per_unit="1",
            is_stock_unit=True,
        )
        room = Room.objects.create(name="C75")
        self.sector = Sector.objects.create(room=room, name="3.1")

        self.ruef_project = Project.objects.create(name="Ruef")
        self.aceto_project = Project.objects.create(name="2026_snl_aceto_cloneorder")

    def _create_stock(self, notes, project=None):
        return InventoryStock.objects.create(
            material=self.material,
            sector=self.sector,
            stock_unit=self.unit,
            quantity="1",
            minimum_quantity="0",
            notes=notes,
            project=project,
        )

    def _run(self, *arguments):
        output = StringIO()
        call_command("link_stock_projects", *arguments, stdout=output)
        return output.getvalue()

    def test_project_is_set_and_only_its_text_leaves_the_notes(self):
        only_project = self._create_stock("Project: Ruef")
        with_other_notes = self._create_stock("1 open\nProject: Ruef")
        with_who_ordered = self._create_stock("not aliquotted yet\nWho ordered: SFH; Project: Ruef")

        output = self._run()

        only_project.refresh_from_db()
        with_other_notes.refresh_from_db()
        with_who_ordered.refresh_from_db()
        self.assertEqual(only_project.project, self.ruef_project)
        self.assertIsNone(only_project.notes)
        self.assertEqual(with_other_notes.project, self.ruef_project)
        self.assertEqual(with_other_notes.notes, "1 open")
        self.assertEqual(with_who_ordered.project, self.ruef_project)
        self.assertEqual(with_who_ordered.notes, "not aliquotted yet\nWho ordered: SFH")
        self.assertIn("Filled: 3 stock entries", output)

    def test_name_is_matched_without_regard_to_case_and_outer_spaces(self):
        stock = self._create_stock("open\nProject:  ruef ")

        self._run()

        stock.refresh_from_db()
        self.assertEqual(stock.project, self.ruef_project)
        self.assertEqual(stock.notes, "open")

    def test_text_without_a_project_is_left_in_the_notes_and_listed(self):
        stock = self._create_stock("open\nProject: Hirslanden Project")

        output = self._run()

        stock.refresh_from_db()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "open\nProject: Hirslanden Project")
        self.assertIn("Texts without a project (notes left unchanged): 1", output)
        self.assertIn("'Hirslanden Project': 1 stock entries", output)

    def test_pair_links_a_short_text_to_a_project(self):
        stock = self._create_stock("open\nProject: Aceto")
        other_text = self._create_stock("Project: Aceto 2")

        self._run("Aceto=2026_snl_aceto_cloneorder")

        stock.refresh_from_db()
        other_text.refresh_from_db()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertEqual(stock.notes, "open")
        # The pair stands for the whole text only.
        self.assertIsNone(other_text.project)
        self.assertEqual(other_text.notes, "Project: Aceto 2")

    def test_pair_with_an_unknown_project_stops_the_command(self):
        stock = self._create_stock("Project: Ruef")

        with self.assertRaises(CommandError):
            self._run("Aceto=no such project")

        stock.refresh_from_db()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "Project: Ruef")

    def test_argument_that_is_not_a_pair_stops_the_command(self):
        with self.assertRaises(CommandError):
            self._run("Aceto")

    def test_notes_with_more_than_one_project_are_skipped(self):
        stock = self._create_stock("Project: Ruef\nProject: 2026_snl_aceto_cloneorder")

        output = self._run()

        stock.refresh_from_db()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "Project: Ruef\nProject: 2026_snl_aceto_cloneorder")
        self.assertIn("more than one project in the notes", output)

    def test_stock_entry_that_already_has_a_project_is_skipped(self):
        stock = self._create_stock("Project: Ruef", project=self.aceto_project)

        output = self._run()

        stock.refresh_from_db()
        self.assertEqual(stock.project, self.aceto_project)
        self.assertEqual(stock.notes, "Project: Ruef")
        self.assertIn("already has the project '2026_snl_aceto_cloneorder'", output)

    def test_notes_without_the_import_line_are_not_touched(self):
        stock = self._create_stock("ask about Project: Ruef first")

        output = self._run()

        stock.refresh_from_db()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "ask about Project: Ruef first")
        self.assertIn("Filled: 0 stock entries", output)

    def test_notes_without_the_import_line_are_listed(self):
        # A check-in of an order puts "Order #<id>: " in front of the notes of the order.
        stock = self._create_stock("Order #130: Who ordered: AG; Project: Ruef")
        self._create_stock("1 open box")

        output = self._run()

        stock.refresh_from_db()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "Order #130: Who ordered: AG; Project: Ruef")
        self.assertIn("but not as the line of the import (nothing changed): 1 stock entries", output)
        self.assertIn(
            f"stock entry {stock.id} (Filter tips): notes 'Order #130: Who ordered: AG; Project: Ruef'",
            output,
        )

    def test_dry_run_changes_nothing_and_shows_what_would_change(self):
        stock = self._create_stock("1 open\nProject: Ruef")

        output = self._run("--dry-run")

        stock.refresh_from_db()
        self.assertIsNone(stock.project)
        self.assertEqual(stock.notes, "1 open\nProject: Ruef")
        self.assertEqual(InventoryChangeRecord.objects.count(), 0)
        self.assertIn("Filled: 1 stock entries", output)
        self.assertIn("notes '1 open\\nProject: Ruef' -> '1 open'", output)
        self.assertIn("Dry run: nothing was changed.", output)

    def test_history_row_keeps_the_notes_as_they_were(self):
        stock = self._create_stock("1 open\nProject: Ruef")

        self._run()

        history_row = InventoryChangeRecord.objects.get()
        self.assertEqual(history_row.inventory_stock, stock)
        self.assertEqual(history_row.project, self.ruef_project)
        self.assertIn("Notes before: '1 open\\nProject: Ruef'", history_row.notes)

    def test_second_run_changes_nothing(self):
        stock = self._create_stock("1 open\nProject: Ruef")
        self._run()

        output = self._run()

        stock.refresh_from_db()
        self.assertEqual(stock.notes, "1 open")
        self.assertIn("Filled: 0 stock entries", output)
