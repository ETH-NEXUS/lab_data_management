"""
Moving a plate into another experiment together with its saved plate information.

A row of plate information (`PlateInfo`) stores its experiment itself. Without this,
the rows of a moved plate would stay with the old experiment: its form would still
show them, and the new experiment would not know the saved values.
"""

from django.db import transaction

from core.models import Experiment, Plate, PlateInfo


def move_plate_to_experiment(plate: Plate, experiment: Experiment) -> None:
    """
    Moves the plate and its plate information to the experiment, all or nothing.

    Example: the plate "RKS_031226_1" of experiment 4 has the rows "Lum" and "Fluo".
    Moved to experiment 9, the plate and both rows belong to experiment 9.
    """
    # Nothing to move, and the clean-up below would delete the rows themselves
    if plate.experiment_id == experiment.id:
        return

    with transaction.atomic():
        rows_to_move = PlateInfo.objects.filter(
            plate=plate, experiment_id=plate.experiment_id
        )
        labels = list(rows_to_move.values_list("label", flat=True))

        # Rows of this plate that an earlier move left behind in the target
        # experiment. They describe where the plate was before, and with them a
        # label would have two rows, which saving the form cannot handle.
        PlateInfo.objects.filter(
            plate=plate, experiment=experiment, label__in=labels
        ).delete()

        rows_to_move.update(experiment=experiment)
        plate.experiment = experiment
        plate.save()
