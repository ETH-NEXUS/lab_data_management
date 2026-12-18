from datetime import timedelta

from django.contrib.auth import get_user_model
from django.db import models
from django.db import transaction
from django.db.models import Prefetch
from django.utils import timezone
from rest_framework import viewsets
from rest_framework.decorators import action
from rest_framework.permissions import IsAuthenticated
from rest_framework.response import Response

from ..dynamic_models import (
    InventoryDashboardTile,
    InventoryDashboardTilePreference,
    InventoryStockTablePreference,
)
from ..history_models import InventoryChangeRecord
from ..history_utils import record_inventory_action
from ..pagination import InventoryStockPagination
from ..serializers.dynamic_models_serializers import (
    InventoryStockDetailSerializer,
    InventoryDashboardTilePreferenceSerializer,
    InventoryDashboardTilePreferenceUpdateSerializer,
    InventoryStockListSerializer,
    InventoryStockTablePreferenceSerializer,
)
from ..serializers.stock_adjustment_serializers import InventoryStockQuantityAdjustmentSerializer
from ..stock_adjustment import adjust_stock_quantity, get_signed_quantity
from ..stock_ordering import order_with_empty_values_last
from ..stock_project_history import describe_project_change
from ..stock_queryset import apply_inventory_stock_list_filters, build_inventory_stock_base_queryset
from .shared import get_current_date_safe

User = get_user_model()


class InventoryStockViewSet(viewsets.ModelViewSet):
    """
    Main stock endpoint for the UI.

    This is likely the most important endpoint for the first inventory UI.
    """
    pagination_class = InventoryStockPagination
    queryset = build_inventory_stock_base_queryset().order_by("-created_at")

    def get_serializer_class(self):
        if self.action == "list":
            return InventoryStockListSerializer
        return InventoryStockDetailSerializer

    def _build_stock_history_note(self, stock):
        """
        Builds one small readable stock context string.

        Returned data examples:
        - "PCR Plates at C75 / 3.1"
        - "Tips at C41 / 1.1"
        """
        material_name = stock.material.product_name if stock.material_id else "Unknown material"
        sector_name = str(stock.sector) if stock.sector_id else "Unknown location"
        return f"{material_name} at {sector_name}"

    def perform_create(self, serializer):
        with transaction.atomic():
            stock = serializer.save()
            performed_by = self.request.user if self.request.user.is_authenticated else None
            source_order = stock.source_order
            # The project of the stock entry itself comes first. Without one, the
            # history row keeps the project of the order the entry was created from.
            project = stock.project
            if project is None and source_order is not None:
                project = source_order.project

            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_CREATED,
                performed_by=performed_by,
                inventory_stock=stock,
                order=source_order,
                project=project,
                quantity_delta=stock.quantity,
                quantity_unit=stock.stock_unit,
                notes=f"Created stock entry for {self._build_stock_history_note(stock)}.",
            )

    def perform_update(self, serializer):
        previous_stock = self.get_object()
        previous_quantity = previous_stock.quantity
        previous_notes = self._build_stock_history_note(previous_stock)
        previous_project = previous_stock.project

        with transaction.atomic():
            stock = serializer.save()
            performed_by = self.request.user if self.request.user.is_authenticated else None
            quantity_delta = stock.quantity - previous_quantity

            history_note = (
                f"Updated stock entry from {previous_notes} "
                f"to {self._build_stock_history_note(stock)}."
            )
            if stock.project != previous_project:
                history_note = f"{history_note} {describe_project_change(previous_project, stock.project)}"

            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_UPDATED,
                performed_by=performed_by,
                inventory_stock=stock,
                project=stock.project,
                quantity_delta=quantity_delta,
                quantity_unit=stock.stock_unit,
                notes=history_note,
            )

    def perform_destroy(self, instance):
        performed_by = self.request.user if self.request.user.is_authenticated else None
        stock_note = self._build_stock_history_note(instance)

        with transaction.atomic():
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_DELETED,
                performed_by=performed_by,
                inventory_stock=instance,
                quantity_delta=instance.quantity,
                quantity_unit=instance.stock_unit,
                notes=f"Deleted stock entry for {stock_note}.",
            )
            instance.delete()

    def _get_filtered_stock_queryset(self, include_archived=False):
        queryset = build_inventory_stock_base_queryset()

        if not include_archived:
            queryset = queryset.filter(is_archived=False)

        queryset = apply_inventory_stock_list_filters(
            queryset,
            self.request.query_params,
            self.request.user,
        )

        if self.request.user.is_authenticated:
            return queryset.prefetch_related(
                Prefetch(
                    "favorite_users",
                    queryset=User.objects.filter(id=self.request.user.id),
                )
            )

        return queryset

    def get_queryset(self):
        if self.action in {"retrieve", "archive", "restore"}:
            return self._get_filtered_stock_queryset(include_archived=True)

        return self._get_filtered_stock_queryset()

    @action(detail=False, methods=["get"])
    def favorites(self, request):
        queryset = self.get_queryset().filter(favorite_users=request.user)
        page = self.paginate_queryset(queryset)

        if page is not None:
            serializer = InventoryStockListSerializer(page, many=True, context={"request": request})
            return self.get_paginated_response(serializer.data)

        serializer = InventoryStockListSerializer(queryset, many=True, context={"request": request})
        return Response(serializer.data)

    @action(detail=False, methods=["get"])
    def low_stock(self, request):
        queryset = self.get_queryset().filter(
            models.Q(quantity__lte=0)
            | models.Q(quantity__lt=models.F("minimum_quantity"))
        )
        page = self.paginate_queryset(queryset)

        if page is not None:
            serializer = InventoryStockListSerializer(page, many=True, context={"request": request})
            return self.get_paginated_response(serializer.data)

        serializer = InventoryStockListSerializer(queryset, many=True, context={"request": request})
        return Response(serializer.data)

    @action(detail=False, methods=["get"])
    def expiring_soon(self, request):
        today = get_current_date_safe()
        soon_date = today + timedelta(days=30)

        queryset = self.get_queryset().filter(
            expiry_date__isnull=False,
            expiry_date__gte=today,
            expiry_date__lte=soon_date,
        )
        page = self.paginate_queryset(queryset)

        if page is not None:
            serializer = InventoryStockListSerializer(page, many=True, context={"request": request})
            return self.get_paginated_response(serializer.data)

        serializer = InventoryStockListSerializer(queryset, many=True, context={"request": request})
        return Response(serializer.data)

    @action(detail=False, methods=["get"])
    def expired(self, request):
        today = get_current_date_safe()

        queryset = self.get_queryset().filter(
            expiry_date__isnull=False,
            expiry_date__lt=today,
        )
        page = self.paginate_queryset(queryset)

        if page is not None:
            serializer = InventoryStockListSerializer(page, many=True, context={"request": request})
            return self.get_paginated_response(serializer.data)

        serializer = InventoryStockListSerializer(queryset, many=True, context={"request": request})
        return Response(serializer.data)

    @action(detail=False, methods=["get"])
    def archived(self, request):
        queryset = self._get_filtered_stock_queryset(include_archived=True).filter(is_archived=True)
        if not request.query_params.get("ordering"):
            # Last archived first; stocks without an archive date go to the end.
            queryset = queryset.order_by(
                order_with_empty_values_last("archived_at", is_descending=True),
                "-id",
            )
        page = self.paginate_queryset(queryset)

        if page is not None:
            serializer = InventoryStockListSerializer(page, many=True, context={"request": request})
            return self.get_paginated_response(serializer.data)

        serializer = InventoryStockListSerializer(queryset, many=True, context={"request": request})
        return Response(serializer.data)

    @action(detail=True, methods=["post"])
    def mark_favorite(self, request, pk=None):
        stock = self.get_object()
        with transaction.atomic():
            stock.favorite_users.add(request.user)
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_FAVORITED,
                performed_by=request.user if request.user.is_authenticated else None,
                inventory_stock=stock,
                quantity_delta=None,
                quantity_unit=stock.stock_unit,
                notes=f"Marked stock as favorite for {self._build_stock_history_note(stock)}.",
            )
        serializer = InventoryStockDetailSerializer(stock, context={"request": request})
        return Response(serializer.data)

    @action(detail=True, methods=["post"])
    def unmark_favorite(self, request, pk=None):
        stock = self.get_object()
        with transaction.atomic():
            stock.favorite_users.remove(request.user)
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_UNFAVORITED,
                performed_by=request.user if request.user.is_authenticated else None,
                inventory_stock=stock,
                quantity_delta=None,
                quantity_unit=stock.stock_unit,
                notes=f"Removed stock favorite flag for {self._build_stock_history_note(stock)}.",
            )
        serializer = InventoryStockDetailSerializer(stock, context={"request": request})
        return Response(serializer.data)

    @action(detail=True, methods=["post"])
    def archive(self, request, pk=None):
        stock = self.get_object()
        with transaction.atomic():
            stock.is_archived = True
            stock.archived_at = timezone.now()
            stock.save(update_fields=["is_archived", "archived_at"])
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_ARCHIVED,
                performed_by=request.user if request.user.is_authenticated else None,
                inventory_stock=stock,
                quantity_delta=None,
                quantity_unit=stock.stock_unit,
                notes=f"Archived stock entry for {self._build_stock_history_note(stock)}.",
            )
        serializer = InventoryStockDetailSerializer(stock, context={"request": request})
        return Response(serializer.data)

    @action(detail=True, methods=["post"])
    def restore(self, request, pk=None):
        stock = self.get_object()
        with transaction.atomic():
            stock.is_archived = False
            stock.archived_at = None
            stock.save(update_fields=["is_archived", "archived_at"])
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_RESTORED,
                performed_by=request.user if request.user.is_authenticated else None,
                inventory_stock=stock,
                quantity_delta=None,
                quantity_unit=stock.stock_unit,
                notes=f"Restored stock entry for {self._build_stock_history_note(stock)}.",
            )
        serializer = InventoryStockDetailSerializer(stock, context={"request": request})
        return Response(serializer.data)

    @action(detail=True, methods=["post"], permission_classes=[IsAuthenticated])
    def adjust_quantity(self, request, pk=None):
        """
        Adds a quantity to the stock entry or removes one, entered in any unit of the material.

        Accepted example:
        - {"direction": "add", "quantity": "2", "unit_id": 7}

        Returns the stock entry with its new quantity.
        """
        stock = self.get_object()
        input_serializer = InventoryStockQuantityAdjustmentSerializer(data=request.data)
        input_serializer.is_valid(raise_exception=True)
        direction = input_serializer.validated_data["direction"]
        quantity = input_serializer.validated_data["quantity"]
        unit = input_serializer.validated_data["unit"]

        with transaction.atomic():
            stock_change_note = adjust_stock_quantity(stock.id, direction, quantity, unit)
            record_inventory_action(
                performed_action=InventoryChangeRecord.ACTION_STOCK_UPDATED,
                performed_by=request.user if request.user.is_authenticated else None,
                inventory_stock=stock,
                # Like a usage, the history row keeps the quantity and unit the user entered.
                quantity_delta=get_signed_quantity(direction, quantity),
                quantity_unit=unit,
                notes=f"Adjusted stock of {self._build_stock_history_note(stock)}. {stock_change_note}",
            )

        # Read the stock entry again, so the response shows the new quantity and status.
        # Archived entries are included: the change is already saved, so the response must
        # not turn into "not found" if someone archives the entry at this very moment.
        saved_stock = self._get_filtered_stock_queryset(include_archived=True).get(id=stock.id)
        serializer = InventoryStockDetailSerializer(saved_stock, context={"request": request})
        return Response(serializer.data)


class InventoryStockTablePreferenceViewSet(viewsets.GenericViewSet):
    """
    Reads and updates the authenticated user's saved inventory stock table state.
    """

    serializer_class = InventoryStockTablePreferenceSerializer
    permission_classes = [IsAuthenticated]

    def get_queryset(self):
        return InventoryStockTablePreference.objects.filter(user=self.request.user)

    def _get_current_preference(self):
        preference, _created = InventoryStockTablePreference.objects.get_or_create(
            user=self.request.user,
            table_key=InventoryStockTablePreference.TABLE_KEY_INVENTORY_STOCK,
        )
        return preference

    @action(detail=False, methods=["get", "put", "patch"])
    def current(self, request):
        preference = self._get_current_preference()

        if request.method == "GET":
            serializer = self.get_serializer(preference)
            return Response(serializer.data)

        serializer = self.get_serializer(preference, data=request.data, partial=request.method == "PATCH")
        serializer.is_valid(raise_exception=True)
        serializer.save(
            user=request.user,
            table_key=InventoryStockTablePreference.TABLE_KEY_INVENTORY_STOCK,
        )
        return Response(serializer.data)


class InventoryDashboardTilePreferenceViewSet(viewsets.GenericViewSet):
    """
    Reads and updates one authenticated user's inventory dashboard tiles.
    """

    permission_classes = [IsAuthenticated]

    def get_queryset(self):
        return InventoryDashboardTilePreference.objects.filter(user=self.request.user).select_related("tile")

    def _get_user_preferences(self):
        tiles = list(InventoryDashboardTile.objects.all())
        existing_tile_ids = set(self.get_queryset().values_list("tile_id", flat=True))
        missing_preferences = [
            InventoryDashboardTilePreference(
                user=self.request.user,
                tile=tile,
                is_visible=tile.is_default_visible,
                position=tile.default_position,
            )
            for tile in tiles
            if tile.id not in existing_tile_ids
        ]

        if missing_preferences:
            InventoryDashboardTilePreference.objects.bulk_create(missing_preferences, ignore_conflicts=True)

        return self.get_queryset().order_by("position", "tile__default_position")

    @action(detail=False, methods=["get", "put"])
    def current(self, request):
        preferences = self._get_user_preferences()

        if request.method == "GET":
            serializer = InventoryDashboardTilePreferenceSerializer(preferences, many=True)
            return Response(serializer.data)

        update_serializer = InventoryDashboardTilePreferenceUpdateSerializer(data=request.data)
        update_serializer.is_valid(raise_exception=True)
        selected_tile_keys = update_serializer.validated_data["tile_keys"]
        selected_positions = {
            tile_key: position
            for position, tile_key in enumerate(selected_tile_keys, start=1)
        }

        for preference in preferences:
            preference.is_visible = preference.tile.key in selected_positions
            preference.position = selected_positions.get(preference.tile.key, preference.tile.default_position)

        InventoryDashboardTilePreference.objects.bulk_update(preferences, ["is_visible", "position"])
        serializer = InventoryDashboardTilePreferenceSerializer(self._get_user_preferences(), many=True)
        return Response(serializer.data)
