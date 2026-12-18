<script setup lang="ts">
import { computed, ref, watch } from 'vue'
import { useQueryClient } from '@tanstack/vue-query'
import { storeToRefs } from 'pinia'
import type { InventoryStockListItem } from '~/types/inventory'
import InventoryStockAdjustModeSwitch, {
  type InventoryStockAdjustMode,
} from '~/components/inventory/stock-details/InventoryStockAdjustModeSwitch.vue'
import InventoryStockMovePanel from '~/components/inventory/stock-details/InventoryStockMovePanel.vue'
import InventoryStockQuickAdjustPanel from '~/components/inventory/stock-details/InventoryStockQuickAdjustPanel.vue'
import InventoryStockQuantityChangePanel from '~/components/inventory/stock-details/InventoryStockQuantityChangePanel.vue'
import InventoryStockQuickActionsBar from '~/components/inventory/stock-details/InventoryStockQuickActionsBar.vue'
import InventoryStockRecordUsagePanel from '~/components/inventory/stock-details/InventoryStockRecordUsagePanel.vue'
import InventoryStockProjectPanel from '~/components/inventory/stock-project/InventoryStockProjectPanel.vue'
import { useInventoryStockProjectEdit } from '~/components/inventory/stock-project/useInventoryStockProjectEdit'
import { useInventoryStockStore } from '~/stores/inventory/InventoryStock'
import { useInventoryMaterialQuery } from '~/composables/inventory/useInventoryMaterialQuery'
import { useInventoryStockMoveItem } from '~/components/inventory/stock-details/useInventoryStockMoveItem'
import { useInventoryStockQuantityChange } from '~/components/inventory/stock-details/useInventoryStockQuantityChange'
import { useInventoryStockQuickAdjust } from '~/components/inventory/stock-details/useInventoryStockQuickAdjust'
import { useInventoryStockRecordUsage } from '~/components/inventory/stock-details/useInventoryStockRecordUsage'
import { INVENTORY_STOCK_PAGES_QUERY_KEY, INVENTORY_STOCKS_QUERY_KEY } from '~/types/inventory'
import { getErrorMessage } from '~/utils/errors'

type Props = {
  open: boolean
  stock: InventoryStockListItem | null
}

const props = defineProps<Props>()
const emit = defineEmits<{
  // 'order-item': the page opens the order window for the material of this stock item.
  (e: 'close' | 'order-item'): void
}>()
const toast = useToast()
const route = useRoute()
const queryClient = useQueryClient()
const inventoryStockStore = useInventoryStockStore()
const { isMarkingFavorite, isUnmarkingFavorite, isArchivingStock, isRestoringStock } = storeToRefs(inventoryStockStore)
const isArchiveConfirmOpen = ref(false)

const isArchivedView = computed<boolean>(() => {
  const presetValue = route.query.preset
  const normalizedPreset = Array.isArray(presetValue) ? presetValue[0] : presetValue

  return normalizedPreset === 'archived'
})

const selectedMaterialId = computed<number>(() => {
  return props.stock?.material?.id ?? 0
})

const selectedMaterialQuery = useInventoryMaterialQuery(selectedMaterialId)

const isTogglingFavorite = computed<boolean>(() => {
  return isMarkingFavorite.value || isUnmarkingFavorite.value
})

const {
  isEditingStock,
  isSavingStockAdjustment,
  editQuantity,
  editMinimumQuantity,
  editNotes,
  stockUnitLabel,
  openEditMode,
  cancelEditMode,
  saveStockAdjustment,
} = useInventoryStockQuickAdjust(props)

const {
  isMovingStock,
  isSavingMove,
  selectedRoomId,
  selectedSectorIds,
  rooms,
  filteredSectors,
  isLookupsLoading,
  lookupsErrorMessage,
  isMoveSaveDisabled,
  openMoveMode,
  cancelMoveMode,
  saveMove,
} = useInventoryStockMoveItem(props)

const {
  isEditingProject,
  isSavingProject,
  selectedProjectId: selectedStockProjectId,
  isProjectSaveDisabled,
  openProjectMode,
  cancelProjectMode,
  saveProject,
} = useInventoryStockProjectEdit(props)

const recordUsageProps = {
  get open() {
    return props.open
  },
  get stock() {
    return props.stock
  },
  get materialDetail() {
    return selectedMaterialQuery.data.value ?? null
  },
}

const {
  isRecordingUsage,
  isSavingUsage,
  selectedProjectId,
  selectedExperimentId,
  quantityUsed,
  selectedUsageUnitId,
  usageNotes,
  projects,
  filteredExperiments,
  usageUnitOptions,
  stockItemLabel,
  openUsageMode,
  cancelUsageMode,
  saveUsage,
} = useInventoryStockRecordUsage(recordUsageProps)

// "Adjust stock" has two forms; the add / remove form is the everyday one, so it opens first.
const adjustMode = ref<InventoryStockAdjustMode>('change')

const {
  isSavingQuantityChange,
  changeDirection,
  changeQuantity,
  selectedChangeUnitId,
  changeUnitOptions,
  resetQuantityChangeDraft,
  saveQuantityChange,
} = useInventoryStockQuantityChange(recordUsageProps)

const openAdjustMode = (): void => {
  adjustMode.value = 'change'
  resetQuantityChangeDraft()
  openEditMode()
}

const saveQuantityChangeAndClose = async (): Promise<void> => {
  const wasSaved = await saveQuantityChange()
  if (wasSaved) cancelEditMode()
}

// Beside the table the panel stays open while another row is selected. The "Adjust stock",
// "Move item", "Project" and "Record usage" forms hold values typed for one stock entry, so an open form
// is closed when the entry changes: otherwise they could be saved into the newly selected one.
watch(
  () => props.stock?.id,
  () => {
    cancelEditMode()
    cancelMoveMode()
    cancelProjectMode()
    cancelUsageMode()
  },
)

const toggleFavorite = async (): Promise<void> => {
  const stock = props.stock
  if (!stock || isTogglingFavorite.value) return

  try {
    if (stock.is_favorite) {
      await inventoryStockStore.unmarkFavorite(stock.id)
      toast.add({
        title: 'Removed from favorites',
        color: 'success',
        duration: 2500,
      })
    } else {
      await inventoryStockStore.markFavorite(stock.id)
      toast.add({
        title: 'Marked as favorite',
        color: 'success',
        duration: 2500,
      })
    }

    await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCKS_QUERY_KEY })
    await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCK_PAGES_QUERY_KEY })
  } catch (err: unknown) {
    toast.add({
      title: 'Failed to update favorite state',
      description: getErrorMessage(err),
      color: 'error',
      duration: 4000,
    })
  }
}

const openArchiveConfirmation = (): void => {
  if (!props.stock || isArchivingStock.value) {
    return
  }

  isArchiveConfirmOpen.value = true
}

const cancelArchiveConfirmation = (): void => {
  if (isArchivingStock.value) {
    return
  }

  isArchiveConfirmOpen.value = false
}

const confirmArchiveItem = async (): Promise<void> => {
  const stock = props.stock
  if (!stock || isArchivingStock.value) return

  try {
    await inventoryStockStore.archiveStock(stock.id)
    await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCKS_QUERY_KEY })
    await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCK_PAGES_QUERY_KEY })
    isArchiveConfirmOpen.value = false
    toast.add({
      title: 'Stock item archived',
      color: 'success',
      duration: 2500,
    })
  } catch (err: unknown) {
    toast.add({
      title: 'Failed to archive stock item',
      description: getErrorMessage(err),
      color: 'error',
      duration: 4000,
    })
  }
}

const restoreItem = async (): Promise<void> => {
  const stock = props.stock
  if (!stock || isRestoringStock.value) return

  try {
    await inventoryStockStore.restoreStock(stock.id)
    await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCKS_QUERY_KEY })
    await queryClient.invalidateQueries({ queryKey: INVENTORY_STOCK_PAGES_QUERY_KEY })
    emit('close')
    toast.add({
      title: 'Stock item restored',
      color: 'success',
      duration: 2500,
    })
  } catch (err: unknown) {
    toast.add({
      title: 'Failed to restore stock item',
      description: getErrorMessage(err),
      color: 'error',
      duration: 4000,
    })
  }
}
</script>

<template>
  <section class="space-y-3 rounded-xl border border-slate-200 bg-white p-4">
    <InventoryStockQuickActionsBar
      :is-favorite="Boolean(props.stock?.is_favorite)"
      :is-archived-view="isArchivedView"
      :is-editing-stock="isEditingStock"
      :is-moving-stock="isMovingStock"
      :is-editing-project="isEditingProject"
      :is-recording-usage="isRecordingUsage"
      :is-toggling-favorite="isTogglingFavorite"
      :is-archiving-stock="isArchivingStock"
      :is-restoring-stock="isRestoringStock"
      @adjust-stock="openAdjustMode"
      @move-item="openMoveMode"
      @set-project="openProjectMode"
      @record-usage="openUsageMode"
      @order-item="emit('order-item')"
      @toggle-favorite="toggleFavorite"
      @archive-item="openArchiveConfirmation"
      @restore-item="restoreItem"
    />

    <UModal
      :open="isArchiveConfirmOpen"
      title="Archive stock item?"
      description="This will hide the item from active inventory views."
      class="w-full sm:max-w-lg"
      :ui="{ content: 'rounded-2xl bg-white shadow-md' }"
      @update:open="(isOpen) => (isArchiveConfirmOpen = isOpen)"
    >
      <template #footer>
        <div class="flex w-full justify-end gap-2 px-6 pb-6">
          <UButton
            variant="ghost"
            color="neutral"
            label="Cancel"
            :disabled="isArchivingStock"
            @click="cancelArchiveConfirmation"
          />
          <UButton
            color="warning"
            label="Archive item"
            :loading="isArchivingStock"
            :disabled="isArchivingStock"
            @click="confirmArchiveItem"
          />
        </div>
      </template>
    </UModal>

    <InventoryStockAdjustModeSwitch
      v-if="isEditingStock"
      :mode="adjustMode"
      :disabled="isSavingStockAdjustment || isSavingQuantityChange"
      @update:mode="adjustMode = $event"
    />

    <InventoryStockQuantityChangePanel
      :open="isEditingStock && adjustMode === 'change'"
      :is-saving-quantity-change="isSavingQuantityChange"
      :change-direction="changeDirection"
      :change-quantity="changeQuantity"
      :selected-change-unit-id="selectedChangeUnitId"
      :change-unit-options="changeUnitOptions"
      :stock-unit-label="stockUnitLabel"
      @update:change-direction="changeDirection = $event"
      @update:change-quantity="changeQuantity = $event"
      @update:selected-change-unit-id="selectedChangeUnitId = $event"
      @cancel="cancelEditMode"
      @save="saveQuantityChangeAndClose"
    />

    <InventoryStockQuickAdjustPanel
      :open="isEditingStock && adjustMode === 'total'"
      :is-saving-stock-adjustment="isSavingStockAdjustment"
      :edit-quantity="editQuantity"
      :edit-minimum-quantity="editMinimumQuantity"
      :edit-notes="editNotes"
      :stock-unit-label="stockUnitLabel"
      @update:edit-quantity="editQuantity = $event"
      @update:edit-minimum-quantity="editMinimumQuantity = $event"
      @update:edit-notes="editNotes = $event"
      @cancel="cancelEditMode"
      @save="saveStockAdjustment"
    />

    <InventoryStockMovePanel
      :open="isMovingStock"
      :is-saving-move="isSavingMove"
      :selected-room-id="selectedRoomId"
      :selected-sector-ids="selectedSectorIds"
      :rooms="rooms"
      :filtered-sectors="filteredSectors"
      :is-lookups-loading="isLookupsLoading"
      :lookups-error-message="lookupsErrorMessage"
      :is-move-save-disabled="isMoveSaveDisabled"
      @update:selected-room-id="selectedRoomId = $event"
      @update:selected-sector-ids="selectedSectorIds = $event"
      @cancel="cancelMoveMode"
      @save="saveMove"
    />

    <InventoryStockProjectPanel
      :open="isEditingProject"
      :is-saving-project="isSavingProject"
      :selected-project-id="selectedStockProjectId"
      :is-project-save-disabled="isProjectSaveDisabled"
      @update:selected-project-id="selectedStockProjectId = $event"
      @cancel="cancelProjectMode"
      @save="saveProject"
    />

    <InventoryStockRecordUsagePanel
      :open="isRecordingUsage"
      :is-saving-usage="isSavingUsage"
      :stock-item-label="stockItemLabel"
      :selected-project-id="selectedProjectId"
      :selected-experiment-id="selectedExperimentId"
      :quantity-used="quantityUsed"
      :selected-usage-unit-id="selectedUsageUnitId"
      :usage-notes="usageNotes"
      :projects="projects"
      :filtered-experiments="filteredExperiments"
      :usage-unit-options="usageUnitOptions"
      @update:selected-project-id="selectedProjectId = $event"
      @update:selected-experiment-id="selectedExperimentId = $event"
      @update:quantity-used="quantityUsed = $event"
      @update:selected-usage-unit-id="selectedUsageUnitId = $event"
      @update:usage-notes="usageNotes = $event"
      @cancel="cancelUsageMode"
      @save="saveUsage"
    />
  </section>
</template>
