<script setup lang="ts">
import { computed, ref, watch } from 'vue'
import type { ColumnOrderState, PaginationState, SortingState, VisibilityState } from '@tanstack/vue-table'
import InventoryOrderCreateModal from '~/components/inventory/orders/InventoryOrderCreateModal.vue'
import InventoryStockDetailsPanel from '~/components/inventory/stock-details/InventoryStockDetailsPanel.vue'
import InventoryStockTable from './InventoryStockTable.vue'
import {
  getColumnOrderForPreset,
  getColumnVisibilityForPreset,
  getColumnVisibilityToSave,
  getDefaultSortingForPreset,
} from './inventory-stock-preset-columns'
import { placeOrderColumnAfterStatus } from './inventory-stock-table.order-column'
import { useInventoryOrderFromStock } from '~/components/inventory/stock-details/useInventoryOrderFromStock'
import { useInventoryStockPageQuery } from '~/composables/inventory/useInventoryStockPageQuery'
import { useInventoryStockQuery } from '~/composables/inventory/useInventoryStockQuery'
import { useInventoryStockTablePreferenceStore } from '~/stores/inventory/InventoryStockTablePreferenceStore'
import { useInventoryStockTableSessionStore } from '~/stores/inventory/InventoryStockTableSessionStore'
import type { InventoryStockListItem, InventoryStockPreset } from '~/types/inventory'
import { isNotFoundError } from '~/utils/notFoundError'

type Props = {
  preset?: InventoryStockPreset
  initialStockId?: number | null
}

const props = defineProps<Props>()
const emit = defineEmits<{
  (e: 'update:selected-stock-id', stockId: number | null): void
}>()

const { t } = useI18n()

const stockTablePreferenceStore = useInventoryStockTablePreferenceStore()
// Opening a stock item builds this page again. Sorting and page number are kept in this
// store, per list, so they are still there afterwards.
const stockTableSessionStore = useInventoryStockTableSessionStore()

const selectedStockId = ref<number | null>(props.initialStockId ?? null)
const effectivePreset = computed<InventoryStockPreset>(() => {
  return props.preset ?? stockTablePreferenceStore.presetState
})
const paginationState = ref<PaginationState>({
  pageIndex: stockTableSessionStore.getPageIndex(effectivePreset.value),
  pageSize: 50,
})

// The sorting the user last picked in this list, or the default sorting of the list.
const getStartSortingForPreset = (preset: InventoryStockPreset): SortingState => {
  return stockTableSessionStore.getSorting(preset) ?? getDefaultSortingForPreset(preset)
}

const setPageIndex = (pageIndex: number): void => {
  paginationState.value = {
    ...paginationState.value,
    pageIndex,
  }
  stockTableSessionStore.setPageIndex(effectivePreset.value, pageIndex)
}
// Called here, before the first request, so a search text typed in another list
// is already cleared when the stocks of this list are loaded.
stockTablePreferenceStore.resetFiltersForPreset(effectivePreset.value)
// Every list starts sorted by the property it is filtered by. It is set here, before the first
// request, so the list is not loaded twice. When it is empty the request has no `ordering`
// parameter and the backend uses its own default (newest first).
const sortingState = ref<SortingState>(getStartSortingForPreset(effectivePreset.value))
const stockPageQueryParams = computed(() => {
  return {
    preset: effectivePreset.value,
    page: paginationState.value.pageIndex + 1,
    pageSize: paginationState.value.pageSize,
    search: stockTablePreferenceStore.globalFilterState,
    sorting: sortingState.value,
  }
})
const stocksQuery = useInventoryStockPageQuery(stockPageQueryParams)
const selectedStockQueryId = computed<number>(() => selectedStockId.value ?? 0)
const selectedStockQuery = useInventoryStockQuery(selectedStockQueryId)

const stocks = computed<InventoryStockListItem[]>(() => {
  return stocksQuery.data.value?.results ?? []
})

// The search box lives inside the table. While a search text is set the table must stay on
// screen, even when it is loading or has no rows: otherwise the box would disappear and the
// user could neither keep typing nor clear the search.
const hasSearchText = computed<boolean>(() => {
  return stockTablePreferenceStore.globalFilterState.trim() !== ''
})

const totalRowCount = computed<number>(() => {
  return stocksQuery.data.value?.count ?? 0
})

const selectedStock = computed<InventoryStockListItem | null>(() => {
  if (!selectedStockId.value) {
    return null
  }

  for (const stock of stocks.value) {
    if (stock.id === selectedStockId.value) {
      return stock
    }
  }

  return selectedStockQuery.data.value ?? null
})

const stocksErrorMessage = computed<string | null>(() => {
  const err = stocksQuery.error.value
  if (!err) {
    return null
  }
  return err instanceof Error ? err.message : t('inventory.stock_workspace.error')
})

const workspaceTitle = computed<string>(() => {
  if (effectivePreset.value === 'favorite') {
    return t('inventory.page.actions.favorite_items.title')
  }

  if (effectivePreset.value === 'low_stock') {
    return t('inventory.page.actions.low_stock_items.title')
  }

  if (effectivePreset.value === 'favorite_low_stock') {
    return t('inventory.page.actions.favorite_low_stock_items.title')
  }

  if (effectivePreset.value === 'expired') {
    return t('inventory.page.actions.expired_items.title')
  }

  if (effectivePreset.value === 'archived') {
    return t('inventory.page.actions.archived_items.title')
  }

  return t('inventory.stock_workspace.title')
})

const workspaceDescription = computed<string>(() => {
  if (effectivePreset.value === 'favorite') {
    return t('inventory.page.actions.favorite_items.description')
  }

  if (effectivePreset.value === 'low_stock') {
    return t('inventory.page.actions.low_stock_items.description')
  }

  if (effectivePreset.value === 'favorite_low_stock') {
    return t('inventory.page.actions.favorite_low_stock_items.description')
  }

  if (effectivePreset.value === 'expired') {
    return t('inventory.page.actions.expired_items.description')
  }

  if (effectivePreset.value === 'archived') {
    return t('inventory.page.actions.archived_items.description')
  }

  return t('inventory.stock_workspace.description')
})

// Both low-stock lists show the order column, so an item can be reordered from the list.
const isLowStockList = computed<boolean>(() => {
  return effectivePreset.value === 'low_stock' || effectivePreset.value === 'favorite_low_stock'
})

const hasSelectedStock = computed<boolean>(() => {
  return selectedStock.value !== null
})

const setSelectedStockId = (stockId: number | null): void => {
  selectedStockId.value = stockId
  emit('update:selected-stock-id', stockId)
}

/**
 * Opens the stock detail drawer for one selected row.
 *
 * Input example:
 * - `{ id: 14, material: { id: 3, product_name: 'PBS buffer' }, ... }`
 */
const openStockDetails = (stock: InventoryStockListItem): void => {
  setSelectedStockId(stock.id)
}

const closeStockDetails = (): void => {
  setSelectedStockId(null)
}

// "Order" button, in a row of the low stock list or in the stock details:
// opens the one order window of this page for the material of that stock item.
const { isOrderModalOpen, openOrderModal, saveOrder } = useInventoryOrderFromStock()
const materialIdToOrder = ref<number | null>(null)

const openOrderModalForStock = (stock: InventoryStockListItem): void => {
  materialIdToOrder.value = stock.material.id
  openOrderModal()
}

const openOrderModalForSelectedStock = (): void => {
  if (selectedStock.value) {
    openOrderModalForStock(selectedStock.value)
  }
}

const updatePaginationState = (nextPaginationState: PaginationState): void => {
  paginationState.value = nextPaginationState
  stockTableSessionStore.setPageIndex(effectivePreset.value, nextPaginationState.pageIndex)
}

const updateSortingState = async (nextSortingState: SortingState): Promise<void> => {
  sortingState.value = nextSortingState
  stockTableSessionStore.setSorting(effectivePreset.value, nextSortingState)
  // A new sorting puts other rows on every page, so the list starts from its first page again.
  setPageIndex(0)
}

const updateGlobalFilterState = async (nextGlobalFilterState: string): Promise<void> => {
  setPageIndex(0)
  await stockTablePreferenceStore.updateGlobalFilterState(nextGlobalFilterState)
}

// A remembered page can stop existing, e.g. when items were archived and the list got shorter.
// The backend then answers with "404 Not Found"; going back to the first page shows the list again.
// Any other error (e.g. the network is down) keeps the page, so the user is not moved silently.
watch(
  () => stocksQuery.error.value,
  (stocksError) => {
    if (isNotFoundError(stocksError) && paginationState.value.pageIndex > 0) {
      setPageIndex(0)
    }
  },
)

// A filtered list shows the property it is filtered by as the second column.
// This is only applied for display; the saved layout in the store stays as it is.
const displayedColumnOrderState = computed<ColumnOrderState>(() => {
  const columnOrder = getColumnOrderForPreset(
    effectivePreset.value,
    stockTablePreferenceStore.columnOrderState,
    stockTablePreferenceStore.columnVisibilityState,
  )

  if (isLowStockList.value) {
    return placeOrderColumnAfterStatus(columnOrder)
  }

  return columnOrder
})

const displayedColumnVisibilityState = computed<VisibilityState>(() => {
  return getColumnVisibilityForPreset(effectivePreset.value, stockTablePreferenceStore.columnVisibilityState)
})

const updateColumnVisibilityState = async (nextColumnVisibilityState: VisibilityState): Promise<void> => {
  const columnVisibilityToSave = getColumnVisibilityToSave(
    effectivePreset.value,
    nextColumnVisibilityState,
    stockTablePreferenceStore.columnVisibilityState,
  )
  await stockTablePreferenceStore.updateColumnVisibilityState(columnVisibilityToSave)
}

watch(
  () => props.preset,
  (nextPreset) => {
    if (!nextPreset) {
      return
    }

    if (nextPreset !== stockTablePreferenceStore.presetState) {
      void stockTablePreferenceStore.updatePresetState(nextPreset)
    }
  },
  { immediate: true },
)

// Switching to another list replaces sorting and page number with the ones of that list:
// what the user last picked there, or the default sorting and the first page.
// This also runs when the list comes from the saved preference, which is loaded
// a moment after this component is created.
watch(effectivePreset, (nextPreset) => {
  stockTablePreferenceStore.resetFiltersForPreset(nextPreset)
  sortingState.value = getStartSortingForPreset(nextPreset)
  paginationState.value = {
    ...paginationState.value,
    pageIndex: stockTableSessionStore.getPageIndex(nextPreset),
  }
})

watch(
  () => props.initialStockId,
  (nextStockId) => {
    selectedStockId.value = nextStockId ?? null
  },
  { immediate: true },
)
</script>

<template>
  <section class="space-y-3">
    <p class="inventory-section-title">{{ workspaceTitle }}</p>

    <div
      :class="[
        'grid items-start gap-4',
        hasSelectedStock ? 'xl:grid-cols-[minmax(0,1.45fr)_minmax(0,1fr)]' : 'grid-cols-1',
      ]"
    >
      <UCard
        class="min-w-0"
        :ui="{
          root: 'core-card divide-y divide-slate-200/70',
        }"
      >
        <template #header>
          <div class="space-y-1">
            <p class="text-sm font-semibold text-slate-800">{{ workspaceTitle }}</p>
            <p class="text-sm text-slate-600">{{ workspaceDescription }}</p>
          </div>
        </template>

        <p v-if="stocksQuery.isPending.value && !hasSearchText" class="text-sm text-slate-600">
          {{ t('inventory.stock_workspace.loading') }}
        </p>
        <p v-else-if="stocksErrorMessage" class="text-sm text-red-600">
          {{ stocksErrorMessage }}
        </p>
        <p v-else-if="stocks.length === 0 && !hasSearchText" class="text-sm text-slate-600">
          {{ t('inventory.stock_workspace.empty') }}
        </p>
        <InventoryStockTable
          v-else
          :stocks="stocks"
          :pagination-state="paginationState"
          :total-row-count="totalRowCount"
          :sorting-state="sortingState"
          :global-filter-state="stockTablePreferenceStore.globalFilterState"
          :column-filters-state="stockTablePreferenceStore.columnFiltersState"
          :column-order-state="displayedColumnOrderState"
          :column-visibility-state="displayedColumnVisibilityState"
          :show-archived-at-column="effectivePreset === 'archived'"
          :show-order-column="isLowStockList"
          @pagination-change="updatePaginationState"
          @sorting-change="updateSortingState"
          @global-filter-change="updateGlobalFilterState"
          @column-filters-change="stockTablePreferenceStore.updateColumnFiltersState"
          @column-order-change="stockTablePreferenceStore.updateColumnOrderState"
          @column-visibility-change="updateColumnVisibilityState"
          @select-stock="openStockDetails"
          @order-stock="openOrderModalForStock"
        />
      </UCard>

      <!-- Below xl the panel slides over the page, so this dimmed backdrop closes it on click. -->
      <div
        v-if="hasSelectedStock"
        class="fixed inset-0 z-[85] bg-slate-900/30 xl:hidden"
        aria-hidden="true"
        @click="closeStockDetails"
      />

      <!--
        From xl up: the panel sits beside the table and stays sticky while the table scrolls.
        Below xl: there is no room beside the table, so the panel is fixed to the right edge of the window.
        z-[90] keeps it above the navigation drawer (z-[75]) and its open button (z-[80]).
      -->
      <InventoryStockDetailsPanel
        v-if="hasSelectedStock"
        class="min-w-0 max-xl:fixed max-xl:inset-y-0 max-xl:right-0 max-xl:z-[90] max-xl:max-w-xl max-xl:rounded-none xl:sticky xl:top-4 xl:max-h-[calc(100dvh-2rem)]"
        :open="hasSelectedStock"
        :stock="selectedStock"
        @close="closeStockDetails"
        @select-stock="setSelectedStockId"
        @order-item="openOrderModalForSelectedStock"
      />
    </div>

    <!-- Only created while open: the window loads all materials and all orders, which most visits never need. -->
    <InventoryOrderCreateModal
      v-if="isOrderModalOpen"
      :open="isOrderModalOpen"
      :initial-material-id="materialIdToOrder"
      @update:open="isOrderModalOpen = $event"
      @submit="saveOrder"
    />
  </section>
</template>
