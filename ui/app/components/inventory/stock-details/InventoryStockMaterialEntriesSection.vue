<script setup lang="ts">
import { computed } from 'vue'
import { useInventoryMaterialStocksQuery } from '~/composables/inventory/useInventoryMaterialStocksQuery'
import type { InventoryMaterialUnitSummary, InventoryStockListItem } from '~/types/inventory'
import { formatDateTime } from '~/utils/dateTime'
import {
  buildMaterialStockEntriesSummary,
  type MaterialStockEntriesSummary,
} from '~/utils/inventoryMaterialStockEntries'

type Props = {
  materialId: number
  // The stock entry the panel is showing right now; it is highlighted in the list.
  currentStockId: number
  // All units of the material, used to name the base unit of the total. Empty while the material loads.
  materialUnits: InventoryMaterialUnitSummary[]
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (e: 'select-stock', stockId: number): void
}>()

const { t } = useI18n()

const materialIdRef = computed<number>(() => props.materialId)
const materialStocksQuery = useInventoryMaterialStocksQuery(materialIdRef)

const summary = computed<MaterialStockEntriesSummary>(() => {
  return buildMaterialStockEntriesSummary(materialStocksQuery.data.value ?? [])
})

const getUnitLabel = (unit: InventoryMaterialUnitSummary): string => {
  return unit.display_name || unit.unit?.label || unit.unit?.name || ''
}

// '400.000000' -> '400', '2.500000' -> '2.5'
const formatQuantity = (quantity: string): string => {
  const quantityNumber = Number(quantity)
  return Number.isNaN(quantityNumber) ? quantity : String(quantityNumber)
}

const baseUnitLabel = computed<string>(() => {
  const baseUnit = props.materialUnits.find((unit) => unit.is_base_unit)
  if (baseUnit) {
    return getUnitLabel(baseUnit)
  }

  // The material is still loading or failed to load: a shown entry counted in the base unit names it too.
  const entryInBaseUnit = summary.value.entries.find((entry) => entry.stock_unit.is_base_unit)
  return entryInBaseUnit ? getUnitLabel(entryInBaseUnit.stock_unit) : ''
})

const totalText = computed<string>(() => {
  return `${summary.value.totalInBaseUnits} ${baseUnitLabel.value}`.trim()
})

// The same total in the stock unit, e.g. '9 [carton]'. Empty when the entries do not share one such unit.
const totalInSharedStockUnitText = computed<string>(() => {
  const sharedStockUnit = summary.value.sharedStockUnit
  const totalInSharedStockUnit = summary.value.totalInSharedStockUnit
  if (sharedStockUnit === null || totalInSharedStockUnit === null) {
    return ''
  }

  return `${totalInSharedStockUnit} ${getUnitLabel(sharedStockUnit)}`.trim()
})

// True when nothing is left of this material and the list shows only its newest empty entry.
const showsOnlyEmptyEntry = computed<boolean>(() => {
  const entries = summary.value.entries
  return entries.length === 1 && Number(entries[0]?.quantity) === 0
})

const formatDate = (dateValue: string | null): string => {
  return formatDateTime(dateValue, { dateStyle: 'medium' }, t('inventory.stock_drawer.values.none'))
}

const getOrderText = (entry: InventoryStockListItem): string => {
  if (!entry.source_order) {
    return t('inventory.stock_drawer.material_entries.no_order')
  }

  return t('inventory.stock_drawer.material_entries.order', {
    orderId: entry.source_order.id,
    date: formatDate(entry.source_order.order_date),
  })
}
</script>

<template>
  <section class="space-y-3 rounded-xl border border-slate-200 bg-white p-4">
    <p class="text-xs font-semibold tracking-[0.12em] text-slate-500 uppercase">
      {{ t('inventory.stock_drawer.sections.material_entries') }}
    </p>

    <p v-if="materialStocksQuery.isPending.value" class="text-sm text-slate-500">
      {{ t('inventory.stock_drawer.material_entries.loading') }}
    </p>
    <p v-else-if="materialStocksQuery.isError.value" class="text-sm text-slate-600">
      {{ t('inventory.stock_drawer.material_entries.load_failed') }}
    </p>
    <p v-else-if="summary.entries.length === 0" class="text-sm text-slate-600">
      {{ t('inventory.stock_drawer.material_entries.none') }}
    </p>

    <template v-else>
      <div class="rounded-lg border border-slate-200 bg-slate-50 px-3 py-2">
        <p class="text-[11px] font-semibold tracking-[0.06em] text-slate-500 uppercase">
          {{ t('inventory.stock_drawer.material_entries.total', { count: summary.entries.length }) }}
        </p>
        <p class="mt-1 text-sm font-semibold text-slate-800">
          {{ totalText }}
          <span v-if="totalInSharedStockUnitText !== ''" class="font-normal text-slate-500">
            ({{ totalInSharedStockUnitText }})
          </span>
        </p>
      </div>

      <p v-if="showsOnlyEmptyEntry" class="text-sm text-slate-600">
        {{ t('inventory.stock_drawer.material_entries.only_empty') }}
      </p>

      <ul class="space-y-2">
        <li v-for="entry in summary.entries" :key="entry.id">
          <button
            type="button"
            :aria-current="entry.id === props.currentStockId ? 'true' : undefined"
            :class="[
              'w-full rounded-lg border px-3 py-2 text-left',
              entry.id === props.currentStockId
                ? 'border-[var(--app-accent)] bg-[var(--app-accent-soft)]'
                : 'border-slate-200 bg-slate-50 hover:border-slate-300 hover:bg-slate-100',
            ]"
            @click="emit('select-stock', entry.id)"
          >
            <span class="flex items-start justify-between gap-3 text-sm text-slate-800">
              <span class="min-w-0 font-medium">
                {{ entry.location_label || t('inventory.stock_drawer.values.none') }}
              </span>
              <span class="shrink-0 font-semibold">
                {{ formatQuantity(entry.quantity) }} {{ getUnitLabel(entry.stock_unit) }}
              </span>
            </span>
            <span class="mt-1 block text-xs text-slate-500">
              {{ t('inventory.stock_drawer.fields.lot_number') }}:
              {{ entry.lot_number || t('inventory.stock_drawer.values.none') }}
              · {{ t('inventory.stock_drawer.fields.expiry_date') }}:
              <!--
                Shown as sent ('2030-05-01'), like in the overview above. It is a day without a time,
                and formatting it as a date and time would show the day before west of UTC.
              -->
              {{ entry.expiry_date || t('inventory.stock_drawer.values.none') }}
            </span>
            <span class="block text-xs text-slate-500">
              {{ getOrderText(entry) }}
              · {{ t('inventory.stock_drawer.material_entries.added', { date: formatDate(entry.created_at) }) }}
            </span>
            <span v-if="entry.id === props.currentStockId" class="mt-1 block text-xs font-medium text-slate-700">
              {{ t('inventory.stock_drawer.material_entries.current') }}
            </span>
          </button>
        </li>
      </ul>
    </template>
  </section>
</template>
