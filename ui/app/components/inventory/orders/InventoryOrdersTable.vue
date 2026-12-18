<script setup lang="ts">
import { computed, ref } from 'vue'
import InventoryOrdersSortHeader from '~/components/inventory/orders/InventoryOrdersSortHeader.vue'
import type { InventoryOrderListItem } from '~/types/inventory'
import { formatDateTime } from '~/utils/dateTime'
import {
  DEFAULT_INVENTORY_ORDER_SORT,
  getNextInventoryOrderSort,
  sortInventoryOrders,
  type InventoryOrderSort,
  type InventoryOrderSortColumn,
} from '~/utils/inventoryOrderSort'

type Props = {
  orders: InventoryOrderListItem[]
  selectedOrderId?: number | null
}

const props = defineProps<Props>()
const emit = defineEmits<{
  (e: 'select-order', orderId: number): void
}>()
const { t } = useI18n()

// Starts newest-first; a click on a column header changes it. Not kept between visits.
const sort = ref<InventoryOrderSort>(DEFAULT_INVENTORY_ORDER_SORT)

const sortedOrders = computed<InventoryOrderListItem[]>(() => {
  return sortInventoryOrders(props.orders, sort.value)
})

const onSortColumn = (column: InventoryOrderSortColumn): void => {
  sort.value = getNextInventoryOrderSort(sort.value, column)
}

const toDisplayValue = (value: unknown): string => {
  if (value == null) {
    return '—'
  }

  const normalizedValue = String(value).trim()
  if (normalizedValue === '') {
    return '—'
  }

  return normalizedValue
}

const statusBadgeClass = (status: string): string => {
  if (status === 'product_arrived') {
    return 'border-emerald-300 bg-emerald-100 text-emerald-900'
  }

  if (status === 'tentative') {
    return 'border-amber-300 bg-amber-100 text-amber-900'
  }

  return 'border-blue-300 bg-blue-100 text-blue-900'
}

const openLinkedStock = (stockId: number): void => {
  void navigateTo({
    path: '/inventory/all',
    query: {
      preset: 'all',
      stock: String(stockId),
    },
  })
}
</script>

<template>
  <div class="overflow-x-auto rounded-lg border border-[var(--app-border)] bg-white shadow-sm">
    <table class="min-w-full text-sm">
      <thead class="border-b border-[var(--app-border)] bg-slate-50">
        <tr>
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.order_number')"
            column="orderNumber"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.product')"
            column="product"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.date')"
            column="date"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.amount')"
            column="amount"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.unit')"
            column="unit"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.status')"
            column="status"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.ordered_by')"
            column="orderedBy"
            :sort="sort"
            @sort="onSortColumn"
          />
          <InventoryOrdersSortHeader
            :label="t('inventory.orders.table.columns.project')"
            column="project"
            :sort="sort"
            @sort="onSortColumn"
          />
          <th class="px-3 py-2 text-left font-semibold text-slate-800">
            {{ t('inventory.orders.table.columns.notes') }}
          </th>
        </tr>
      </thead>

      <tbody>
        <tr
          v-for="order in sortedOrders"
          :key="order.id"
          :class="[
            'border-b border-slate-100 transition-colors hover:bg-slate-50',
            props.selectedOrderId === order.id ? 'bg-blue-50/50' : '',
          ]"
        >
          <td class="px-3 py-2 text-slate-700">
            {{ toDisplayValue(order.id) }}
          </td>
          <td class="px-3 py-2 text-slate-700">
            <div class="flex flex-col items-start gap-1">
              <button
                type="button"
                class="cursor-pointer text-left text-sky-700 hover:text-sky-800 hover:underline"
                @click="emit('select-order', order.id)"
              >
                {{ toDisplayValue(order.material.label || order.material.product_name) }}
              </button>
              <button
                v-for="stockEntry in order.created_stock_entries"
                :key="stockEntry.id"
                type="button"
                class="cursor-pointer text-left text-xs font-medium text-sky-700 hover:text-sky-800 hover:underline"
                @click="openLinkedStock(stockEntry.id)"
              >
                [Stock #{{ stockEntry.id }}]
              </button>
            </div>
          </td>
          <td class="px-3 py-2 text-slate-700">
            {{ formatDateTime(order.order_date, { dateStyle: 'medium' }, '—') }}
          </td>

          <td class="px-3 py-2 text-slate-700">
            {{ toDisplayValue(order.amount) }}
          </td>
          <td class="px-3 py-2 text-slate-700">
            {{ toDisplayValue(order.order_unit.display_name || order.order_unit.unit?.label) }}
          </td>
          <td class="px-3 py-2">
            <span
              :class="[
                'inline-flex items-center rounded-full border px-2 py-0.5 text-[11px] font-semibold',
                statusBadgeClass(order.status),
              ]"
            >
              {{ order.status_label || order.status }}
            </span>
          </td>
          <td class="px-3 py-2 text-slate-700">
            {{
              toDisplayValue(order.who_ordered?.label || order.who_ordered?.full_name || order.who_ordered?.username)
            }}
          </td>
          <td class="px-3 py-2 text-slate-700">
            {{ toDisplayValue(order.project?.label || order.project?.name) }}
          </td>
          <td class="px-3 py-2 text-slate-700">
            {{ toDisplayValue(order.notes) }}
          </td>
        </tr>

        <tr v-if="sortedOrders.length === 0">
          <td colspan="9" class="px-3 py-10 text-center text-sm text-slate-500">
            {{ t('inventory.orders.table.empty') }}
          </td>
        </tr>
      </tbody>
    </table>
  </div>
</template>
