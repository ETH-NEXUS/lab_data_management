<script setup lang="ts">
import type { InventoryOrderListItem } from '~/types/inventory'
import { formatNumericString } from '~/components/inventory/stock-table/inventory-stock-table.values'
import { formatDateTime } from '~/utils/dateTime'

/**
 * Warning shown in the order window when the chosen material already has open orders,
 * so the same material is not ordered twice by accident. It only informs; saving stays possible.
 *
 * Accepted data example:
 * - `openOrders = [{ id: 15, order_date: '2026-12-01T00:00:00Z', amount: '2', order_unit: { display_name: 'carton' }, status_label: 'Tentative', ... }]`
 */
type Props = {
  openOrders: InventoryOrderListItem[]
  isLoading: boolean
  hasError: boolean
}

const props = defineProps<Props>()
const { t } = useI18n()
</script>

<template>
  <p v-if="props.isLoading" class="text-xs text-slate-500">
    {{ t('inventory.orders.open_orders_notice.loading') }}
  </p>
  <!-- Said out loud, so a failed check is not mistaken for "no open orders". -->
  <p v-else-if="props.hasError" class="text-xs text-red-600">
    {{ t('inventory.orders.open_orders_notice.error') }}
  </p>
  <!-- Orders already known stay visible while the list is checked again. -->
  <div
    v-if="props.openOrders.length > 0"
    class="space-y-1 rounded-md border border-amber-300 bg-amber-50 px-3 py-2 text-sm text-amber-900"
  >
    <p class="font-medium">{{ t('inventory.orders.open_orders_notice.title') }}</p>
    <ul class="space-y-0.5">
      <li v-for="order in props.openOrders" :key="order.id">
        <!-- Opens in a new tab, so what is already typed into the order window is not lost. -->
        <NuxtLink
          :to="{ path: '/inventory/orders', query: { order: String(order.id) } }"
          target="_blank"
          class="font-medium text-sky-700 hover:text-sky-800 hover:underline"
        >
          {{ t('inventory.orders.open_orders_notice.order_link', { orderId: order.id }) }}
        </NuxtLink>
        · {{ formatDateTime(order.order_date, { dateStyle: 'medium' }, '—') }} · {{ formatNumericString(order.amount) }}
        {{ order.order_unit.display_name }} · {{ order.status_label || order.status }}
      </li>
    </ul>
  </div>
</template>
