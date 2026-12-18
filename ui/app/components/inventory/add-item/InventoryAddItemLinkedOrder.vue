<script setup lang="ts">
import { computed } from 'vue'
import type { InventoryOrderListItem } from '~/types/inventory'
import { formatDateTime } from '~/utils/dateTime'

type Props = {
  // Order the saved stock item will be linked to, e.g. `130`. `null` = not linked.
  linkedOrderId: number | null
  // Full data of that order for the summary line. `null` when it is not in the loaded order list.
  linkedOrder: InventoryOrderListItem | null
}

const props = defineProps<Props>()

const { t } = useI18n()

/**
 * Builds the one-line summary shown under the order number.
 *
 * Returned example:
 * - `'Pipette tips 200 µl · 2 box · Dec 3, 2026 · Ordered'`
 */
const orderSummary = computed<string>(() => {
  const order = props.linkedOrder
  if (!order) {
    return ''
  }

  const materialLabel = order.material.label || order.material.product_name || `Material #${order.material.id}`
  const amountLabel = `${order.amount} ${order.order_unit.display_name || ''}`.trim()
  const dateLabel = formatDateTime(order.order_date, { dateStyle: 'medium' })
  const statusLabel = order.status_label || order.status

  return [materialLabel, amountLabel, dateLabel, statusLabel].join(' · ')
})
</script>

<template>
  <!-- Display only: the link is set by the prefill, it cannot be typed in here. -->
  <section
    class="rounded-lg border p-3"
    :class="props.linkedOrderId === null ? 'border-slate-200 bg-slate-50' : 'border-emerald-200 bg-emerald-50'"
    data-testid="add-item-linked-order"
  >
    <p class="text-[11px] font-semibold tracking-[0.06em] text-slate-500 uppercase">
      {{ t('inventory.add_item.linked_order.title') }}
    </p>

    <template v-if="props.linkedOrderId === null">
      <p class="text-sm font-medium text-slate-700">{{ t('inventory.add_item.linked_order.not_linked') }}</p>
      <p class="text-xs text-slate-500">{{ t('inventory.add_item.linked_order.not_linked_hint') }}</p>
    </template>

    <template v-else>
      <p class="text-base font-semibold text-slate-900">
        {{ t('inventory.add_item.linked_order.order', { id: props.linkedOrderId }) }}
      </p>
      <p v-if="orderSummary !== ''" class="text-sm text-slate-700">{{ orderSummary }}</p>
      <p class="text-xs text-slate-500">{{ t('inventory.add_item.linked_order.linked_hint') }}</p>
    </template>
  </section>
</template>
