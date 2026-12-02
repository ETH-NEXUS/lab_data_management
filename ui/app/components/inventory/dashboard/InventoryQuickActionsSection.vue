<script setup lang="ts">
import { computed } from 'vue'

type InventoryActionItem = {
  id: string
  title: string
  icon?: string
}

const emit = defineEmits<{
  (e: 'select-action', actionId: string): void
}>()

const { t } = useI18n()

/**
 * Primary "all items" action rendered as direct link button.
 *
 * Returned data example:
 * - `{ id: 'all_items', title: 'All items' }`
 */
const allItemsAction = computed<InventoryActionItem>(() => ({
  id: 'all_items',
  title: t('inventory.page.actions.all_items.title'),
}))

/**
 * Secondary primary action rendered as direct link button.
 *
 * Returned data example:
 * - `{ id: 'order', title: 'Order' }`
 */
const ordersAction = computed<InventoryActionItem>(() => ({
  id: 'order',
  title: t('inventory.page.actions.order.title'),
}))

/**
 * Shortcut to the stock list filtered to low stock items.
 *
 * Returned data example:
 * - `{ id: 'low_stock_items', title: 'Low stock items' }`
 */
const lowStockItemsAction = computed<InventoryActionItem>(() => ({
  id: 'low_stock_items',
  title: t('inventory.page.actions.low_stock_items.title'),
}))

/**
 * Shortcut to the stock list filtered to archived items.
 *
 * Returned data example:
 * - `{ id: 'archived_items', title: 'Archived items' }`
 */
const archivedItemsAction = computed<InventoryActionItem>(() => ({
  id: 'archived_items',
  title: t('inventory.page.actions.archived_items.title'),
}))

/**
 * Secondary icon actions shown separately to the right.
 *
 * Returned data example:
 * - `[{ id: 'add_new_item', title: 'Add new item', icon: 'i-heroicons-plus' }]`
 */
const sideActions = computed<InventoryActionItem[]>(() => [
  {
    id: 'add_new_item',
    title: t('inventory.page.actions.add_new_item.title'),
    icon: 'i-heroicons-plus',
  },
])

/**
 * Forwards selected quick action id to parent layout.
 *
 * Input example:
 * - `actionId = 'all_items'`
 */
const onSelectAction = (actionId: string): void => {
  emit('select-action', actionId)
}
</script>

<template>
  <section class="space-y-4">
    <h2 class="inventory-compact-title">{{ t('inventory.page.title') }}</h2>

    <div class="grid gap-4 lg:grid-cols-[minmax(0,1fr)_auto] lg:items-start">
      <div class="grid gap-3 sm:grid-cols-2 xl:grid-cols-4">
        <NuxtLink to="/inventory/all?preset=all" class="inventory-toolbar-card inventory-toolbar-card--primary">
          <span class="truncate">{{ allItemsAction.title }}</span>
        </NuxtLink>

        <NuxtLink to="/inventory/orders" class="inventory-toolbar-card inventory-toolbar-card--primary">
          <span class="truncate">{{ ordersAction.title }}</span>
        </NuxtLink>

        <NuxtLink to="/inventory/all?preset=low_stock" class="inventory-toolbar-card">
          <span class="truncate">{{ lowStockItemsAction.title }}</span>
        </NuxtLink>

        <NuxtLink to="/inventory/all?preset=archived" class="inventory-toolbar-card">
          <span class="truncate">{{ archivedItemsAction.title }}</span>
        </NuxtLink>
      </div>

      <div class="flex gap-3 lg:flex-col">
        <button
          v-for="action in sideActions"
          :key="action.id"
          type="button"
          class="inventory-side-card"
          @click="onSelectAction(action.id)"
        >
          <span class="inventory-side-card-icon">
            <UIcon :name="action.icon || 'i-heroicons-circle-stack'" class="size-5 text-slate-700" />
          </span>
          <span class="text-sm text-slate-700">{{ action.title }}</span>
        </button>
      </div>
    </div>
  </section>
</template>
