<script setup lang="ts">
import { computed } from 'vue'
import type { InventoryOrderSort, InventoryOrderSortColumn } from '~/utils/inventoryOrderSort'

type Props = {
  label: string
  // Column this header sorts by, e.g. `'date'`.
  column: InventoryOrderSortColumn
  // Sort currently applied to the table, e.g. `{ column: 'date', direction: 'desc' }`.
  sort: InventoryOrderSort
}

const props = defineProps<Props>()
const emit = defineEmits<{
  (e: 'sort', column: InventoryOrderSortColumn): void
}>()

const isActive = computed<boolean>(() => props.sort.column === props.column)

const iconName = computed<string>(() => {
  if (!isActive.value) {
    return 'i-heroicons-chevron-up-down'
  }

  return props.sort.direction === 'asc' ? 'i-heroicons-chevron-up' : 'i-heroicons-chevron-down'
})

// Tells screen readers which column the table is sorted by.
const ariaSort = computed<'ascending' | 'descending' | 'none'>(() => {
  if (!isActive.value) {
    return 'none'
  }

  return props.sort.direction === 'asc' ? 'ascending' : 'descending'
})
</script>

<template>
  <th class="px-3 py-2 text-left font-semibold text-slate-800" :aria-sort="ariaSort">
    <button
      type="button"
      class="inline-flex cursor-pointer items-center gap-1 hover:text-sky-800"
      @click="emit('sort', props.column)"
    >
      <span>{{ props.label }}</span>
      <UIcon :name="iconName" class="h-4 w-4" :class="isActive ? 'text-slate-800' : 'text-slate-400'" />
    </button>
  </th>
</template>
