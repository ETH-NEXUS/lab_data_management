<script setup lang="ts">
/**
 * Switches "Adjust stock" between its two forms:
 * - 'change': add or remove a quantity, in any unit of the material
 * - 'total': type the new total quantity, in the stock unit
 */
export type InventoryStockAdjustMode = 'change' | 'total'

type Props = {
  mode: InventoryStockAdjustMode
  disabled: boolean
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (e: 'update:mode', value: InventoryStockAdjustMode): void
}>()

const { t } = useI18n()
</script>

<template>
  <div class="flex gap-2">
    <UButton
      size="sm"
      color="primary"
      :variant="props.mode === 'change' ? 'solid' : 'outline'"
      :label="t('inventory.stock_drawer.quantity_change.modes.change')"
      :disabled="props.disabled"
      @click="emit('update:mode', 'change')"
    />
    <UButton
      size="sm"
      color="primary"
      :variant="props.mode === 'total' ? 'solid' : 'outline'"
      :label="t('inventory.stock_drawer.quantity_change.modes.total')"
      :disabled="props.disabled"
      @click="emit('update:mode', 'total')"
    />
  </div>
</template>
