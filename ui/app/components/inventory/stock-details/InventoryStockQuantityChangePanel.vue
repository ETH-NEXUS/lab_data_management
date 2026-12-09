<script setup lang="ts">
import { computed } from 'vue'
import type { InventoryStockAdjustmentDirection } from '~/types/inventory'
import type { InventoryStockUnitOption } from '~/utils/inventoryStockUnitOptions'

type Props = {
  open: boolean
  isSavingQuantityChange: boolean
  changeDirection: InventoryStockAdjustmentDirection
  changeQuantity: string
  selectedChangeUnitId: string
  changeUnitOptions: InventoryStockUnitOption[]
  stockUnitLabel: string
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (e: 'update:change-direction', value: InventoryStockAdjustmentDirection): void
  (e: 'update:change-quantity' | 'update:selected-change-unit-id', value: string): void
  (e: 'cancel' | 'save'): void
}>()

const { t } = useI18n()

const changeQuantityModel = computed<string>({
  get: () => props.changeQuantity,
  set: (value) => emit('update:change-quantity', value),
})

const selectedChangeUnitIdModel = computed<string>({
  get: () => props.selectedChangeUnitId,
  set: (value) => emit('update:selected-change-unit-id', value),
})
</script>

<template>
  <div v-if="props.open" class="space-y-3 rounded-lg border border-slate-200 bg-slate-50 p-3">
    <div class="flex gap-2">
      <UButton
        size="sm"
        color="neutral"
        icon="i-heroicons-plus"
        :variant="props.changeDirection === 'add' ? 'solid' : 'outline'"
        :label="t('inventory.stock_drawer.quantity_change.directions.add')"
        :disabled="props.isSavingQuantityChange"
        @click="emit('update:change-direction', 'add')"
      />
      <UButton
        size="sm"
        color="neutral"
        icon="i-heroicons-minus"
        :variant="props.changeDirection === 'remove' ? 'solid' : 'outline'"
        :label="t('inventory.stock_drawer.quantity_change.directions.remove')"
        :disabled="props.isSavingQuantityChange"
        @click="emit('update:change-direction', 'remove')"
      />
    </div>

    <div class="grid gap-3 sm:grid-cols-2">
      <div class="space-y-1">
        <label class="block text-sm font-medium text-slate-700">{{
          t('inventory.stock_drawer.quantity_change.quantity')
        }}</label>
        <input
          v-model="changeQuantityModel"
          type="text"
          inputmode="decimal"
          class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
          :disabled="props.isSavingQuantityChange"
          @keyup.enter="emit('save')"
        />
      </div>

      <div class="space-y-1">
        <label class="block text-sm font-medium text-slate-700">{{
          t('inventory.stock_drawer.quantity_change.unit')
        }}</label>
        <select
          v-model="selectedChangeUnitIdModel"
          class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
          :disabled="props.isSavingQuantityChange"
        >
          <option v-for="unitOption in props.changeUnitOptions" :key="unitOption.id" :value="String(unitOption.id)">
            {{ unitOption.label }}
          </option>
        </select>
      </div>

      <p class="text-xs text-slate-600 sm:col-span-2">
        {{ t('inventory.stock_drawer.quantity_change.converted_hint', { unit: props.stockUnitLabel }) }}
      </p>
    </div>

    <div class="flex justify-end gap-2">
      <UButton
        variant="ghost"
        color="neutral"
        :label="t('common.actions.cancel')"
        :disabled="props.isSavingQuantityChange"
        @click="emit('cancel')"
      />
      <UButton
        color="primary"
        :label="t('common.actions.save')"
        :loading="props.isSavingQuantityChange"
        :disabled="props.isSavingQuantityChange"
        @click="emit('save')"
      />
    </div>
  </div>
</template>
