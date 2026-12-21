<script setup lang="ts">
import { computed } from 'vue'
import type { InventoryMaterialListItem } from '~/types/inventory'
import { buildInventoryMaterialOptionLabel } from '~/utils/inventoryMaterialOptionLabel'

/**
 * The "Material" field of the add-item window: a dropdown the user can type into
 * to search the materials by name, vendor or catalog number.
 * A typed text also gets a "Create ..." entry, for a material that is not in the list yet.
 *
 * Props example:
 * - `modelValue = '12'` (the selected material id as text, `''` when nothing is selected)
 * - `materials = [{ id: 12, product_name: 'Filter tips 200ul', vendor: { id: 2, name: 'Tecan', label: 'Tecan' }, ... }]`
 */
type Props = {
  modelValue: string
  materials: InventoryMaterialListItem[]
  isItemTypeSelected: boolean
  isLoading: boolean
  errorMessage: string | null
}

type MaterialOption = {
  // Material id as text, e.g. '12'. The form keeps ids as text.
  value: string
  // E.g. 'Filter tips 200ul — Tecan · 30038609'.
  label: string
}

const props = defineProps<Props>()

const emit = defineEmits<{
  // 'update:modelValue': the selected material id as text, e.g. '12'.
  // 'create-material': the user chose "Create ..." for the text they typed, e.g. 'Filter tips 200ul'.
  (e: 'update:modelValue' | 'create-material', value: string): void
}>()

const materialOptions = computed<MaterialOption[]>(() => {
  return props.materials.map((material) => {
    return {
      value: String(material.id),
      label: buildInventoryMaterialOptionLabel(material),
    }
  })
})

// The dropdown component expects "nothing selected" as undefined, the form keeps it as ''.
const selectedValue = computed<string | undefined>(() => {
  return props.modelValue === '' ? undefined : props.modelValue
})

const updateSelectedValue = (nextValue: string | null | undefined): void => {
  emit('update:modelValue', nextValue ?? '')
}

const isDisabled = computed<boolean>(() => {
  return props.isLoading || !props.isItemTypeSelected
})

const placeholder = computed<string>(() => {
  if (!props.isItemTypeSelected) {
    return 'Select item type first'
  }
  if (props.isLoading) {
    return 'Loading materials...'
  }
  if (props.errorMessage) {
    return 'Failed to load materials'
  }
  if (props.materials.length === 0) {
    return 'No materials yet: type a name to create one'
  }
  return 'Type to search, select or create a material'
})

// Same look as the plain select fields next to it in the form.
const fieldUi = {
  base: 'w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700',
  content: 'bg-white shadow-md ring ring-slate-200',
}
</script>

<template>
  <div class="space-y-1">
    <label class="block text-sm font-medium text-slate-700">Material *</label>
    <UInputMenu
      :model-value="selectedValue"
      :items="materialOptions"
      value-key="value"
      label-key="label"
      variant="none"
      class="w-full"
      :ui="fieldUi"
      :disabled="isDisabled"
      :placeholder="placeholder"
      clear
      create-item="always"
      @update:model-value="updateSelectedValue"
      @create="(typedName) => emit('create-material', typedName)"
    >
      <template #empty>No material matches this text.</template>
      <template #create-item-label="{ item }">Create new material "{{ item }}"</template>
    </UInputMenu>
    <p v-if="props.errorMessage" class="text-xs text-red-600">
      {{ props.errorMessage }}
    </p>
  </div>
</template>
