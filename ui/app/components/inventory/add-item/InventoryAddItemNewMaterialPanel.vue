<script setup lang="ts">
import type { NewMaterialDraft } from './inventoryNewMaterial.utils'

/**
 * Small panel under the "Material" field for creating a material that is not in the list yet.
 *
 * Props example:
 * - `draft = { name: 'Filter tips 200ul', unitId: '5', storageTemperature: '' }`
 * - `unitOptions = [{ id: 5, label: 'Box' }, { id: 7, label: 'Piece' }]`
 * - `validationMessages = ['Unit is required.']`
 */
type Props = {
  draft: NewMaterialDraft
  unitOptions: Array<{ id: number; label: string }>
  // Reagents also need a storage temperature.
  isReagent: boolean
  validationMessages: string[]
  isCreating: boolean
  isCreateDisabled: boolean
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (e: 'update:draft', draft: NewMaterialDraft): void
  (e: 'create' | 'cancel'): void
}>()

// The draft belongs to the parent, so a changed field is sent up as a new draft object.
const updateDraftField = (fieldName: keyof NewMaterialDraft, event: Event): void => {
  const fieldElement = event.target as HTMLInputElement | HTMLSelectElement
  emit('update:draft', { ...props.draft, [fieldName]: fieldElement.value })
}
</script>

<template>
  <div class="space-y-3 rounded-lg border border-blue-200 bg-blue-50 p-3 sm:col-span-2">
    <div class="space-y-1">
      <p class="text-sm font-medium text-slate-700">New material</p>
      <p class="text-xs text-slate-500">
        The material is created right away and selected below. Vendor, catalog number and other details can be added
        under "Additional material details" afterwards.
      </p>
    </div>

    <div class="grid gap-3 sm:grid-cols-2">
      <div class="space-y-1">
        <label class="block text-sm font-medium text-slate-700">Name *</label>
        <input
          :value="props.draft.name"
          type="text"
          class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700"
          @input="updateDraftField('name', $event)"
        />
      </div>

      <div class="space-y-1">
        <label class="block text-sm font-medium text-slate-700">Unit *</label>
        <select
          :value="props.draft.unitId"
          class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700"
          @change="updateDraftField('unitId', $event)"
        >
          <option value="">{{ props.unitOptions.length > 0 ? 'Select unit' : 'No units available' }}</option>
          <option v-for="unitOption in props.unitOptions" :key="unitOption.id" :value="String(unitOption.id)">
            {{ unitOption.label }}
          </option>
        </select>
        <p class="text-xs text-slate-500">
          How this material is counted, e.g. box or piece. Packaging units can be added later in the admin.
        </p>
      </div>

      <div v-if="props.isReagent" class="space-y-1">
        <label class="block text-sm font-medium text-slate-700">Storage temperature *</label>
        <select
          :value="props.draft.storageTemperature"
          class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700"
          @change="updateDraftField('storageTemperature', $event)"
        >
          <option value="">Select storage temperature</option>
          <option value="4°C">4°C</option>
          <option value="RT">RT</option>
          <option value="-20°C">-20°C</option>
          <option value="-80°C">-80°C</option>
          <option value="LN">LN</option>
        </select>
      </div>
    </div>

    <ul v-if="props.validationMessages.length > 0" class="list-disc space-y-0.5 pl-5 text-xs text-slate-600">
      <li v-for="validationMessage in props.validationMessages" :key="validationMessage">
        {{ validationMessage }}
      </li>
    </ul>

    <div class="flex justify-end gap-2">
      <UButton color="neutral" variant="ghost" label="Cancel" :disabled="props.isCreating" @click="emit('cancel')" />
      <UButton
        color="primary"
        icon="i-heroicons-plus"
        label="Create material"
        :loading="props.isCreating"
        :disabled="props.isCreateDisabled"
        @click="emit('create')"
      />
    </div>
  </div>
</template>
