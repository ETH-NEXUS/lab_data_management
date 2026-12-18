<script setup lang="ts">
import InventoryStockProjectSelect from '~/components/inventory/stock-project/InventoryStockProjectSelect.vue'

/**
 * The "Project" form of the stock details panel: choose, change or remove
 * the project one stock entry is kept for.
 */
type Props = {
  open: boolean
  isSavingProject: boolean
  // Example: `'4'` (project 4), `''` (no project).
  selectedProjectId: string
  isProjectSaveDisabled: boolean
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (e: 'update:selected-project-id', value: string): void
  (e: 'cancel' | 'save'): void
}>()

const { t } = useI18n()
</script>

<template>
  <div v-if="props.open" class="space-y-3 rounded-lg border border-slate-200 bg-slate-50 p-3">
    <div class="space-y-1">
      <label class="block text-sm font-medium text-slate-700">{{ t('inventory.stock_drawer.fields.project') }}</label>
      <InventoryStockProjectSelect
        :model-value="props.selectedProjectId"
        :disabled="props.isSavingProject"
        @update:model-value="emit('update:selected-project-id', $event)"
      />
      <p class="text-xs text-slate-500">{{ t('inventory.stock_project.entry_hint') }}</p>
    </div>

    <div class="flex justify-end gap-2">
      <UButton
        variant="ghost"
        color="neutral"
        :label="t('common.actions.cancel')"
        :disabled="props.isSavingProject"
        @click="emit('cancel')"
      />
      <UButton
        color="primary"
        :label="t('common.actions.save')"
        :loading="props.isSavingProject"
        :disabled="props.isProjectSaveDisabled"
        @click="emit('save')"
      />
    </div>
  </div>
</template>
