<script setup lang="ts">
type Props = {
  isFavorite: boolean
  isArchivedView: boolean
  isEditingStock: boolean
  isMovingStock: boolean
  isEditingProject: boolean
  isRecordingUsage: boolean
  isTogglingFavorite: boolean
  isArchivingStock: boolean
  isRestoringStock: boolean
}

const props = defineProps<Props>()

const emit = defineEmits<{
  (
    e:
      | 'adjust-stock'
      | 'move-item'
      | 'set-project'
      | 'record-usage'
      | 'order-item'
      | 'toggle-favorite'
      | 'archive-item'
      | 'restore-item',
  ): void
}>()

const { t } = useI18n()
</script>

<template>
  <div class="flex flex-col gap-3 sm:flex-row sm:flex-wrap sm:items-center sm:justify-between">
    <p class="text-xs font-semibold tracking-[0.12em] text-slate-500 uppercase">
      {{ t('inventory.page.section_labels.quick_actions') }}
    </p>
    <div class="flex flex-wrap items-center gap-2">
      <UButton
        color="primary"
        size="xs"
        :label="t('inventory.stock_drawer.actions.adjust_stock')"
        :disabled="props.isEditingStock"
        @click="emit('adjust-stock')"
      />
      <UButton
        color="neutral"
        variant="soft"
        size="xs"
        :label="t('inventory.stock_drawer.actions.move_item')"
        :disabled="props.isMovingStock"
        @click="emit('move-item')"
      />
      <!-- The server does not change archived entries, so the project cannot be set on them. -->
      <UButton
        v-if="!props.isArchivedView"
        color="neutral"
        variant="soft"
        size="xs"
        :label="t('inventory.stock_drawer.actions.set_project')"
        :disabled="props.isEditingProject"
        @click="emit('set-project')"
      />
      <UButton
        color="neutral"
        variant="soft"
        size="xs"
        label="Record usage"
        :disabled="props.isRecordingUsage"
        @click="emit('record-usage')"
      />
      <!-- An archived item is no longer in use, so it is not offered for ordering. -->
      <UButton
        v-if="!props.isArchivedView"
        color="neutral"
        variant="soft"
        size="xs"
        :label="t('inventory.stock_drawer.actions.order')"
        @click="emit('order-item')"
      />
      <UButton
        color="warning"
        variant="soft"
        size="xs"
        :label="props.isFavorite ? 'Unfavorite item' : 'Favorite item'"
        :disabled="props.isTogglingFavorite"
        :loading="props.isTogglingFavorite"
        @click="emit('toggle-favorite')"
      />
      <UButton
        :color="props.isArchivedView ? 'primary' : 'neutral'"
        variant="soft"
        size="xs"
        :label="props.isArchivedView ? 'Restore item' : 'Archive item'"
        :disabled="props.isArchivedView ? props.isRestoringStock : props.isArchivingStock"
        :loading="props.isArchivedView ? props.isRestoringStock : props.isArchivingStock"
        @click="props.isArchivedView ? emit('restore-item') : emit('archive-item')"
      />
    </div>
  </div>
</template>
