<script setup lang="ts">
import { computed } from 'vue'
import { useProjectsQuery } from '~/composables/useProjectsQuery'
import { getErrorMessage } from '~/utils/errors'

/**
 * A project dropdown with a "No project" option, for the project of one stock entry.
 * Used in the stock details panel and in the check-in window.
 *
 * `modelValue` examples: `'4'` (project 4), `''` (no project).
 */
type Props = {
  modelValue: string
  disabled?: boolean
}

const props = withDefaults(defineProps<Props>(), {
  disabled: false,
})

const emit = defineEmits<{
  (e: 'update:modelValue', value: string): void
}>()

const { t } = useI18n()

// The same shared project list as the "Bind project" block of the orders and the usage form.
const projectsQuery = useProjectsQuery()

const projectOptions = computed(() => {
  const projects = [...(projectsQuery.data.value ?? [])]
  projects.sort((leftProject, rightProject) => leftProject.name.localeCompare(rightProject.name))
  return projects
})

const projectsErrorMessage = computed<string | null>(() => {
  const err = projectsQuery.error.value
  if (!err) return null
  return getErrorMessage(err)
})

const selectedProjectIdModel = computed<string>({
  get: () => props.modelValue,
  set: (value) => emit('update:modelValue', value),
})
</script>

<template>
  <div class="space-y-1">
    <select
      v-model="selectedProjectIdModel"
      data-testid="stock-project-select"
      class="w-full rounded-md border border-slate-200 bg-white px-3 py-2 text-sm text-slate-700 outline-none focus:border-blue-300 focus:ring-2 focus:ring-blue-300/50"
      :disabled="props.disabled || projectsQuery.isPending.value"
    >
      <option value="">
        {{
          projectsQuery.isPending.value
            ? t('inventory.stock_project.loading_projects')
            : t('inventory.stock_project.no_project')
        }}
      </option>
      <option v-for="project in projectOptions" :key="project.id" :value="String(project.id)">
        {{ project.name }}
      </option>
    </select>
    <p v-if="projectsErrorMessage" class="text-xs text-red-600">{{ projectsErrorMessage }}</p>
  </div>
</template>
