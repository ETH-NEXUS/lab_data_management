<script setup lang="ts">
import { computed } from 'vue'
import type { Plate } from '~/types/lab'
import { getStatsSource } from '~/utils/statsSource'

/**
 * One line next to z' and SSMD: which data they are calculated from (raw, log10,
 * background-corrected or normalized), and for raw data where to find the
 * normalized ones. On the plate page they are under the %Activity heatmap
 * below, on the experiment page another label is chosen in "Select label".
 */
const props = defineProps<{
  plate: Plate
  label: string
  page: 'plate' | 'experiment'
}>()

const { t } = useI18n()

const text = computed(() => {
  const source = getStatsSource(props.plate, props.label)
  const params = { label: source.label, normalized: source.normalizedLabel ?? '' }
  const sentence = t(`plates.dynamic.stats.source.${source.kind}`, params)
  if (source.kind !== 'raw') return sentence

  const hint = source.normalizedLabel ? 'hint_normalized' : 'hint_not_normalized'
  return `${sentence} ${t(`plates.dynamic.stats.source.${hint}_${props.page}`, params)}`
})
</script>

<template>
  <p class="mt-2 text-sm text-slate-700">{{ text }}</p>
</template>
