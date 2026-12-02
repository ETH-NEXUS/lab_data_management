<script setup lang="ts">
import { computed } from 'vue'
import PlateStats from '~/components/plates/PlateStats.vue'
import type { Plate } from '~/types/lab'
import type { NormalizedDataset } from '~/types/plateCalculations'
import { computeSSMD, computeZPrime } from '~/utils/plateStats'

/**
 * z' and SSMD under the heatmap of a %Inhibition or %Activity, with the controls
 * of this normalization (not the ones chosen above for the main heatmap). Both
 * are the same for the %Inhibition, the %Activity and the log10 values, since
 * these differ only by a linear scale; the Statistical analysis report
 * calculates them on the log10 values too.
 */
const props = defineProps<{
  plate: Plate
  dataset: NormalizedDataset
  timestampIndex: number
}>()

const { t } = useI18n()

const zPrime = computed(() =>
  computeZPrime(
    props.plate,
    props.dataset.label,
    props.dataset.positiveType,
    props.dataset.negativeType,
    props.timestampIndex,
  ),
)

const ssmd = computed(() =>
  computeSSMD(
    props.plate,
    props.dataset.label,
    props.dataset.positiveType,
    props.dataset.negativeType,
    props.timestampIndex,
  ),
)
</script>

<template>
  <div v-if="zPrime !== null && ssmd !== null">
    <PlateStats :z-prime="zPrime" :ssmd="ssmd" />
    <p class="mt-2 text-sm text-slate-700">
      {{
        t('plates.dynamic.stats.source.normalization_card', {
          negative: props.dataset.negativeType,
          positive: props.dataset.positiveType,
        })
      }}
    </p>
  </div>
</template>
