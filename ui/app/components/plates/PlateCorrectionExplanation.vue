<script setup lang="ts">
import { computed } from 'vue'
import PlateCalculationExplanation from '~/components/plates/PlateCalculationExplanation.vue'
import type { Plate } from '~/types/lab'
import type { BackgroundCorrection } from '~/types/plateCalculations'
import { getCorrectionDataset, getLog10SourceLabel } from '~/utils/plateDatasets'

/**
 * How a background correction was calculated, as a general formula without the
 * numbers of the plate, e.g. for the correction `Lum1_bc_R_median` of `Lum1`.
 */
const props = defineProps<{
  plate: Plate
  correction: BackgroundCorrection
  timestampIndex: number
}>()

const { t } = useI18n()

const texts = computed(() => {
  const { source, referenceType, method } = props.correction
  const params = {
    source,
    reference: referenceType,
    method: t(`plates.background_correction.methods.${method}`),
  }
  // In log10 values, subtracting means dividing. A correction of a correction
  // (e.g. Lum1_log10_bc_R_median_bc_N_median) is of log10 values if the first one was.
  let firstSource = source
  let earlierCorrection = getCorrectionDataset(props.plate, firstSource)
  while (earlierCorrection) {
    firstSource = earlierCorrection.source
    earlierCorrection = getCorrectionDataset(props.plate, firstSource)
  }
  const isOfLog10 = getLog10SourceLabel(props.plate, firstSource) !== null
  return {
    title: t('plates.background_correction.heatmap_title', { label: props.correction.label }),
    formulas: [t('plates.background_correction.formula', params)],
    reading: t(
      isOfLog10 ? 'plates.background_correction.reading_log10' : 'plates.background_correction.reading',
      params,
    ),
  }
})
</script>

<template>
  <PlateCalculationExplanation
    :plate="props.plate"
    :label="props.correction.label"
    :timestamp-index="props.timestampIndex"
    v-bind="texts"
  />
</template>
