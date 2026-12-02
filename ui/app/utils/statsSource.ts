import type { Plate } from '~/types/lab'
import { getCorrectionDataset, getLog10SourceLabel, getNormalizedDataset } from '~/utils/plateDatasets'

/**
 * Which data z' and SSMD of a measurement are calculated from, so the page can
 * say it next to them: the raw data, log10 values, background-corrected values
 * or normalized values (%Inhibition, %Activity). For raw data, also the
 * %Activity calculated from it on the plate page, where the normalized z' and
 * SSMD are shown (as in the Statistical analysis report).
 *
 * Data example:
 * - `{ kind: 'raw', label: 'Lum1', normalizedLabel: 'Lum1_activity_N_P' }`
 * - `{ kind: 'normalized', label: 'Lum1_activity_N_P', normalizedLabel: null }`
 */
export type StatsSource = {
  kind: 'raw' | 'log10' | 'correction' | 'normalized'
  label: string
  normalizedLabel: string | null
}

/**
 * The first %Activity of the plate calculated from this measurement, or null.
 *
 * Example: `'Lum1'` -> `'Lum1_activity_N_P'` (if Lum1 was normalized with N and P)
 */
export const findActivityOf = (plate: Plate, label: string): string | null => {
  for (const otherLabel of plate.details.measurement_labels ?? []) {
    const dataset = getNormalizedDataset(plate, otherLabel)
    if (dataset && dataset.kind === 'activity' && dataset.source === label) return otherLabel
  }
  return null
}

export const getStatsSource = (plate: Plate, label: string): StatsSource => {
  if (getNormalizedDataset(plate, label)) return { kind: 'normalized', label, normalizedLabel: null }
  if (getLog10SourceLabel(plate, label)) return { kind: 'log10', label, normalizedLabel: null }
  if (getCorrectionDataset(plate, label)) return { kind: 'correction', label, normalizedLabel: null }
  return { kind: 'raw', label, normalizedLabel: findActivityOf(plate, label) }
}
