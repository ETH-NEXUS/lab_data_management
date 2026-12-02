/**
 * Tests for naming which data z' and SSMD are calculated from (raw, log10,
 * background-corrected, normalized), and where the normalized ones are.
 */

import { describe, expect, it } from 'vitest'

import type { Plate } from '~/types/lab'
import { getStatsSource } from '~/utils/statsSource'

const stats = { min: [0], max: [0], mean: [0], median: [0], std: [0], mad: [0] }

// Only the plate details are read; the well types N and P of Lum1 name the normalization
const plateWithLabels = (labels: string[]): Plate =>
  ({
    details: {
      measurement_labels: labels,
      measurement_timestamps: {},
      stats: { Lum1: { N: stats, P: stats, R: stats } },
      overall_stats: {},
    },
  }) as unknown as Plate

describe('getStatsSource', () => {
  const plate = plateWithLabels(['Lum1', 'Lum1_log10', 'Lum1_bc_R_median', 'Lum1_inhibition_N_P', 'Lum1_activity_N_P'])

  it('names raw data and the %Activity calculated from it', () => {
    expect(getStatsSource(plate, 'Lum1')).toEqual({ kind: 'raw', label: 'Lum1', normalizedLabel: 'Lum1_activity_N_P' })
  })

  it('names raw data without a normalization', () => {
    expect(getStatsSource(plateWithLabels(['Lum1']), 'Lum1').normalizedLabel).toBeNull()
  })

  it('names calculated values', () => {
    expect(getStatsSource(plate, 'Lum1_log10').kind).toBe('log10')
    expect(getStatsSource(plate, 'Lum1_bc_R_median').kind).toBe('correction')
    expect(getStatsSource(plate, 'Lum1_inhibition_N_P').kind).toBe('normalized')
    expect(getStatsSource(plate, 'Lum1_activity_N_P').kind).toBe('normalized')
  })
})
