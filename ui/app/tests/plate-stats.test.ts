/**
 * Tests for z' and SSMD of the controls of a plate, with the formulas of the R
 * report of the lab (api/app/statistics/single.qmd).
 */

import { describe, expect, it } from 'vitest'

import type { Plate } from '~/types/lab'
import { computeSSMD, computeZPrime } from '~/utils/plateStats'

const stats = (median: number, mad: number) => ({
  min: [0],
  max: [0],
  mean: [0],
  median: [median],
  std: [0],
  mad: [mad],
})

// Only the statistics of the plate are read: P median 0 (MAD 3), N median 10 (MAD 4)
const plate = {
  details: { stats: { Lum1: { P: stats(0, 3), N: stats(10, 4) } } },
} as unknown as Plate

describe('plate stats', () => {
  it('takes the SSMD as in the R report: distance of the medians / sqrt(MAD P² + MAD N²)', () => {
    // 10 / sqrt(3² + 4²) = 10 / 5
    expect(computeSSMD(plate, 'Lum1', 'P', 'N', 0)).toBe(2)
  })

  it("takes the z' as in the R report: 1 - 3 × (MAD P + MAD N) / distance of the medians", () => {
    // 1 - 3 × 7 / 10
    expect(computeZPrime(plate, 'Lum1', 'P', 'N', 0)).toBeCloseTo(-1.1)
  })
})
