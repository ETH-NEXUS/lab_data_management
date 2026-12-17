/**
 * Tests for the package text shown next to the quantity in the stock details panel,
 * e.g. "2 carton + 7/10" for 27 pieces of a material packed in cartons of 10.
 */

import { describe, expect, it } from 'vitest'

import type { InventoryMaterialUnitSummary } from '~/types/inventory'
import { buildInventoryStockPackagingLabel } from '~/utils/inventoryStockPackagingLabel'

const buildUnit = (name: string, isBaseUnit: boolean, baseUnitsPerUnit: string): InventoryMaterialUnitSummary => {
  return {
    id: 1,
    unit: { id: 1, name, label: name },
    is_base_unit: isBaseUnit,
    is_stock_unit: isBaseUnit,
    is_order_unit: !isBaseUnit,
    base_units_per_unit: baseUnitsPerUnit,
    display_name: `[${name}]`,
  }
}

const pieceUnit = buildUnit('piece', true, '1.000000')
const cartonUnit = buildUnit('carton', false, '10.000000')
const unitsWithCarton = [pieceUnit, cartonUnit]

describe('buildInventoryStockPackagingLabel', () => {
  it('shows full packages and the opened one', () => {
    expect(buildInventoryStockPackagingLabel('27.000000', pieceUnit, unitsWithCarton)).toBe('2 carton + 7/10')
  })

  it('shows only the opened package when less than one package is left', () => {
    expect(buildInventoryStockPackagingLabel('7.000000', pieceUnit, unitsWithCarton)).toBe('7/10 carton')
  })

  it('shows only full packages when no package is opened', () => {
    expect(buildInventoryStockPackagingLabel('20.000000', pieceUnit, unitsWithCarton)).toBe('2 carton')
  })

  it('returns nothing for a material without a package unit', () => {
    expect(buildInventoryStockPackagingLabel('27.000000', pieceUnit, [pieceUnit])).toBe('')
    expect(buildInventoryStockPackagingLabel('27.000000', pieceUnit, [])).toBe('')
  })

  it('returns nothing for an empty stock entry', () => {
    expect(buildInventoryStockPackagingLabel('0.000000', pieceUnit, unitsWithCarton)).toBe('')
  })

  it('returns nothing when the quantity is not a whole number', () => {
    expect(buildInventoryStockPackagingLabel('2.500000', pieceUnit, unitsWithCarton)).toBe('')
  })

  it('returns nothing when the stock entry is not counted in the base unit', () => {
    expect(buildInventoryStockPackagingLabel('3.000000', cartonUnit, unitsWithCarton)).toBe('')
  })
})
