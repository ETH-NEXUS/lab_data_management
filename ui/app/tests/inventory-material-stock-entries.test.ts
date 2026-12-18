/**
 * Tests for the list of stock entries of one material shown in the stock details panel:
 * which entries are shown and how their total is added up.
 */

import { describe, expect, it } from 'vitest'

import type { InventoryMaterialUnitSummary, InventoryStockListItem } from '~/types/inventory'
import { buildMaterialStockEntriesSummary, selectMaterialStockEntries } from '~/utils/inventoryMaterialStockEntries'

const buildUnit = (id: number, name: string, baseUnitsPerUnit: string): InventoryMaterialUnitSummary => {
  return {
    id,
    unit: { id, name, label: name },
    is_base_unit: baseUnitsPerUnit === '1.000000',
    is_stock_unit: true,
    is_order_unit: false,
    base_units_per_unit: baseUnitsPerUnit,
    display_name: `[${name}]`,
  }
}

const pieceUnit = buildUnit(1, 'piece', '1.000000')
const cartonUnit = buildUnit(2, 'carton', '100.000000')

type EntryOptions = {
  id: number
  quantity: string
  createdAt: string
  unit?: InventoryMaterialUnitSummary
  isArchived?: boolean
}

// Only the fields the selection and the total read are filled in.
const buildEntry = (options: EntryOptions): InventoryStockListItem => {
  const unit = options.unit ?? pieceUnit
  const quantityInBaseUnits = Number(options.quantity) * Number(unit.base_units_per_unit)

  return {
    id: options.id,
    stock_unit: unit,
    quantity: options.quantity,
    quantity_in_base_units: quantityInBaseUnits.toFixed(6),
    is_archived: options.isArchived ?? false,
    created_at: options.createdAt,
  } as unknown as InventoryStockListItem
}

const getIds = (entries: InventoryStockListItem[]): number[] => {
  return entries.map((entry) => entry.id)
}

describe('selectMaterialStockEntries', () => {
  it('shows all entries with a quantity above 0 and leaves the empty ones out', () => {
    // The data of the user report: two filled entries and two empty imported ones.
    const entries = [
      buildEntry({ id: 1051, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z' }),
      buildEntry({ id: 1052, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z' }),
      buildEntry({ id: 1259, quantity: '400.000000', createdAt: '2026-11-10T08:00:00Z' }),
      buildEntry({ id: 1299, quantity: '500.000000', createdAt: '2026-12-01T08:00:00Z' }),
    ]

    expect(getIds(selectMaterialStockEntries(entries))).toEqual([1299, 1259])
  })

  it('shows only the newest entry when all entries are empty', () => {
    const entries = [
      buildEntry({ id: 1, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z' }),
      buildEntry({ id: 3, quantity: '0.000000', createdAt: '2026-12-01T08:00:00Z' }),
      buildEntry({ id: 2, quantity: '0.000000', createdAt: '2026-11-01T08:00:00Z' }),
    ]

    expect(getIds(selectMaterialStockEntries(entries))).toEqual([3])
  })

  it('takes the larger id when empty entries were created at the same moment', () => {
    const entries = [
      buildEntry({ id: 1052, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z' }),
      buildEntry({ id: 1051, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z' }),
    ]

    expect(getIds(selectMaterialStockEntries(entries))).toEqual([1052])
  })

  it('leaves archived entries out, also when they are the only filled ones', () => {
    const entries = [
      buildEntry({ id: 1, quantity: '400.000000', createdAt: '2026-12-01T08:00:00Z', isArchived: true }),
      buildEntry({ id: 2, quantity: '0.000000', createdAt: '2026-11-01T08:00:00Z' }),
    ]

    expect(getIds(selectMaterialStockEntries(entries))).toEqual([2])
  })

  it('returns an empty list when the material has no entries', () => {
    expect(selectMaterialStockEntries([])).toEqual([])
  })

  it('does not change the order of the list it was given', () => {
    const entries = [
      buildEntry({ id: 1, quantity: '1.000000', createdAt: '2026-10-01T08:00:00Z' }),
      buildEntry({ id: 2, quantity: '1.000000', createdAt: '2026-12-01T08:00:00Z' }),
    ]

    selectMaterialStockEntries(entries)

    expect(getIds(entries)).toEqual([1, 2])
  })
})

describe('buildMaterialStockEntriesSummary', () => {
  it('adds up only the shown entries', () => {
    const summary = buildMaterialStockEntriesSummary([
      buildEntry({ id: 1051, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z' }),
      buildEntry({ id: 1259, quantity: '400.000000', createdAt: '2026-11-10T08:00:00Z' }),
      buildEntry({ id: 1299, quantity: '500.000000', createdAt: '2026-12-01T08:00:00Z' }),
    ])

    expect(getIds(summary.entries)).toEqual([1299, 1259])
    expect(summary.totalInBaseUnits).toBe('900')
    // Counted in the base unit: a second total would only repeat the first one.
    expect(summary.sharedStockUnit).toBeNull()
    expect(summary.totalInSharedStockUnit).toBeNull()
  })

  it('adds decimal quantities without rounding errors', () => {
    // As plain numbers 0.1 + 0.2 gives 0.30000000000000004.
    const summary = buildMaterialStockEntriesSummary([
      buildEntry({ id: 1, quantity: '0.100000', createdAt: '2026-11-01T08:00:00Z' }),
      buildEntry({ id: 2, quantity: '0.200000', createdAt: '2026-12-01T08:00:00Z' }),
    ])

    expect(summary.totalInBaseUnits).toBe('0.3')
  })

  it('adds entries of different units in base units and gives no second total', () => {
    const summary = buildMaterialStockEntriesSummary([
      buildEntry({ id: 1, quantity: '2.000000', createdAt: '2026-11-01T08:00:00Z', unit: cartonUnit }),
      buildEntry({ id: 2, quantity: '50.000000', createdAt: '2026-12-01T08:00:00Z', unit: pieceUnit }),
    ])

    expect(summary.totalInBaseUnits).toBe('250')
    expect(summary.sharedStockUnit).toBeNull()
    expect(summary.totalInSharedStockUnit).toBeNull()
  })

  it('also gives the total in the stock unit when all shown entries share one that is not the base unit', () => {
    const summary = buildMaterialStockEntriesSummary([
      buildEntry({ id: 1, quantity: '4.000000', createdAt: '2026-11-01T08:00:00Z', unit: cartonUnit }),
      buildEntry({ id: 2, quantity: '5.000000', createdAt: '2026-12-01T08:00:00Z', unit: cartonUnit }),
      // Empty and not shown, so its different unit does not matter.
      buildEntry({ id: 3, quantity: '0.000000', createdAt: '2026-10-01T08:00:00Z', unit: pieceUnit }),
    ])

    expect(summary.totalInBaseUnits).toBe('900')
    expect(summary.sharedStockUnit?.id).toBe(cartonUnit.id)
    expect(summary.totalInSharedStockUnit).toBe('9')
  })

  it('gives a total of 0 when only an empty entry is shown', () => {
    const summary = buildMaterialStockEntriesSummary([
      buildEntry({ id: 1, quantity: '0.000000', createdAt: '2026-11-01T08:00:00Z' }),
    ])

    expect(getIds(summary.entries)).toEqual([1])
    expect(summary.totalInBaseUnits).toBe('0')
  })

  it('counts a quantity that is not a number as nothing', () => {
    const brokenEntry = buildEntry({ id: 1, quantity: '5.000000', createdAt: '2026-11-01T08:00:00Z' })
    brokenEntry.quantity_in_base_units = 'abc'

    const summary = buildMaterialStockEntriesSummary([
      brokenEntry,
      buildEntry({ id: 2, quantity: '7.000000', createdAt: '2026-12-01T08:00:00Z' }),
    ])

    expect(summary.totalInBaseUnits).toBe('7')
  })

  it('returns no entries and a total of 0 for an empty list', () => {
    expect(buildMaterialStockEntriesSummary([])).toEqual({
      entries: [],
      totalInBaseUnits: '0',
      sharedStockUnit: null,
      totalInSharedStockUnit: null,
    })
  })
})
