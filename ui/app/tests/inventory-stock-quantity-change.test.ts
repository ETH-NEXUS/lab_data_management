/**
 * Tests for the "add / remove" form of "Adjust stock": what is sent to the
 * server, which input is refused, and which units the form offers.
 *
 * The conversion into the stock unit (2 cartons -> 20 boxes) is done by the
 * server and is tested there (api/app/tests/inventory/test_stock_adjustment.py).
 */

import { describe, expect, it } from 'vitest'

import type { InventoryMaterialDetail, InventoryStockListItem } from '~/types/inventory'
import { buildStockQuantityChangePayload } from '~/utils/inventoryStockQuantityChange'
import { buildInventoryStockUnitOptions } from '~/utils/inventoryStockUnitOptions'

describe('buildStockQuantityChangePayload', () => {
  it('sends the quantity as typed, with the entered unit, without converting it', () => {
    const result = buildStockQuantityChangePayload({ direction: 'add', quantityText: '2', unitIdText: '7' })

    expect(result).toEqual({ payload: { direction: 'add', quantity: '2', unit_id: 7 }, problem: null })
  })

  it('keeps the direction for a removal', () => {
    const result = buildStockQuantityChangePayload({ direction: 'remove', quantityText: '12', unitIdText: '5' })

    expect(result.payload).toEqual({ direction: 'remove', quantity: '12', unit_id: 5 })
  })

  it('trims spaces around the quantity', () => {
    const result = buildStockQuantityChangePayload({ direction: 'add', quantityText: ' 1.5 ', unitIdText: '6' })

    expect(result.payload?.quantity).toBe('1.5')
  })

  it('refuses a comma, because "1,000" could mean one thousand or one', () => {
    for (const quantityText of ['1,000', '1,5', '1,000.5']) {
      const result = buildStockQuantityChangePayload({ direction: 'add', quantityText, unitIdText: '6' })

      expect(result, quantityText).toEqual({ payload: null, problem: 'quantity_invalid' })
    }
  })

  it('refuses a quantity that is empty, zero, negative, not a number or too precise', () => {
    for (const quantityText of ['', '0', '0.0', '-1', 'abc', '1.2.3', '1e3', '0.1234567']) {
      const result = buildStockQuantityChangePayload({ direction: 'add', quantityText, unitIdText: '6' })

      expect(result, quantityText).toEqual({ payload: null, problem: 'quantity_invalid' })
    }
  })

  it('refuses a missing unit', () => {
    const result = buildStockQuantityChangePayload({ direction: 'add', quantityText: '1', unitIdText: '' })

    expect(result).toEqual({ payload: null, problem: 'unit_required' })
  })
})

describe('buildInventoryStockUnitOptions', () => {
  const pieceUnit = { id: 5, display_name: '', unit: { id: 1, name: 'piece', label: 'Piece' } }
  const boxUnit = { id: 6, display_name: 'box of 96', unit: { id: 2, name: 'box', label: 'Box' } }

  // Only the fields the function reads are filled in.
  const stock = { id: 14, stock_unit: boxUnit } as unknown as InventoryStockListItem
  const materialDetail = { id: 3, units: [pieceUnit, boxUnit] } as unknown as InventoryMaterialDetail

  it('offers every unit of the material, preferring the display name', () => {
    expect(buildInventoryStockUnitOptions(stock, materialDetail)).toEqual([
      { id: 5, label: 'Piece' },
      { id: 6, label: 'box of 96' },
    ])
  })

  it('offers only the stock unit while the material is not loaded', () => {
    expect(buildInventoryStockUnitOptions(stock, null)).toEqual([{ id: 6, label: 'box of 96' }])
  })

  it('offers nothing without a stock entry', () => {
    expect(buildInventoryStockUnitOptions(null, null)).toEqual([])
  })
})
