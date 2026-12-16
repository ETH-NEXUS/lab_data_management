/**
 * Tests for the place of the "Order" column in the "Low stock items" list:
 * it always comes right after the status column.
 */

import { describe, expect, it } from 'vitest'

import { placeOrderColumnAfterStatus } from '~/components/inventory/stock-table/inventory-stock-table.order-column'

describe('placeOrderColumnAfterStatus', () => {
  it('puts the order column right after the status column', () => {
    expect(placeOrderColumnAfterStatus(['productName', 'inventoryStatus'])).toEqual([
      'productName',
      'inventoryStatus',
      'orderMaterial',
    ])
  })

  it('keeps the columns after the status column behind the order column', () => {
    expect(placeOrderColumnAfterStatus(['location', 'inventoryStatus', 'productName'])).toEqual([
      'location',
      'inventoryStatus',
      'orderMaterial',
      'productName',
    ])
  })

  it('moves the order column back when it was saved somewhere else', () => {
    expect(placeOrderColumnAfterStatus(['orderMaterial', 'productName', 'inventoryStatus', 'location'])).toEqual([
      'productName',
      'inventoryStatus',
      'orderMaterial',
      'location',
    ])
  })

  it('does not change the column order array itself', () => {
    const columnOrder = ['productName', 'inventoryStatus']
    placeOrderColumnAfterStatus(columnOrder)
    expect(columnOrder).toEqual(['productName', 'inventoryStatus'])
  })
})
