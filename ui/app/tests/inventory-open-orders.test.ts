/**
 * Tests for the "this material already has open orders" check in the order window:
 * which orders count as open, and in which order they are returned.
 */

import { describe, expect, it } from 'vitest'

import type { InventoryOrderListItem } from '~/types/inventory'
import { findOpenOrdersForMaterial } from '~/utils/inventoryOpenOrders'

// Only the fields the check reads are filled in.
const buildOrder = (id: number, materialId: number, status: string, orderDate: string): InventoryOrderListItem => {
  return {
    id,
    material: { id: materialId },
    status,
    order_date: orderDate,
  } as unknown as InventoryOrderListItem
}

const orders = [
  buildOrder(1, 3, 'ordered', '2026-11-01T00:00:00Z'),
  buildOrder(2, 3, 'tentative', '2026-12-01T00:00:00Z'),
  buildOrder(3, 3, 'product_arrived', '2026-12-05T00:00:00Z'),
  buildOrder(4, 8, 'ordered', '2026-12-06T00:00:00Z'),
]

const findIds = (materialId: number): number[] => {
  return findOpenOrdersForMaterial(orders, materialId).map((order) => order.id)
}

describe('findOpenOrdersForMaterial', () => {
  it('returns the ordered and tentative orders of the material, newest first', () => {
    expect(findIds(3)).toEqual([2, 1])
  })

  it('leaves out orders whose product has arrived', () => {
    expect(findIds(3)).not.toContain(3)
  })

  it('leaves out orders of other materials', () => {
    expect(findIds(8)).toEqual([4])
  })

  it('returns an empty list when the material has no open orders', () => {
    expect(findIds(99)).toEqual([])
    expect(findOpenOrdersForMaterial([], 3)).toEqual([])
  })

  it('does not change the order of the list it was given', () => {
    findIds(3)
    expect(orders.map((order) => order.id)).toEqual([1, 2, 3, 4])
  })
})
