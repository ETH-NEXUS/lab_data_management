/**
 * Tests for sorting the orders table by a clicked column header.
 */

import { describe, expect, it } from 'vitest'

import type { InventoryOrderListItem } from '~/types/inventory'
import { getNextInventoryOrderSort, sortInventoryOrders, type InventoryOrderSort } from '~/utils/inventoryOrderSort'

// Only the fields the sorting reads are filled in.
const buildOrder = (
  id: number,
  productName: string,
  orderDate: string,
  amount: string,
  projectName: string | null,
): InventoryOrderListItem => {
  return {
    id,
    material: { id, label: productName },
    order_unit: { display_name: 'box' },
    order_date: orderDate,
    amount,
    status: 'ordered',
    status_label: 'Ordered',
    who_ordered: null,
    project: projectName === null ? null : { name: projectName },
  } as unknown as InventoryOrderListItem
}

const orders = [
  buildOrder(1, '300ul tips', '2026-11-01T00:00:00Z', '10.000000', 'Beta'),
  buildOrder(2, '30ul tips', '2026-12-01T00:00:00Z', '2.000000', null),
  buildOrder(3, 'Falcon tubes', '2026-10-01T00:00:00Z', '2.000000', 'alpha'),
]

const sortIds = (sort: InventoryOrderSort): number[] => {
  return sortInventoryOrders(orders, sort).map((order) => order.id)
}

describe('sortInventoryOrders', () => {
  it('sorts by date in both directions', () => {
    expect(sortIds({ column: 'date', direction: 'desc' })).toEqual([2, 1, 3])
    expect(sortIds({ column: 'date', direction: 'asc' })).toEqual([3, 1, 2])
  })

  it('sorts the amount as a number, not as text', () => {
    // As text '10.000000' would come before '2.000000'. Equal amounts: newest order first.
    expect(sortIds({ column: 'amount', direction: 'asc' })).toEqual([3, 2, 1])
  })

  it('sorts product names with numbers inside them naturally', () => {
    expect(sortIds({ column: 'product', direction: 'asc' })).toEqual([2, 1, 3])
  })

  it('ignores letter case and keeps empty cells last in both directions', () => {
    expect(sortIds({ column: 'project', direction: 'asc' })).toEqual([3, 1, 2])
    expect(sortIds({ column: 'project', direction: 'desc' })).toEqual([1, 3, 2])
  })

  it('sorts by order number', () => {
    expect(sortIds({ column: 'orderNumber', direction: 'asc' })).toEqual([1, 2, 3])
  })

  it('does not change the given list', () => {
    sortIds({ column: 'orderNumber', direction: 'desc' })
    expect(orders.map((order) => order.id)).toEqual([1, 2, 3])
  })
})

describe('getNextInventoryOrderSort', () => {
  it('flips the direction when the same column is clicked again', () => {
    expect(getNextInventoryOrderSort({ column: 'date', direction: 'desc' }, 'date')).toEqual({
      column: 'date',
      direction: 'asc',
    })
  })

  it('starts ascending when another column is clicked', () => {
    expect(getNextInventoryOrderSort({ column: 'date', direction: 'desc' }, 'product')).toEqual({
      column: 'product',
      direction: 'asc',
    })
  })
})
