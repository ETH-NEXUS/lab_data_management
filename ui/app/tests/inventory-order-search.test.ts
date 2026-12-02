/**
 * Tests for the search above the inventory orders table: which order fields
 * are searched, and what an empty or unmatched search text returns.
 */

import { describe, expect, it } from 'vitest'

import type { InventoryOrderListItem } from '~/types/inventory'
import { filterInventoryOrders } from '~/utils/inventoryOrderSearch'

// Only the fields the search reads are filled in.
// Every field holds a different word, so each test can only pass through its own field.
const taqOrder = {
  id: 15,
  material: { id: 1, label: 'Taq Polymerase (Qiagen)', product_name: 'HotStarTaq' },
  notes: 'Urgent, keep frozen',
  project: { id: 1, label: 'MAL-01', name: 'Malaria screen' },
  who_ordered: { id: 1, label: 'A. Smith', full_name: 'Anna Schmidt', username: 'aschm' },
} as unknown as InventoryOrderListItem

// An order with nothing optional filled in.
const tipsOrder = {
  id: 115,
  material: { id: 2, label: 'Filter tips 200 ul', product_name: 'Filter tips 200 ul' },
  notes: null,
  project: null,
  who_ordered: null,
} as unknown as InventoryOrderListItem

const orders = [taqOrder, tipsOrder]

const findIds = (searchText: string): number[] => filterInventoryOrders(orders, searchText).map((order) => order.id)

describe('filterInventoryOrders', () => {
  it('keeps every order when the search text is empty or only spaces', () => {
    expect(findIds('')).toEqual([15, 115])
    expect(findIds('   ')).toEqual([15, 115])
  })

  it('finds an order by product label and by product name, ignoring case', () => {
    expect(findIds('qiagen')).toEqual([15])
    expect(findIds('HOTSTARTAQ')).toEqual([15])
    expect(findIds('FILTER TIPS')).toEqual([115])
  })

  it('finds an order by its number, with or without "#"', () => {
    expect(findIds('115')).toEqual([115])
    expect(findIds('#115')).toEqual([115])
  })

  it('matches a part of the order number too: "15" finds orders 15 and 115', () => {
    expect(findIds('15')).toEqual([15, 115])
    expect(findIds('#15')).toEqual([15])
  })

  it('finds an order by notes', () => {
    expect(findIds('frozen')).toEqual([15])
  })

  it('finds an order by project label and by project name', () => {
    expect(findIds('mal-01')).toEqual([15])
    expect(findIds('malaria')).toEqual([15])
  })

  it('finds an order by the label, full name, and username of who ordered it', () => {
    expect(findIds('smith')).toEqual([15])
    expect(findIds('schmidt')).toEqual([15])
    expect(findIds('aschm')).toEqual([15])
  })

  it('ignores spaces around the search text', () => {
    expect(findIds('  tips ')).toEqual([115])
  })

  it('returns no orders when nothing matches, also for orders with empty fields', () => {
    expect(findIds('centrifuge')).toEqual([])
    expect(findIds('null')).toEqual([])
  })
})
