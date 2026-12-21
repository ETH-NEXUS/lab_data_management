/**
 * Tests for the store that remembers sorting and page number of the stock table
 * per list, so they survive opening a stock item.
 */

import { createPinia, setActivePinia } from 'pinia'
import { beforeEach, describe, expect, it } from 'vitest'

import { useInventoryStockTableSessionStore } from '~/stores/inventory/InventoryStockTableSessionStore'

describe('inventory stock table session store', () => {
  beforeEach(() => {
    setActivePinia(createPinia())
  })

  it('has nothing remembered at the start', () => {
    const store = useInventoryStockTableSessionStore()

    expect(store.getSorting('all')).toBeNull()
    expect(store.getPageIndex('all')).toBe(0)
  })

  it('remembers the sorting of one list without touching the other lists', () => {
    const store = useInventoryStockTableSessionStore()

    store.setSorting('all', [{ id: 'productName', desc: false }])

    expect(store.getSorting('all')).toEqual([{ id: 'productName', desc: false }])
    expect(store.getSorting('expired')).toBeNull()
  })

  it('remembers a removed sorting as an empty list, not as "nothing remembered"', () => {
    const store = useInventoryStockTableSessionStore()

    store.setSorting('expired', [])

    expect(store.getSorting('expired')).toEqual([])
  })

  it('remembers the page of one list without touching the other lists', () => {
    const store = useInventoryStockTableSessionStore()

    store.setPageIndex('all', 2)

    expect(store.getPageIndex('all')).toBe(2)
    expect(store.getPageIndex('low_stock')).toBe(0)
  })

  it('keeps the values for a second user of the store, as after the page is built again', () => {
    useInventoryStockTableSessionStore().setPageIndex('all', 3)
    useInventoryStockTableSessionStore().setSorting('all', [{ id: 'quantity', desc: true }])

    const storeAfterRebuild = useInventoryStockTableSessionStore()

    expect(storeAfterRebuild.getPageIndex('all')).toBe(3)
    expect(storeAfterRebuild.getSorting('all')).toEqual([{ id: 'quantity', desc: true }])
  })
})
