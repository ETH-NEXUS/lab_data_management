import { defineStore } from 'pinia'
import { ref } from 'vue'
import type { SortingState } from '@tanstack/vue-table'
import type { InventoryStockPreset } from '~/types/inventory'

/**
 * Remembers the sorting and the page number of the stock table, separately for every list
 * ("All", "Favorites", "Low stock", ...).
 *
 * Why it exists: opening a stock item changes the address of the page, and the page is
 * then built again. Values kept inside the page would be lost at that moment.
 *
 * Nothing here is saved to the backend: the values live until the browser tab is reloaded.
 *
 * Stored data example:
 * - sorting: `{ all: [{ id: 'productName', desc: false }], expired: [{ id: 'expiryDate', desc: true }] }`
 * - page index: `{ all: 2 }` (the third page of "All", pages are counted from 0)
 */
export const useInventoryStockTableSessionStore = defineStore('inventoryStockTableSessionStore', () => {
  const sortingByPreset = ref<Partial<Record<InventoryStockPreset, SortingState>>>({})
  const pageIndexByPreset = ref<Partial<Record<InventoryStockPreset, number>>>({})

  /**
   * Returned examples:
   * - `[{ id: 'productName', desc: false }]` when the user sorted this list
   * - `[]` when the user removed the sorting of this list
   * - `null` when nothing is remembered, so the default sorting of the list applies
   */
  const getSorting = (preset: InventoryStockPreset): SortingState | null => {
    return sortingByPreset.value[preset] ?? null
  }

  const setSorting = (preset: InventoryStockPreset, sorting: SortingState): void => {
    sortingByPreset.value[preset] = sorting
  }

  // Returns 0 (the first page) when nothing is remembered for this list.
  const getPageIndex = (preset: InventoryStockPreset): number => {
    return pageIndexByPreset.value[preset] ?? 0
  }

  const setPageIndex = (preset: InventoryStockPreset, pageIndex: number): void => {
    pageIndexByPreset.value[preset] = pageIndex
  }

  return {
    getSorting,
    setSorting,
    getPageIndex,
    setPageIndex,
  }
})
