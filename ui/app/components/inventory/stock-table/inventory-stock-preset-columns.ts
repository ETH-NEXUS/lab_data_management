import type { ColumnOrderState, SortingState, VisibilityState } from '@tanstack/vue-table'
import type { InventoryStockPreset } from '~/types/inventory'

/**
 * A filtered stock list ("Expired items", "Low stock items") shows the property
 * it is filtered by as the second column, so the reason a row is in the list is
 * visible without scrolling.
 *
 * This is applied on top of the user's saved column order and visibility and is
 * never saved, so the "All items" list keeps the user's own layout.
 */

// The column that is always first when the user has no saved column order.
const DEFAULT_FIRST_COLUMN_ID = 'productName'

/**
 * Returns the column that shows the property one preset is filtered by.
 *
 * Returned examples:
 * - `'expiryDate'` for `'expired'`
 * - `'inventoryStatus'` for `'low_stock'` and `'favorite_low_stock'`
 * - `'archivedAt'` for `'archived'`
 * - `null` for `'all'` and `'favorite'` (nothing is moved)
 */
export const getPresetPropertyColumnId = (preset: InventoryStockPreset): string | null => {
  if (preset === 'expired') {
    return 'expiryDate'
  }

  if (preset === 'low_stock' || preset === 'favorite_low_stock') {
    return 'inventoryStatus'
  }

  // This column only exists in the archived list (see inventory-stock-table.archived-column.ts).
  if (preset === 'archived') {
    return 'archivedAt'
  }

  // Every row in the favorite list is a favorite, so a "Favorite: Yes" column
  // would add nothing. The star in the product name already shows it.
  return null
}

/**
 * Returns the sorting a list starts with: a filtered list is sorted by the
 * property it is filtered by, so the sort arrow sits on its second column.
 *
 * Descending puts the most urgent rows first in every filtered list:
 * - expired: most recently expired first (same as the dashboard tile)
 * - low_stock: "Out of stock" before "Low stock"
 * - archived: last archived first
 *
 * Returned examples:
 * - `[{ id: 'expiryDate', desc: true }]` for `'expired'`
 * - `[]` for `'all'` and `'favorite'` (the backend default, newest first, applies)
 */
export const getDefaultSortingForPreset = (preset: InventoryStockPreset): SortingState => {
  const propertyColumnId = getPresetPropertyColumnId(preset)

  if (propertyColumnId === null) {
    return []
  }

  return [{ id: propertyColumnId, desc: true }]
}

const isColumnHidden = (columnId: string, columnVisibility: VisibilityState): boolean => {
  return columnVisibility[columnId] === false
}

/**
 * Builds the column order shown in the table for one preset.
 *
 * Input examples:
 * - `preset = 'expired'`, `savedColumnOrder = []`
 * - `preset = 'expired'`, `savedColumnOrder = ['location', 'productName', 'expiryDate']`
 *
 * Returned examples:
 * - `['productName', 'expiryDate']` (the table adds all other columns after these, in their default order)
 * - `['location', 'expiryDate', 'productName']`
 */
export const getColumnOrderForPreset = (
  preset: InventoryStockPreset,
  savedColumnOrder: ColumnOrderState,
  savedColumnVisibility: VisibilityState,
): ColumnOrderState => {
  const propertyColumnId = getPresetPropertyColumnId(preset)

  if (propertyColumnId === null) {
    return savedColumnOrder
  }

  const otherColumnIds = savedColumnOrder.filter((columnId) => columnId !== propertyColumnId)

  if (otherColumnIds.length === 0) {
    return [DEFAULT_FIRST_COLUMN_ID, propertyColumnId]
  }

  // "Second" means second among the columns the user actually sees,
  // so hidden columns at the start of the saved order are skipped.
  let firstVisibleIndex = 0
  for (let index = 0; index < otherColumnIds.length; index += 1) {
    const columnId = otherColumnIds[index] as string
    if (!isColumnHidden(columnId, savedColumnVisibility)) {
      firstVisibleIndex = index
      break
    }
  }

  const columnsUpToFirstVisible = otherColumnIds.slice(0, firstVisibleIndex + 1)
  const columnsAfterFirstVisible = otherColumnIds.slice(firstVisibleIndex + 1)

  return [...columnsUpToFirstVisible, propertyColumnId, ...columnsAfterFirstVisible]
}

/**
 * Builds the column visibility shown in the table for one preset:
 * the saved visibility, with the preset's property column always visible.
 *
 * Input example:
 * - `preset = 'expired'`, `savedColumnVisibility = { expiryDate: false, notes: false }`
 *
 * Returned example:
 * - `{ expiryDate: true, notes: false }`
 */
export const getColumnVisibilityForPreset = (
  preset: InventoryStockPreset,
  savedColumnVisibility: VisibilityState,
): VisibilityState => {
  const propertyColumnId = getPresetPropertyColumnId(preset)

  if (propertyColumnId === null) {
    return savedColumnVisibility
  }

  return { ...savedColumnVisibility, [propertyColumnId]: true }
}

/**
 * Prepares a visibility change made in a preset list for saving.
 *
 * The table reports the whole visibility state on every change, including the
 * property column this preset forces to be visible. That forced value must not
 * be saved, so it is replaced with what the user had saved before.
 *
 * Input example:
 * - `preset = 'expired'`
 * - `nextColumnVisibility = { expiryDate: true, notes: true }` (user just showed "notes")
 * - `savedColumnVisibility = { expiryDate: false, notes: false }`
 *
 * Returned example:
 * - `{ expiryDate: false, notes: true }`
 */
export const getColumnVisibilityToSave = (
  preset: InventoryStockPreset,
  nextColumnVisibility: VisibilityState,
  savedColumnVisibility: VisibilityState,
): VisibilityState => {
  const propertyColumnId = getPresetPropertyColumnId(preset)

  if (propertyColumnId === null) {
    return nextColumnVisibility
  }

  const columnVisibilityToSave: VisibilityState = {}

  for (const [columnId, isVisible] of Object.entries(nextColumnVisibility)) {
    if (columnId !== propertyColumnId) {
      columnVisibilityToSave[columnId] = isVisible
    }
  }

  // When the user never saved a value for the property column, it stays out of the saved state.
  const savedValue = savedColumnVisibility[propertyColumnId]
  if (savedValue !== undefined) {
    columnVisibilityToSave[propertyColumnId] = savedValue
  }

  return columnVisibilityToSave
}
