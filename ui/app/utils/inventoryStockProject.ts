import type { InventoryStockListItem } from '~/types/inventory'

/**
 * Returns the name of the project one stock entry is kept for, or `null` when it has none.
 *
 * This is the project of the stock entry itself, not the project of the order it came from.
 *
 * Accepted data examples:
 * - `{ project: { id: 4, name: '2026_snl_aceto_cloneorder' } }`
 * - `{ project: null }`
 *
 * Returned data examples:
 * - `'2026_snl_aceto_cloneorder'`
 * - `null`
 */
export const getStockProjectName = (stock: Pick<InventoryStockListItem, 'project'>): string | null => {
  const projectName = stock.project?.label || stock.project?.name || ''
  const trimmedProjectName = projectName.trim()

  return trimmedProjectName === '' ? null : trimmedProjectName
}
