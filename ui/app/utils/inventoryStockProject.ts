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

/**
 * Turns the value of a project `<select>` into the project id the API expects.
 *
 * Input examples:
 * - `'4'`
 * - `''` (the "No project" option)
 *
 * Returned examples:
 * - `4`
 * - `null`
 */
export const parseProjectIdText = (projectIdText: string): number | null => {
  const trimmedText = projectIdText.trim()
  if (!/^\d+$/.test(trimmedText)) {
    return null
  }

  const projectId = Number.parseInt(trimmedText, 10)
  return projectId > 0 ? projectId : null
}

/**
 * Turns a project into the value of a project `<select>`.
 *
 * Accepted data examples:
 * - `{ id: 4, name: 'Aceto' }`
 * - `null`
 *
 * Returned examples:
 * - `'4'`
 * - `''` (the "No project" option)
 */
export const toProjectIdText = (project: { id: number } | null | undefined): string => {
  return project ? String(project.id) : ''
}
