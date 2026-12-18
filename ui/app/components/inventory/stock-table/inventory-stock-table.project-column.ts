import type { ColumnDef } from '@tanstack/vue-table'
import type { TableRow } from '~/components/tables/base-data-table.utils'
import type { InventoryStockListItem } from '~/types/inventory'
import { getStockProjectName } from '~/utils/inventoryStockProject'
import type { TranslateFn } from './inventory-stock-table.values'

/**
 * Creates the "Project" column of the stock table: the project one stock entry
 * is kept for. It is the project of the entry itself, not of the order it came from.
 *
 * Accepted data examples:
 * - `{ id: 14, project: { id: 4, name: 'Aceto' }, ... }`
 * - `{ id: 15, project: null, ... }`
 *
 * Shown value examples:
 * - `'Aceto'`
 * - `'—'` when the stock entry has no project
 */
export const createInventoryStockProjectColumn = (t: TranslateFn): ColumnDef<TableRow, unknown> => {
  return {
    // The backend sorts by the project name under this same id.
    id: 'project',
    accessorFn: (row) => {
      // No value (instead of the text '—') for an entry without a project,
      // so `sortUndefined` below can keep it last. The '—' is added in `cell`.
      return getStockProjectName(row as InventoryStockListItem) ?? undefined
    },
    cell: ({ getValue }) => {
      const projectName = getValue() as string | undefined
      return projectName ?? t('inventory.stock_table.values.none')
    },
    header: t('inventory.stock_table.columns.project'),
    enableSorting: true,
    // The table also sorts the loaded page itself. Entries without a project stay
    // at the end in both sort directions, the same as the backend does it.
    sortUndefined: 'last',
    enableColumnFilter: true,
    size: 170,
  }
}
