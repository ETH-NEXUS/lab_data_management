import type { ColumnDef } from '@tanstack/vue-table'
import type { TableRow } from '~/components/tables/base-data-table.utils'
import type { InventoryStockListItem } from '~/types/inventory'
import { formatDateTime } from '~/utils/dateTime'
import type { TranslateFn } from './inventory-stock-table.values'

/**
 * Creates the "Archived on" column of the stock table.
 *
 * It is only added in the archived list: everywhere else no row is archived,
 * so the column would be empty in every row.
 *
 * Accepted data example:
 * - `{ id: 14, archived_at: '2026-11-03T09:15:00Z', ... }`
 *
 * Shown value examples:
 * - `'Nov 3, 2026'` (same format as the archived tile on the inventory dashboard)
 * - `'—'` when the stock has no archive date
 */
export const createInventoryStockArchivedAtColumn = (t: TranslateFn): ColumnDef<TableRow, unknown> => {
  return {
    // The backend sorts by `archived_at` under this same id.
    id: 'archivedAt',
    accessorFn: (row) => {
      const stock = row as InventoryStockListItem

      // No value (instead of the text '—') for a stock without an archive date,
      // so `sortUndefined` below can keep it last. The '—' is added in `cell`.
      if (!stock.archived_at) {
        return undefined
      }

      return formatDateTime(stock.archived_at, { dateStyle: 'medium' })
    },
    cell: ({ getValue }) => {
      const archivedOn = getValue() as string | undefined
      return archivedOn ?? t('inventory.stock_table.values.none')
    },
    header: t('inventory.stock_table.columns.archived_at'),
    enableSorting: true,
    // Stocks without a date stay at the end in both sort directions, the same as the backend does it.
    sortUndefined: 'last',
    // The table also sorts the loaded page itself. The shown text ('Nov 3, 2026') does not sort
    // by date, so the raw ISO timestamps are compared instead.
    sortingFn: (rowA, rowB) => {
      const archivedAtA = (rowA.original as InventoryStockListItem).archived_at ?? ''
      const archivedAtB = (rowB.original as InventoryStockListItem).archived_at ?? ''
      return archivedAtA.localeCompare(archivedAtB)
    },
    enableColumnFilter: true,
    size: 130,
    // Same cast as the other lifecycle columns in inventory-stock-table.columns.ts.
    meta: { semanticGroup: 'lifecycle' } as unknown as Record<string, unknown>,
  }
}
