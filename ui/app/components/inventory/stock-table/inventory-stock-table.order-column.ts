import { h } from 'vue'
import type { ColumnDef, ColumnOrderState } from '@tanstack/vue-table'
import type { TableRow } from '~/components/tables/base-data-table.utils'
import type { InventoryStockListItem } from '~/types/inventory'
import type { TranslateFn } from './inventory-stock-table.values'

export const INVENTORY_STOCK_ORDER_COLUMN_ID = 'orderMaterial'

// The column the "Order" column is placed after (see inventory-stock-table.columns.ts).
const STATUS_COLUMN_ID = 'inventoryStatus'

/**
 * Creates the "Order" column of the stock table: one button per row that opens
 * the order window for the material of that row.
 *
 * It is only added in the "Low stock items" list, where ordering is the usual next step.
 *
 * Accepted data example:
 * - `{ id: 14, material: { id: 3, product_name: 'PBS buffer' }, ... }`
 *
 * Input callback example:
 * - `(stock) => emit('order-stock', stock)`
 */
export const createInventoryStockOrderColumn = (
  t: TranslateFn,
  onOrderStock: (stock: InventoryStockListItem) => void,
): ColumnDef<TableRow, unknown> => {
  return {
    id: INVENTORY_STOCK_ORDER_COLUMN_ID,
    header: t('inventory.stock_table.columns.order_action'),
    // The column holds a button, not a value, so there is nothing to sort or filter by.
    enableSorting: false,
    enableColumnFilter: false,
    size: 90,
    cell: ({ row }) => {
      const stock = row.original as InventoryStockListItem

      return h(
        'button',
        {
          type: 'button',
          class:
            'inline-flex cursor-pointer items-center rounded-md border border-slate-300 bg-white px-2 py-0.5 text-xs font-medium text-slate-700 transition hover:bg-slate-100 focus-visible:outline-none focus-visible:ring-2 focus-visible:ring-blue-300',
          onClick: () => onOrderStock(stock),
        },
        t('inventory.stock_drawer.actions.order'),
      )
    },
  }
}

/**
 * Puts the "Order" column right after the status column, so the button is
 * visible without scrolling the table sideways.
 *
 * Input examples:
 * - `['productName', 'inventoryStatus']`
 * - `['location', 'inventoryStatus', 'productName']`
 *
 * Returned examples:
 * - `['productName', 'inventoryStatus', 'orderMaterial']` (the table adds all other columns after these)
 * - `['location', 'inventoryStatus', 'orderMaterial', 'productName']`
 *
 * The low stock list always has the status column in its order (see getColumnOrderForPreset).
 */
export const placeOrderColumnAfterStatus = (columnOrder: ColumnOrderState): ColumnOrderState => {
  const otherColumnIds = columnOrder.filter((columnId) => columnId !== INVENTORY_STOCK_ORDER_COLUMN_ID)
  const statusColumnIndex = otherColumnIds.indexOf(STATUS_COLUMN_ID)

  const columnsUpToStatus = otherColumnIds.slice(0, statusColumnIndex + 1)
  const columnsAfterStatus = otherColumnIds.slice(statusColumnIndex + 1)

  return [...columnsUpToStatus, INVENTORY_STOCK_ORDER_COLUMN_ID, ...columnsAfterStatus]
}
