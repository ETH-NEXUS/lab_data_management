import type { InventoryOrderListItem } from '~/types/inventory'

export type InventoryOrderSortColumn =
  | 'orderNumber'
  | 'product'
  | 'date'
  | 'amount'
  | 'unit'
  | 'status'
  | 'orderedBy'
  | 'project'

// Example: `{ column: 'date', direction: 'desc' }` = newest orders first.
export type InventoryOrderSort = {
  column: InventoryOrderSortColumn
  direction: 'asc' | 'desc'
}

export const DEFAULT_INVENTORY_ORDER_SORT: InventoryOrderSort = { column: 'date', direction: 'desc' }

// Turns blank text into `null` so it can be placed last, and lowers the case so 'abc' and 'ABC' sort together.
const toSortText = (value: string | null | undefined): string | null => {
  const text = (value ?? '').trim().toLowerCase()
  return text === '' ? null : text
}

const toSortNumber = (value: number): number | null => {
  return Number.isNaN(value) ? null : value
}

/**
 * Returns the value one order is sorted by in the given column. `null` = the cell is empty.
 *
 * Returned examples:
 * - `184` for `'orderNumber'`
 * - `'15ml falcon tubes'` for `'product'`
 * - `null` for `'project'` when the order has no project
 */
const getSortValue = (order: InventoryOrderListItem, column: InventoryOrderSortColumn): string | number | null => {
  if (column === 'orderNumber') {
    return order.id
  }
  if (column === 'product') {
    return toSortText(order.material.label || order.material.product_name)
  }
  if (column === 'date') {
    return toSortNumber(new Date(order.order_date).getTime())
  }
  if (column === 'amount') {
    return toSortNumber(Number.parseFloat(order.amount))
  }
  if (column === 'unit') {
    return toSortText(order.order_unit.display_name || order.order_unit.unit?.label)
  }
  if (column === 'status') {
    return toSortText(order.status_label || order.status)
  }
  if (column === 'orderedBy') {
    return toSortText(order.who_ordered?.label || order.who_ordered?.full_name || order.who_ordered?.username)
  }

  return toSortText(order.project?.label || order.project?.name)
}

const compareValues = (leftValue: string | number, rightValue: string | number): number => {
  if (typeof leftValue === 'number' && typeof rightValue === 'number') {
    return leftValue - rightValue
  }

  // `numeric` makes '30ul tips' come before '300ul tips'.
  return String(leftValue).localeCompare(String(rightValue), undefined, { numeric: true })
}

/**
 * Returns a sorted copy of the orders; the given list is not changed.
 *
 * Orders with an empty cell in the sorted column always go last, in both directions.
 * Orders with the same value keep the newest order (highest number) first.
 *
 * Accepted data example:
 * - `([{ id: 12, amount: '2.0' }, { id: 15, amount: '1.0' }], { column: 'amount', direction: 'asc' })`
 *
 * Returned example:
 * - `[{ id: 15, amount: '1.0' }, { id: 12, amount: '2.0' }]`
 */
export const sortInventoryOrders = (
  orders: InventoryOrderListItem[],
  sort: InventoryOrderSort,
): InventoryOrderListItem[] => {
  const sortedOrders = [...orders]

  sortedOrders.sort((leftOrder, rightOrder) => {
    const leftValue = getSortValue(leftOrder, sort.column)
    const rightValue = getSortValue(rightOrder, sort.column)

    if (leftValue === null && rightValue !== null) return 1
    if (leftValue !== null && rightValue === null) return -1

    if (leftValue !== null && rightValue !== null) {
      const comparison = compareValues(leftValue, rightValue)
      if (comparison !== 0) {
        return sort.direction === 'asc' ? comparison : -comparison
      }
    }

    return rightOrder.id - leftOrder.id
  })

  return sortedOrders
}

/**
 * Returns the sort to use after a click on a column header:
 * the same column flips its direction, another column starts ascending.
 *
 * Returned examples:
 * - `({ column: 'date', direction: 'desc' }, 'date')` -> `{ column: 'date', direction: 'asc' }`
 * - `({ column: 'date', direction: 'desc' }, 'product')` -> `{ column: 'product', direction: 'asc' }`
 */
export const getNextInventoryOrderSort = (
  currentSort: InventoryOrderSort,
  clickedColumn: InventoryOrderSortColumn,
): InventoryOrderSort => {
  if (currentSort.column !== clickedColumn) {
    return { column: clickedColumn, direction: 'asc' }
  }

  return { column: clickedColumn, direction: currentSort.direction === 'asc' ? 'desc' : 'asc' }
}
