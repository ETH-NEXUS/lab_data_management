import type { InventoryMaterialUnitSummary, InventoryOrderListItem } from '~/types/inventory'
import { formatDateTime } from '~/utils/dateTime'

export type LastOrderField = {
  label: string
  value: string
}

// Same shape as the `t` function of vue-i18n, so the real one or a test stand-in can be passed.
type Translate = (key: string, params?: Record<string, unknown>) => string

/**
 * Returns the ordered quantity in base units, so orders placed in different units can be compared.
 *
 * Accepted data example:
 * - `{ amount: '2.000000', order_unit: { base_units_per_unit: '50.000000', ... }, ... }`
 *
 * Returned data examples:
 * - `100`
 * - `0` when the amount or the factor is not a number
 */
const getAmountInBaseUnits = (order: InventoryOrderListItem): number => {
  const amountInBaseUnits = Number(order.amount) * Number(order.order_unit.base_units_per_unit)
  return Number.isNaN(amountInBaseUnits) ? 0 : amountInBaseUnits
}

/**
 * Returns the start of the calendar day of an order date, as a timestamp.
 * The day is taken in the browser time zone, the same one the date is displayed in.
 *
 * Accepted data examples:
 * - `'2026-12-16T19:29:43.512506'`
 * - `'2026-12-16T08:00:00'`
 *
 * Returned data example:
 * - the timestamp of Dec 16, 2026, 00:00 local time (the same number for both inputs)
 */
const getOrderDayTime = (orderDate: string): number => {
  const date = new Date(orderDate)
  return new Date(date.getFullYear(), date.getMonth(), date.getDate()).getTime()
}

/**
 * Says whether `order` should replace `currentLastOrder` as the last order.
 * Later day wins; on the same calendar day the larger quantity wins; if that is also equal, the larger id.
 * The time of day is ignored on purpose: orders imported without a date all get the import time,
 * which differs by milliseconds and says nothing about which order is newer.
 */
const isLaterOrder = (order: InventoryOrderListItem, currentLastOrder: InventoryOrderListItem): boolean => {
  const orderTime = getOrderDayTime(order.order_date)
  const currentTime = getOrderDayTime(currentLastOrder.order_date)
  if (orderTime !== currentTime) {
    return orderTime > currentTime
  }

  const orderAmount = getAmountInBaseUnits(order)
  const currentAmount = getAmountInBaseUnits(currentLastOrder)
  if (orderAmount !== currentAmount) {
    return orderAmount > currentAmount
  }

  return order.id > currentLastOrder.id
}

/**
 * Finds the latest order by order date.
 * Imported orders of one material often share the same calendar day. In that case the order with
 * the larger quantity (compared in base units) wins, and if that is equal too, the larger id.
 *
 * Accepted data example:
 * - `[{ id: 1, order_date: '2026-11-01T00:00:00Z', ... }, { id: 2, order_date: '2026-12-01T00:00:00Z', ... }]`
 *
 * Returned data examples:
 * - `{ id: 2, order_date: '2026-12-01T00:00:00Z', ... }`
 * - `null` when the list is empty
 */
export const findLastOrder = (orders: InventoryOrderListItem[]): InventoryOrderListItem | null => {
  let lastOrder: InventoryOrderListItem | null = null

  for (const order of orders) {
    if (lastOrder === null || isLaterOrder(order, lastOrder)) {
      lastOrder = order
    }
  }

  return lastOrder
}

/**
 * Returns the plain unit name without the square brackets that `display_name` has.
 *
 * Accepted data example:
 * - `{ id: 7, unit: { id: 2, name: 'carton', label: 'carton' }, display_name: '[carton]', ... }`
 *
 * Returned data example:
 * - `'carton'`
 */
const getUnitName = (materialUnit: InventoryMaterialUnitSummary): string => {
  return (materialUnit.unit?.label || materialUnit.unit?.name || '').trim()
}

/**
 * Turns an API decimal string into a short number text.
 *
 * Accepted data examples:
 * - `'10.000000'`
 * - `'2.500000'`
 * - `'abc'`
 *
 * Returned data examples:
 * - `'10'`
 * - `'2.5'`
 * - `'abc'` (text that is not a number is returned unchanged)
 */
const formatAmount = (value: string): string => {
  const numberValue = Number(value)
  if (value.trim() === '' || Number.isNaN(numberValue)) {
    return value
  }

  return String(numberValue)
}

/**
 * Builds the packaging text of an order unit, for example `'1 carton = 10 tip box'`.
 * Returns `null` when there is nothing useful to show: the order unit is the base unit,
 * the factor is missing or not positive, or the base unit of the material is unknown.
 *
 * Accepted data example:
 * - `orderUnit = { unit: { name: 'carton' }, is_base_unit: false, base_units_per_unit: '10.000000', ... }`
 * - `materialUnits = [{ unit: { name: 'tip box' }, is_base_unit: true, ... }, ...]`
 */
const buildPackagingText = (
  orderUnit: InventoryMaterialUnitSummary,
  materialUnits: InventoryMaterialUnitSummary[],
  translate: Translate,
): string | null => {
  if (orderUnit.is_base_unit) {
    return null
  }

  const factor = Number(orderUnit.base_units_per_unit)
  if (Number.isNaN(factor) || factor <= 0) {
    return null
  }

  const baseUnit = materialUnits.find((materialUnit) => materialUnit.is_base_unit)
  if (!baseUnit) {
    return null
  }

  const orderUnitName = getUnitName(orderUnit)
  const baseUnitName = getUnitName(baseUnit)
  if (orderUnitName === '' || baseUnitName === '') {
    return null
  }

  return translate('inventory.stock_drawer.last_order.packaging_value', {
    orderUnit: orderUnitName,
    amount: String(factor),
    baseUnit: baseUnitName,
  })
}

/**
 * Builds the "Last order" fields shown in the supplier section of the stock details panel.
 * Fields without data (packaging, who ordered, project) are left out instead of shown empty.
 *
 * Accepted data example:
 * - `orders = [{ id: 2, order_date: '2026-12-01T00:00:00Z', status_label: 'Ordered', amount: '2.000000', order_unit: { unit: { name: 'carton' }, is_base_unit: false, base_units_per_unit: '10.000000' }, who_ordered: null, project: null, ... }]`
 * - `materialUnits = [{ unit: { name: 'tip box' }, is_base_unit: true, ... }, { unit: { name: 'carton' }, is_base_unit: false, ... }]`
 *
 * Returned data examples:
 * - `[{ label: 'Order date', value: 'Dec 1, 2026' }, { label: 'Status', value: 'Ordered' }, { label: 'Ordered', value: '2 carton' }, { label: 'Packaging', value: '1 carton = 10 tip box' }]`
 * - `[]` when the material has no orders
 */
export const buildLastOrderFields = (
  orders: InventoryOrderListItem[],
  materialUnits: InventoryMaterialUnitSummary[],
  translate: Translate,
): LastOrderField[] => {
  const order = findLastOrder(orders)
  if (!order) {
    return []
  }

  const fields: LastOrderField[] = [
    {
      label: translate('inventory.stock_drawer.last_order.order_date'),
      value: formatDateTime(order.order_date, { dateStyle: 'medium' }, translate('inventory.stock_drawer.values.none')),
    },
    {
      label: translate('inventory.stock_drawer.last_order.status'),
      value: order.status_label || order.status,
    },
    {
      label: translate('inventory.stock_drawer.last_order.ordered'),
      value: `${formatAmount(order.amount)} ${getUnitName(order.order_unit)}`.trim(),
    },
  ]

  const packagingText = buildPackagingText(order.order_unit, materialUnits, translate)
  if (packagingText !== null) {
    fields.push({
      label: translate('inventory.stock_drawer.last_order.packaging'),
      value: packagingText,
    })
  }

  const orderedByLabel = order.who_ordered?.label || order.who_ordered?.full_name || order.who_ordered?.username || ''
  if (orderedByLabel.trim() !== '') {
    fields.push({
      label: translate('inventory.stock_drawer.last_order.ordered_by'),
      value: orderedByLabel.trim(),
    })
  }

  const projectLabel = order.project?.label || order.project?.name || ''
  if (projectLabel.trim() !== '') {
    fields.push({
      label: translate('inventory.stock_drawer.last_order.project'),
      value: projectLabel.trim(),
    })
  }

  return fields
}
