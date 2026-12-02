import type { InventoryOrderListItem } from '~/types/inventory'

/**
 * Builds one lowercase text that holds everything an order can be found by:
 * order number, product name, notes, project, and who ordered it.
 *
 * Accepted data example:
 * - `{ id: 15, material: { label: 'Taq Polymerase' }, notes: 'Urgent', project: { name: 'Malaria' }, who_ordered: { full_name: 'Anna Smith' } }`
 *
 * Returned data example:
 * - `'#15 taq polymerase urgent malaria anna smith'`
 */
const buildOrderSearchText = (order: InventoryOrderListItem): string => {
  const searchableValues = [
    // With the "#" in front, both "15" and "#15" find order 15.
    `#${order.id}`,
    order.material.label,
    order.material.product_name,
    order.notes,
    order.project?.label,
    order.project?.name,
    order.who_ordered?.label,
    order.who_ordered?.full_name,
    order.who_ordered?.username,
  ]

  const filledValues = searchableValues.filter((value) => value != null && value !== '')
  return filledValues.join(' ').toLowerCase()
}

/**
 * Keeps the orders that contain the search text, ignoring upper/lower case.
 * An empty search text keeps every order.
 *
 * Accepted data example:
 * - `orders = [{ id: 15, material: { label: 'Taq Polymerase' }, ... }, { id: 16, material: { label: 'Tips' }, ... }]`
 * - `searchText = 'taq'`
 *
 * Returned data example:
 * - `[{ id: 15, material: { label: 'Taq Polymerase' }, ... }]`
 */
export const filterInventoryOrders = (
  orders: InventoryOrderListItem[],
  searchText: string,
): InventoryOrderListItem[] => {
  const normalizedSearchText = searchText.trim().toLowerCase()
  if (normalizedSearchText === '') {
    return orders
  }

  return orders.filter((order) => buildOrderSearchText(order).includes(normalizedSearchText))
}
